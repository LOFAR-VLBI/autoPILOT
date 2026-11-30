#!/usr/bin/env python3
"""Catalogue completed PILOT facet MFS images using DDF's tiered PyBDSF recipe.

Run inside the DDF container; see --help. Inputs are never edited. Each pair
gets a separate process and directory because sourcefind.py uses fixed names.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time
import traceback


PATTERN = re.compile(r"^(trimmed_)?facet_(\d+)_(\d+(?:\.\d+)?)asec-MFS-image-pb\.fits$")
PRODUCTS = ("srl", "gaul", "rms", "resid", "model", "mask")


def write_json(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    temporary.replace(path)


def identity(path):
    stat = path.stat()
    return dict(path=str(path.resolve()), size=stat.st_size, mtime_ns=stat.st_mtime_ns)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def discover(args):
    """Prefer trimmed products; reject ambiguous independent copies of a pair."""
    pairs, skipped = {}, []
    for root in args.images:
        if not root.is_dir():
            raise ValueError(f"Image directory does not exist: {root}")
        for intrinsic in root.rglob("*MFS-image-pb.fits"):
            match = PATTERN.fullmatch(intrinsic.name)
            if not match:
                continue
            trimmed, facet, resolution = match.groups()
            facet, resolution = int(facet), float(resolution)
            if args.facet is not None and facet not in args.facet:
                continue
            if args.resolution is not None and resolution not in args.resolution:
                continue
            apparent = intrinsic.with_name(intrinsic.name.replace("-image-pb.fits", "-image.fits"))
            if not apparent.is_file():
                skipped.append(dict(image=str(intrinsic), reason="missing apparent image"))
                continue
            # Worker MFS products exist before the final imaging iterations finish.
            # For live PROCESSING trees, insist on the WSClean completion footer.
            if args.require_log or "PROCESSING" in intrinsic.parts:
                log = intrinsic.parent / "wsclean.log"
                footer = b""
                if log.is_file():
                    with log.open("rb") as stream:
                        stream.seek(max(0, log.stat().st_size - 65536))
                        footer = stream.read()
                if b"Job timings of the whole run" not in footer:
                    skipped.append(dict(image=str(intrinsic), reason="WSClean not complete"))
                    continue
            if time.time() - max(intrinsic.stat().st_mtime, apparent.stat().st_mtime) < args.min_age:
                skipped.append(dict(image=str(intrinsic), reason="recently modified"))
                continue
            region = args.regions / f"facet_{facet:02d}.reg"
            if not region.is_file():
                raise ValueError(f"Missing facet boundary: {region}")
            key = f"facet_{facet:02d}_{resolution:.1f}asec"
            pair = dict(key=key, facet=facet, resolution_arcsec=resolution,
                        intrinsic=identity(intrinsic), apparent=identity(apparent),
                        region=dict(**identity(region), sha256=sha256(region)), trimmed=bool(trimmed))
            previous = pairs.get(key)
            if previous and previous["trimmed"] == pair["trimmed"]:
                if previous["intrinsic"] != pair["intrinsic"] or previous["apparent"] != pair["apparent"]:
                    raise ValueError(f"Multiple image pairs for {key}; select one imaging run:\n"
                                     f"  {previous['intrinsic']['path']}\n  {intrinsic}")
            if previous is None or pair["trimmed"]:
                pairs[key] = pair
    return sorted(pairs.values(), key=lambda p: (p["resolution_arcsec"], p["facet"])), skipped


def prepare_images(pair):
    """Write private images, blanking outside the polygon and invalid paired pixels."""
    import numpy as np
    import pyregion
    from astropy.io import fits
    from astropy.wcs import WCS
    from shutil import copyfile

    info = {}
    for kind in ("intrinsic", "apparent"):
        path = pair[kind]["path"]
        with fits.open(path, memmap=True) as hdus:
            data, header = np.squeeze(hdus[0].data), hdus[0].header
            if data.ndim != 2 or min(data.shape) < 150:
                raise ValueError(f"Expected a 2D MFS image at least 150 pixels across: {path}")
            if str(header.get("BUNIT", "")).lower().replace(" ", "") != "jy/beam":
                raise ValueError(f"Expected Jy/beam units: {path}")
            if not 0 < header["BMIN"] <= header["BMAJ"]:
                raise ValueError(f"Invalid restoring beam: {path}")
            info[kind] = dict(shape=list(data.shape), beam=[header[k] for k in ("BMAJ", "BMIN", "BPA")],
                              wcs=WCS(header).celestial.to_header_string())
        copyfile(path, kind + ".fits")
    if info["intrinsic"] != info["apparent"]:
        raise ValueError("Intrinsic and apparent images have different grids or restoring beams")
    with fits.open("intrinsic.fits", mode="update", memmap=True) as ih, \
            fits.open("apparent.fits", mode="update", memmap=True) as ah:
        data_i, data_a = np.squeeze(ih[0].data), np.squeeze(ah[0].data)
        header = WCS(ih[0].header).celestial.to_header()
        region = pyregion.open(pair["region"]["path"])
        inside = region.get_mask(header=header, shape=data_i.shape)
        valid_count = 0
        undefined_pb_pixels = 0
        for y in range(0, data_i.shape[0], 128):
            si, sa = data_i[y:y+128], data_a[y:y+128]
            valid = inside[y:y+128] & np.isfinite(si) & np.isfinite(sa)
            # DDF reconstructs the beam as apparent/intrinsic. Blank pixels
            # where that ratio is undefined in both private input images.
            undefined_pb_pixels += int((valid & (si == 0)).sum())
            valid &= si != 0
            valid_count += int(valid.sum())
            si[~valid], sa[~valid] = np.nan, np.nan
        if valid_count < 150 * 150:
            raise ValueError("Insufficient finite pixels within the facet boundary")
        info["finite_pixels"] = valid_count
        info["undefined_pb_pixels"] = undefined_pb_pixels
        info["pyregion_version"] = pyregion.__version__
    return info


def worker(request_path):
    request = json.loads(request_path.read_text())
    pair, settings = request["pair"], request["settings"]
    started = time.monotonic()
    inputs = prepare_images(pair)
    repo = Path(settings["ddf_root"])
    source = repo / "scripts/sourcefind.py"
    if sha256(source) != settings["sourcefind_sha256"]:
        raise ValueError("DDF sourcefind.py changed after this run was planned")
    sys.path[:0] = [str(repo / "scripts"), str(repo / "utils")]
    spec = importlib.util.spec_from_file_location("facet_ddf_sourcefind", source)
    upstream = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = upstream
    spec.loader.exec_module(upstream)
    original = upstream.bdsf.process_image
    calls = []

    def limited(*args, **kwargs):
        kwargs["ncores"] = settings["ncores"]
        before = time.monotonic()
        result = original(*args, **kwargs)
        calls.append(dict(image=args[0], seconds=time.monotonic()-before))
        return result

    upstream.bdsf.process_image = limited
    upstream.run_tiered_bdsf("intrinsic.fits", "apparent.fits",
                            thresh_pix=settings["thresh_pix"], label=pair["key"])
    from astropy.io import fits
    from astropy.table import Table
    products = {}
    for kind in PRODUCTS:
        name = f"intrinsic-{pair['key']}-final.{kind}.fits"
        with fits.open(name) as hdus:
            hdus.verify("exception")
        products[kind] = name
    counts = {kind:len(Table.read(products[kind])) for kind in ("srl", "gaul")}
    # Catch inputs overwritten or moved by the imaging workflow during this run.
    for kind in ("intrinsic", "apparent", "region"):
        if identity(Path(pair[kind]["path"])) != {k:pair[kind][k] for k in ("path", "size", "mtime_ns")}:
            raise ValueError(f"Input changed during source finding: {pair[kind]['path']}")
    write_json(Path("complete.json"), dict(request=request, products=products, counts=counts,
               image_info=inputs, pybdsf_version=upstream.bdsf.__version__, pybdsf_calls=calls,
               completed_utc=datetime.now(timezone.utc).isoformat(), seconds=time.monotonic()-started))
    # Keep only generated science products and diagnostics, not private input copies.
    Path("intrinsic.fits").unlink()
    Path("apparent.fits").unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("images", nargs="+", type=Path, help="Completed image directories (searched recursively; one field/run)")
    parser.add_argument("--regions", required=True, type=Path, help="Directory containing facet_00.reg etc.")
    parser.add_argument("--output", required=True, type=Path, help="New catalogue directory, outside the image directories")
    parser.add_argument("--ddf-root", type=Path, default=Path(os.environ.get("DDF_PIPELINE", "/opt/ddf-pipeline")))
    parser.add_argument("--ncores", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    parser.add_argument("--thresh-pix", type=float, default=4.5, help="DDF detection threshold; default 4.5 sigma")
    parser.add_argument("--facet", type=int, nargs="+", help="Optional facet IDs to process")
    parser.add_argument("--resolution", type=float, nargs="+", help="Optional resolutions in arcsec")
    parser.add_argument("--min-age", type=int, default=300, help="Skip files modified within this many seconds")
    parser.add_argument("--require-log", action="store_true", help="Require nearby completed wsclean.log (automatic under PROCESSING)")
    parser.add_argument("--dry-run", action="store_true", help="List matching pairs without importing astronomy packages or writing outputs")
    args = parser.parse_args()
    if args.ncores < 1 or args.thresh_pix <= 0 or args.min_age < 0:
        parser.error("ncores and thresh-pix must be positive; min-age must be non-negative")
    args.output, args.regions, args.ddf_root = (p.resolve() for p in (args.output, args.regions, args.ddf_root))
    args.images = [p.resolve() for p in args.images]
    # Upstream interpolates its working directory into unquoted shell commands.
    if not re.fullmatch(r"[/A-Za-z0-9_.+:-]+", str(args.output)):
        parser.error("DDF sourcefind.py requires --output without spaces or shell metacharacters")
    if any(args.output == root or root in args.output.parents for root in args.images):
        parser.error("--output must be outside the input trees")
    pairs, skipped = discover(args)
    if args.dry_run:
        print(json.dumps(dict(pairs=pairs, skipped=skipped), indent=2))
        return 0
    if not pairs:
        print(json.dumps(dict(pairs=[], skipped=skipped), indent=2))
        raise ValueError("No complete matching facet image pairs")
    source = args.ddf_root / "scripts/sourcefind.py"
    settings = dict(ddf_root=str(args.ddf_root), sourcefind_sha256=sha256(source),
                    wrapper_sha256=sha256(Path(__file__)), ncores=args.ncores, thresh_pix=args.thresh_pix)
    args.output.mkdir(parents=True, exist_ok=True)
    # Prevent two invocations processing the same output tree simultaneously.
    import fcntl
    with (args.output / ".lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        rows = []
        for pair in pairs:
            dest = args.output / f"{pair['resolution_arcsec']:.1f}asec" / pair["key"]
            request = dict(pair=pair, settings=settings)
            done = dest / "complete.json"
            try:
                if done.is_file():
                    receipt = json.loads(done.read_text())
                    if receipt["request"] != request:
                        raise ValueError("Inputs or settings changed; select a new --output directory")
                    if not all((dest / receipt["products"][k]).is_file() for k in PRODUCTS):
                        raise ValueError("A completed catalogue has missing products; select a new --output directory")
                    state = "existing"
                else:
                    if dest.exists() and any(dest.iterdir()):
                        raise ValueError(f"Incomplete previous attempt retained at {dest}; select a new --output directory")
                    dest.mkdir(parents=True, exist_ok=True)
                    write_json(dest / "request.json", request)
                    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                               NUMEXPR_NUM_THREADS="1", MPLBACKEND="Agg", PYTHONUNBUFFERED="1")
                    # A short TMPDIR avoids PyBDSF multiprocessing AF_UNIX path limits.
                    with tempfile.TemporaryDirectory(prefix="facet-bdsf-", dir="/tmp") as temporary:
                        env["TMPDIR"] = temporary
                        with (dest / "sourcefind.log").open("w") as log:
                            subprocess.run([sys.executable, str(Path(__file__).resolve()), "--worker", str(dest / "request.json")],
                                           cwd=dest, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
                    receipt = json.loads(done.read_text())
                    state = "complete"
                row = dict(key=pair["key"], facet=pair["facet"], resolution_arcsec=pair["resolution_arcsec"],
                           state=state, sources=receipt["counts"]["srl"], gaussians=receipt["counts"]["gaul"],
                           source_catalogue=str(dest / receipt["products"]["srl"]),
                           gaussian_catalogue=str(dest / receipt["products"]["gaul"]))
            except Exception as error:
                row = dict(key=pair["key"], state="failed", error=str(error), log=str(dest / "sourcefind.log"))
                print(f"FAILED {pair['key']}: {error}", file=sys.stderr, flush=True)
            rows.append(row)
            write_json(args.output / "index.json", dict(catalogues=rows, skipped=skipped))
            print(json.dumps(row), flush=True)
    return int(any(row["state"] == "failed" for row in rows))


if __name__ == "__main__":
    try:
        if sys.argv[1:2] == ["--worker"]:
            worker(Path(sys.argv[2]))
        else:
            sys.exit(main())
    except Exception:
        traceback.print_exc()
        sys.exit(1)
