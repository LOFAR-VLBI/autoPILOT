"""Select final products of one accepted PILOT run before any archive upload."""

import csv
import json
from pathlib import Path
import re


def _file(path):
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"Missing or empty final product: {path}")
    return path


def check_observation(polygon_info, observation):
    """Catch a different field's polygon table even when facet counts agree."""
    for parent in Path(polygon_info).parents:
        match = re.match(r"VLBI_facet_subtract_(L\d+)_", parent.name)
        if match and match[1] != observation:
            raise ValueError(f"{polygon_info} does not belong to {observation}")


def _polygons(path):
    """Use polygon numbers, as idx identifies the calibrator rather than the facet."""
    facets = {}
    with _file(Path(path)).open(newline="") as stream:
        rows = csv.DictReader(stream)
        if "polygon_file" not in (rows.fieldnames or []):
            raise ValueError(f"Missing polygon_file column in {path}")
        for row in rows:
            name = Path(row["polygon_file"] or "").name
            match = re.fullmatch(r"(?:poly|facet)_(\d+)\.reg", name)
            if not match or int(match[1]) in facets:
                raise ValueError(f"Invalid or duplicate polygon in {path}: {name}")
            facets[int(match[1])] = name
    if not facets:
        raise ValueError(f"No facets in {path}")
    return facets


def _check_facets(found, expected):
    if set(found) != set(expected):
        raise ValueError(f"Facet mismatch: missing {sorted(set(expected)-set(found))}, "
                         f"unexpected {sorted(set(found)-set(expected))}")


def subtraction_products(source, results, observation):
    """Return one layout group and one complete, self-contained MS per polygon."""
    info = results / "polygon_info.csv"
    facets = _polygons(info)
    layouts = list(results.glob("facet_layout*.png"))
    if len(layouts) != 1:
        raise ValueError(f"Expected one final facet layout in {results}")
    geometry = [info, _file(layouts[0])]
    images = source / "facet-imaging-polygons"
    for facet, region in sorted(facets.items()):
        geometry.append(_file(results / region))
        if images.is_dir():
            geometry.append(_file(images / f"facet_{facet:02d}.reg"))
    groups = {"geometry": {str(p.relative_to(source)): p for p in geometry}}
    found = set()
    for ms in sorted(results.glob("facet_*.ms")):
        match = re.fullmatch(r"facet_(\d+)_(L\d+)_uv\.dp3concat\.sub\.ms\.concat\.ms", ms.name)
        if not match or match[2] != observation or int(match[1]) in found:
            raise ValueError(f"Unexpected or duplicate final facet MS: {ms}")
        facet = int(match[1])
        found.add(facet)
        for sub in ("", "ANTENNA", "FIELD", "DATA_DESCRIPTION", "SPECTRAL_WINDOW", "POLARIZATION"):
            _file(ms / sub / "table.dat")
        if not any(p.is_file() and p.stat().st_size for p in ms.glob("table.f*")):
            raise ValueError(f"No MS table data in {ms}")
        groups[f"facet_{facet:02d}"] = {str(ms.relative_to(source)): ms}
    _check_facets(found, facets)
    return groups


def imaging_products(run_directory, polygon_info):
    """Pair final trimmed maps, retaining all PSF directions for each facet."""
    source = Path(run_directory).resolve()
    results_name = "results_VLBI_facet_imaging"
    if source.name == results_name:
        source = source.parent
    match = re.fullmatch(r"VLBI_facet_imaging_Lfacet_(\d+(?:\.\d+)?)asec_[\w-]+", source.name)
    if not match:
        raise ValueError("Supply the timestamped VLBI_facet_imaging_Lfacet_<resolution>asec run")
    scale = match[1]
    results = source / results_name
    facets = _polygons(polygon_info)
    maps = {i: {} for i in facets}
    psfs = {i: {} for i in facets}
    groups = {"restored": {}, "auxiliary": {}}
    pattern = re.compile(
        r"(trimmed_)?facet_(\d+)_(\d+(?:\.\d+)?)asec(?:-d(\d+))?-MFS-"
        r"(image(?:-pb)?|residual(?:-pb)?|model(?:-pb)?|psf)\.fits"
    )
    for path in sorted(results.glob("*.fits")):
        if path.name == "mosaic.fits":
            groups["mosaic"] = {str(path.relative_to(source)): _file(path)}
            continue
        match = pattern.fullmatch(path.name)
        if not match:
            continue
        trimmed, number, resolution, direction, product = match.groups()
        facet = int(number)
        if facet not in facets or float(resolution) != float(scale):
            raise ValueError(f"Unexpected facet or resolution: {path}")
        if product == "psf":
            target = psfs[facet]
            key = int(direction) if direction is not None else None
        elif trimmed and direction is None:
            target, key = maps[facet], product
        else:
            continue
        if key in target:
            raise ValueError(f"Duplicate facet product: {path}")
        target[key] = _file(path)

    required = {kind + suffix for kind in ("image", "residual", "model") for suffix in ("", "-pb")}
    for facet in sorted(facets):
        missing = required - maps[facet].keys()
        if missing:
            raise ValueError(f"Missing trimmed products for facet {facet}: {sorted(missing)}")
        directions = set(psfs[facet])
        if not directions or directions not in ({None}, set(range(len(directions)))):
            raise ValueError(f"Missing or ambiguous PSFs for facet {facet}")
        for kind, path in maps[facet].items():
            group = "restored" if kind.startswith("image") else "auxiliary"
            groups[group][str(path.relative_to(source))] = path
        for path in psfs[facet].values():
            groups["auxiliary"][str(path.relative_to(source))] = path
    return source, groups


def catalogue_products(source, polygon_info, resolution, combined_catalogue):
    """Build a portable single-resolution index from complete source-finding receipts."""
    from astropy.io import fits

    facets = _polygons(polygon_info)
    index = json.loads(_file(source / "index.json").read_text())
    tables = {"polygon_info.csv": Path(polygon_info)}
    maps = {}
    selected = {}
    for row in index["catalogues"]:
        # Failed workers may have only a key and state in the original index.
        if row.get("state") == "failed" and row.get("key", "").endswith(f"_{resolution:.1f}asec"):
            raise ValueError(f"Failed catalogue in index: {row['key']}")
        if row.get("resolution_arcsec") != resolution:
            continue
        facet = row["facet"]
        key = f"facet_{facet:02d}_{resolution:.1f}asec"
        if row["state"] not in {"complete", "existing"} or row["key"] != key or facet in selected:
            raise ValueError(f"Unfinished, inconsistent or duplicate catalogue: {key}")
        directory = source / f"{resolution:.1f}asec" / key
        done = _file(directory / "complete.json")
        receipt = json.loads(done.read_text())
        pair = receipt["request"]["pair"]
        if (pair["key"], pair["facet"], pair["resolution_arcsec"]) != (key, facet, resolution):
            raise ValueError(f"Wrong catalogue receipt: {done}")
        normalized = dict(key=key, state=row["state"], facet=facet, resolution_arcsec=resolution)
        for kind in ("srl", "gaul", "rms", "mask"):
            name = receipt["products"][kind]
            if name != f"intrinsic-{key}-final.{kind}.fits":
                raise ValueError(f"Unexpected {kind} filename in {done}: {name}")
            path = _file(directory / name)
            relative = str(path.relative_to(source))
            if kind in ("srl", "gaul"):
                column = "source_catalogue" if kind == "srl" else "gaussian_catalogue"
                if (source / row[column]).resolve() != path.resolve():
                    raise ValueError(f"Inconsistent catalogue index for {path}")
                normalized[column] = relative
                tables[relative] = path
            else:
                maps[relative] = path
        selected[facet] = normalized
        tables[str(done.relative_to(source))] = done
    _check_facets(selected, facets)
    rows = [selected[i] for i in sorted(selected)]
    tables["index.json"] = (json.dumps({"catalogues": rows}, indent=2) + "\n").encode()
    combined = _file(Path(combined_catalogue))
    header = fits.getheader(combined, 1)
    if (header.get("RESASEC"), header.get("NFACETS"), header.get("NCATS")) != (
        resolution, len(facets), len(facets)
    ):
        raise ValueError(f"Wrong resolution or incomplete combined field catalogue: {combined}")
    tables["combined/" + combined.name] = combined
    return {"catalogues": tables, "maps": maps}
