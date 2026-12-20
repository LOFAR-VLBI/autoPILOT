"""Local-only round trips. No SURF configuration or network destination needed."""

import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from astropy.table import Table

from autoPILOT.ilotss.archiving_utils import archive_surf_tape as archive
from autoPILOT.ilotss.archiving_utils import retrieve_surf_tape as restore


def write(path, data=b"test"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return path


def local_transfer(command, *args, **kwargs):
    """Stand in for rclone on machines without its executable."""
    if command[0] != "rclone":
        return original_run(command, *args, **kwargs)
    op, src, dst = command[1:4]
    src, dst = Path(src), Path(dst)
    if op == "check":
        name = command[-1].lstrip("/")
        assert (src/name).read_bytes() == (dst/name).read_bytes()
    elif op == "copyto":
        if dst.exists() and "--immutable" in command and src.read_bytes() != dst.read_bytes():
            raise subprocess.CalledProcessError(1, command)
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dst)
    else:
        raise AssertionError(command)


original_run = subprocess.run


class FacetArchives(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.stage, self.remote, self.output = (self.root / p for p in ("stage", "remote", "output"))
        self.opts = dict(destination=str(self.remote), cleanup_tar=True)
        self.run = self.root / "VLBI_facet_subtract_L858656_2026_11_29-22_51_56"
        self.results = self.run / "results_VLBI_facet_subtract"
        self.info = write(self.results / "polygon_info.csv",
                          b'idx,polygon_file,poly_center\n9,poly_0.reg,"[135deg,72deg]"\n')
        write(self.results / "facet_layout_L858650.png")
        write(self.results / "poly_0.reg")
        write(self.run / "facet-imaging-polygons/facet_00.reg")
        self.ms = self.results / "facet_00_L858656_uv.dp3concat.sub.ms.concat.ms"
        for sub in ("", "ANTENNA", "FIELD", "DATA_DESCRIPTION", "SPECTRAL_WINDOW", "POLARIZATION"):
            write(self.ms / sub / "table.dat")
        write(self.ms / "table.f3", os.urandom(50123))
        write(self.run / "jobstore/worker")
        if not shutil.which("rclone"):
            self.enterContext(patch.object(subprocess, "run", side_effect=local_transfer))

    def subtract(self):
        return archive.archive_pilot_facet_subtraction(self.results, self.stage, part_bytes=32768, **self.opts)

    def test_subtraction_and_retry(self):
        receipt = self.subtract()
        self.assertEqual(self.subtract()["manifest_sha256"], receipt["manifest_sha256"])
        self.assertGreater(len(receipt["parts"]), 2)
        self.assertEqual(receipt["observation_id"], "L858656")
        self.assertFalse(any(f.is_file() for f in self.stage.rglob("*")))
        result = restore.retrieve_pilot_products(receipt, self.output)
        self.assertEqual((self.ms/"table.f3").read_bytes(),
                         (result/self.results.name/self.ms.name/"table.f3").read_bytes())
        self.assertTrue((result/"facet-imaging-polygons/facet_00.reg").exists())
        self.assertFalse((result/"jobstore").exists())
        with self.assertRaises(FileExistsError):
            restore.retrieve_pilot_products(receipt, self.output)
        geo = restore.retrieve_pilot_products(receipt, self.root/"partial", groups="geometry")
        self.assertTrue((geo/self.results.name/"polygon_info.csv").exists())
        self.assertFalse((geo/self.results.name/self.ms.name).exists())

    def test_damage_never_publishes(self):
        receipt = self.subtract()
        part = Path(receipt["parts"]["facet_00.00000.zst"]["remote_path"])
        data = part.read_bytes()
        part.write_bytes(data[:-1] + bytes([data[-1] ^ 1]))
        with self.assertRaisesRegex(ValueError, "Invalid archive part"):
            restore.retrieve_pilot_products(receipt, self.output)
        self.assertFalse((self.output/self.run.name).exists())
        part.write_bytes(data)
        manifest = Path(receipt["manifest"]["remote_path"])
        manifest.write_text("{}")
        with self.assertRaisesRegex(ValueError, "manifest checksum"):
            restore.retrieve_pilot_products(receipt, self.output)

    def test_incomplete_or_duplicate_geometry(self):
        with self.info.open("a") as out:
            out.write('9,poly_2.reg,"[135deg,72deg]"\n')
        with self.assertRaises(ValueError):
            self.subtract()
        self.assertFalse(self.remote.exists())

    def test_wrong_observation_or_missing_subtable(self):
        (self.ms/"FIELD/table.dat").unlink()
        with self.assertRaises(ValueError):
            self.subtract()
        self.ms.rename(self.ms.with_name(self.ms.name.replace("858656","12345")))
        with self.assertRaises(ValueError):
            self.subtract()
        self.assertFalse(self.remote.exists())

    def test_inside_source(self):
        with self.assertRaises(ValueError):
            archive.archive_pilot_facet_subtraction(self.run, self.run/"bad", **self.opts)
        self.assertFalse(self.remote.exists())

    def test_imaging(self):
        source = self.root/"VLBI_facet_imaging_Lfacet_0.3asec_2026_12_06-23_13_17"
        results = source/"results_VLBI_facet_imaging"
        def send():
            return archive.archive_pilot_facet_imaging(
                results, self.stage, observation_id=858656, polygon_info=self.info, **self.opts)
        prefix = "trimmed_facet_00_0.3asec-MFS-"
        for kind in ("image", "model", "residual"):
            for suffix in ("", "-pb"):
                write(results/(prefix+kind+suffix+".fits"))
        write(results/"facet_00_0.3asec-MFS-image.fits", b"interim")
        write(results/"facet_00_0.3asec-d0001-MFS-psf.fits")
        with self.assertRaises(ValueError):
            send()
        self.assertFalse(self.remote.exists())
        write(results/"facet_00_0.3asec-d0000-MFS-psf.fits")
        write(results/"mosaic.fits")
        receipt = send()
        pairs = restore.retrieve_pilot_products(receipt, self.output, groups="restored")
        self.assertEqual(len(list(pairs.rglob("*.fits"))), 2)
        result = restore.retrieve_pilot_products(receipt, self.root/"full")
        self.assertEqual(len(list(result.rglob("*.fits"))), 9)
        self.assertFalse((result/results.name/"facet_00_0.3asec-MFS-image.fits").exists())

    def test_catalogue(self):
        source = self.root/"catalogues"
        key = "facet_00_6.0asec"
        directory = source/"6.0asec"/key
        pair = dict(facet=0, resolution_arcsec=6.0, key=key)
        paths = {kind: write(directory/f"intrinsic-{key}-final.{kind}.fits").name
                 for kind in ("srl", "gaul", "rms", "mask", "model", "resid")}
        write(directory/"complete.json", json.dumps(dict(
            request=dict(pair=pair), products=paths)).encode())
        row = dict(**pair, state="complete", source_catalogue=str(directory/paths["srl"]),
                   gaussian_catalogue=str((directory/paths["gaul"]).relative_to(source)))
        combined = self.root/"field.fits"
        Table({"RA":[135.0]}, meta=dict(NCATS=1,NFACETS=1,RESASEC=6.0)).write(combined)
        def send():
            return archive.archive_pilot_cataloguing(
                source, self.stage, observation_id="L858656", polygon_info=self.info,
                resolution=6, run_id="accepted-01", combined_catalogue=combined, **self.opts)
        index = source/"index.json"
        index.write_text(json.dumps({"catalogues":[row, row]}))
        with self.assertRaises(ValueError):
            send()
        index.write_text(json.dumps({"catalogues":[dict(row,state="failed")]}))
        with self.assertRaises(ValueError):
            send()
        self.assertFalse(self.remote.exists())
        index.write_text(json.dumps({"catalogues":[row,dict(row,resolution_arcsec=3.0)]}))
        result = restore.retrieve_pilot_products(send(), self.output)
        rows = json.loads((result/"index.json").read_text())["catalogues"]
        self.assertEqual(len(rows), 1)
        self.assertFalse(Path(rows[0]["source_catalogue"]).is_absolute())
        self.assertTrue((result/rows[0]["source_catalogue"]).is_file())
        self.assertTrue((result/"combined/field.fits").is_file())
        self.assertEqual(len(list(result.rglob("*.fits"))), 5)
        Table({"RA":[135.0]}, meta=dict(NCATS=0,NFACETS=1,RESASEC=6.0)).write(combined, overwrite=True)
        with self.assertRaisesRegex(ValueError, "incomplete combined"):
            send()

    def test_failed_transfer_keeps_part_without_manifest(self):
        def fail_transfer(command, *args, **kwargs):
            if command[0] == "rclone":
                raise subprocess.CalledProcessError(1, command)
            return original_run(command, *args, **kwargs)

        with patch.object(subprocess, "run", side_effect=fail_transfer):
            with self.assertRaises(subprocess.CalledProcessError):
                self.subtract()
        self.assertTrue(list(self.stage.rglob("*.zst")))
        self.assertFalse(list(self.remote.rglob("manifest.json")))
        self.assertEqual(self.subtract()["status"], "verified")

    def test_nested_link_is_rejected(self):
        (self.ms / "external").symlink_to(self.info)
        with self.assertRaisesRegex(ValueError, "Unexpected link"):
            self.subtract()
        self.assertFalse(list(self.remote.rglob("manifest.json")))

    def test_missing_part_and_invalid_selection(self):
        receipt = self.subtract()
        with self.assertRaises(ValueError):
            restore.retrieve_pilot_products(receipt, self.output, groups=["facet_99"])
        Path(receipt["parts"]["facet_00.00001.zst"]["remote_path"]).unlink()
        with self.assertRaises((FileNotFoundError, subprocess.CalledProcessError)):
            restore.retrieve_pilot_products(receipt, self.output, groups="facet_00")
        self.assertFalse((self.output / self.run.name).exists())

    def test_conflicting_staging_and_observation(self):
        self.opts["destination"] = str(self.stage)
        with self.assertRaises(ValueError):
            self.subtract()
        with self.assertRaisesRegex(ValueError, "does not belong"):
            archive.archive_pilot_facet_imaging(
                self.root, self.stage, polygon_info=self.info, observation_id="L999")
        self.assertFalse(self.stage.exists())

    def test_existing_tar_archive(self):
        run = self.root/"VLBI_delay-calibration_L858656_2026_11_09-22_08_52"
        results = run/"results_VLBI_delay-calibration"
        write(results/"merged.h5")
        write(results/"input.dp3-concat/table.dat")
        receipt = archive.archive_pilot_delay_calibration(run, self.stage, **self.opts)
        result = restore.retrieve_surf_archive(receipt["remote_path"], self.output)
        self.assertEqual(list(result.rglob("*.h5")), [result/results.name/"merged.h5"])
        self.assertFalse(list(result.rglob("table.dat")))


if __name__ == "__main__":
    unittest.main()
