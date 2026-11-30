"""Exercise selection safeguards without requiring FITS/PyBDSF locally."""
import argparse
from pathlib import Path
import tempfile
import unittest
import subprocess
import sys

from autoPILOT.ilotss.cataloguing_utils import catalogue_facets as module

SCRIPT = Path(module.__file__).resolve()


class DiscoveryChecks(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.images = self.root / "images"
        self.images.mkdir()
        self.regions = self.root / "regions"
        self.regions.mkdir()
        (self.regions / "facet_45.reg").write_text("fk5\npolygon(1,2,3,4,5,6)\n")
        self.args = argparse.Namespace(images=[self.images], regions=self.regions,
                                       facet=None, resolution=None, min_age=0, require_log=False)

    def pair(self, folder=None, prefix="", both=True):
        folder = folder or self.images
        folder.mkdir(parents=True, exist_ok=True)
        intrinsic = folder / (prefix + "facet_45_6.0asec-MFS-image-pb.fits")
        intrinsic.write_bytes(b"intrinsic")
        if both:
            intrinsic.with_name(intrinsic.name.replace("-pb.fits", ".fits")).write_bytes(b"apparent")
        return intrinsic

    def test_channels_models_and_unpaired_images_are_excluded(self):
        self.pair(both=False)
        (self.images / "facet_45_6.0asec-0001-image-pb.fits").touch()
        (self.images / "facet_45_6.0asec-MFS-model-pb.fits").touch()
        pairs, skipped = module.discover(self.args)
        self.assertEqual(pairs, [])
        self.assertEqual([s["reason"] for s in skipped], ["missing apparent image"])

    def test_trimmed_pair_is_preferred_once(self):
        self.pair()
        preferred = self.pair(self.images / "trimmed", prefix="trimmed_")
        self.args.images.append(self.images)  # overlapping search roots
        pairs, skipped = module.discover(self.args)
        self.assertEqual(len(pairs), 1)
        self.assertEqual(pairs[0]["intrinsic"]["path"], str(preferred.resolve()))
        self.assertEqual(skipped, [])

    def test_different_imaging_runs_are_ambiguous(self):
        self.pair()
        self.pair(self.images / "another-run")
        with self.assertRaisesRegex(ValueError, "Multiple image pairs"):
            module.discover(self.args)

    def test_processing_images_need_completed_wsclean_log(self):
        folder = self.images / "PROCESSING" / "worker"
        self.pair(folder)
        pairs, skipped = module.discover(self.args)
        self.assertEqual(pairs, [])
        self.assertEqual(skipped[0]["reason"], "WSClean not complete")
        (folder / "wsclean.log").write_text("Job timings of the whole run:\n")
        self.assertEqual(len(module.discover(self.args)[0]), 1)

    def test_missing_boundary_is_an_error(self):
        self.pair()
        (self.regions / "facet_45.reg").unlink()
        with self.assertRaisesRegex(ValueError, "Missing facet boundary"):
            module.discover(self.args)

    def test_resolution_filter_does_not_mix_catalogues(self):
        self.pair()
        self.args.resolution = [0.3]
        self.assertEqual(module.discover(self.args)[0], [])

    def test_upstream_shell_paths_are_checked_before_any_writes(self):
        output = self.root / "catalogues with spaces"
        result = subprocess.run([sys.executable, str(SCRIPT), str(self.images),
                                 "--regions", str(self.regions), "--output", str(output), "--dry-run"],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 2)
        self.assertIn("without spaces or shell metacharacters", result.stderr)
        self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main()
