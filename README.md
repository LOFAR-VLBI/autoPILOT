# autoPILOT
Contains scripts used for running the HBA component of the LoTSS survey.

## ILoTSS utilities

Run the examples below from the repository root, or install autoPILOT with
`python -m pip install .`. The ILoTSS code lives in the installed package:

```text
autoPILOT/ilotss/
  assess_calibrators.py           # compatibility import for the ILoTSS DAG
  calibrator_utils/
    assess_calibrators.py          # assessment and ranking
    build_template.py              # reference template generation
    calibrator_medians_cache.h5    # reference template
  archiving_utils/
    archive_surf_tape.py           # packaging and verified upload
    facet_products.py              # selection of final facet and catalogue products
    facet_stream.py                # multipart Zstandard tar streams
    retrieve_surf_tape.py          # download and restore
  cataloguing_utils/
    catalogue_facets.py            # DDF tiered source finding on facet images
  OLD/
    check_ddf_output.py
    cleanup_recalibration.py
    compress_archived.py
    create_ilotss_db.py
    monitor-ilotss.py              # legacy orchestration
```

The installed `monitor_ilotss` command runs the legacy script in `ilotss/OLD/`
and creates run directories in the current working directory.
The archiver is a standalone utility and awaits integration into orchestration.
`autoPILOT/utils/calibrator_utils.py` serves the other legacy monitors.

### Calibrator assessment

```python
from autoPILOT.ilotss.calibrator_utils import DEFAULT_TEMPLATE
from autoPILOT.ilotss.calibrator_utils.assess_calibrators import assess_and_compare

ranked = assess_and_compare(DEFAULT_TEMPLATE, ["/path/to/cal_solutions.h5"])
```

Alternatively, use `python -m autoPILOT.ilotss.calibrator_utils.assess_calibrators
--template <template.h5> --h5 <cal_solutions.h5> ...`.

Build a new assessment cache from completed LINC calibrator runs.

```bash
python -m autoPILOT.ilotss.calibrator_utils.build_template \
  --input-glob '/data/calibrators/LINC_calibrator_L*/results_LINC_calibrator/cal_solutions.h5' \
  --output-dir /data/calibrator-template
```

The builder writes `calibrator_medians_cache.h5` and diagnostic plots. Use
`--recompute` to rebuild an existing cache, or `--write-linc-template` to
also write the separate LINC-format `template_median.h5`.

### Calibrator archiving

```python
from autoPILOT.ilotss.archiving_utils.archive_surf_tape import archive_linc_calibrator

receipt = archive_linc_calibrator(
    "/data/published/LINC_calibrator_L858674_2026_11_07-18_29_32",
    "/data/archive-staging",
    rclone_config="/path/to/maca_ilotss.conf",
    cleanup_tar=True,
)
```

The default destination is `maca_ilotss:LINC_calibrators`. Set
`RCLONE_CONFIG_DIR` to the directory containing `maca_ilotss.conf` or pass
its path as `rclone_config`. rclone uses the macaroon when it uploads, and
an authentication error fails the archive call. The function returns a
receipt after verification. Pass `destination` to choose a different archive.

Supply the **published successful run** or its `results_LINC_calibrator/`
directory. The caller remains responsible for scientific validation. The
archiver checks for the LINC calibrator solution file, JSON summary,
inspection products, logs and sky models. It requires all four
raw solution files when the run settings enable them. The tar includes every
entry in the run directory, including any Measurement Sets. It stores symbolic
links with their original targets.

The uncompressed tar uses the published directory name with a `.tar` suffix
and preserves the directory layout. Keep published runs stable while archiving.
A retry can reuse a same-name archive with matching size and checksum. A
conflicting archive causes an error.

Uploads use [rclone's immutable copy option](https://rclone.org/docs/#immutable).
With an explicit SURF WebDAV macaroon config, the archiver compares the local tar
with the size and Adler-32 checksum stored by dCache, using a metadata-only
request. Other configurations use [rclone readback](https://rclone.org/commands/rclone_check/),
which requires download access. Set `cleanup_tar=True` to remove the staged tar
after verification. In that case the receipt has `archive_path=None`.
The receipt records `verified`, the tar size and Adler-32, and the verification
method after the archive check.

Restore an online archive using its remote path. Stage tape-only files with
SURF ADA before calling the restore function. [SURF staging documentation](https://doc.spider.surfsara.nl/en/latest/Pages/storage/ada-interface.html#staging)

```python
from autoPILOT.ilotss.archiving_utils.retrieve_surf_tape import retrieve_surf_archive

restored = retrieve_surf_archive(
    receipt["remote_path"], "/data/restored", rclone_config="/path/to/maca_ilotss.conf"
)
```

### LINC target archiving

Use `archive_linc_target(run_directory, archive_directory)` from
`archive_surf_tape`. It returns separate receipts for
`solutions-and-diagnostics` and `averaged-ms`. Both archives keep the published
run name, including its timestamp, as the tar filename. Under
`maca_ilotss:LINC_target_NL`, the first archive contains the non-MS products
under `results_LINC_target/`. The second contains the averaged
`*_pre-cal.ms` sets. Full-resolution `*.dp3concat` sets stay outside both
archives.

Use each receipt's `remote_path` with `retrieve_surf_archive`. Choose separate
output directories when restoring both archives from the same run.

### DDF-pipeline archiving and restore

`archive_ddf_pipeline` writes LoTSS-style tars under `maca_ilotss:DDF-pipeline/L<obsid>/`.
Restore the default split UV bundles together into a new run directory.

```python
from autoPILOT.ilotss.archiving_utils.retrieve_surf_tape import retrieve_ddf_pipeline

restored = retrieve_ddf_pipeline("L2019041", "/data/restored/L2019041")
```

Pass `products="images"` for images alone, or select other tar names without
the `.tar` suffix. The retriever includes `uv_misc` with `uv_L<obsid>` and
checks that the restored links resolve. You can also pass explicit tar paths.

### DD-calibration archiving

`archive_pilot_dd_calibration` archives a finished widefield run to
`maca_ilotss:VLBI_dd-calibration/<run>.tar`. It keeps `merged.h5`, the images,
QA products, configuration files and published logs. The individual solution
H5s and MeasurementSets are excluded. Restore by timestamped run name for
intermediate imaging or facet subtraction after DD-cal finalization.

```python
from autoPILOT.ilotss.archiving_utils.retrieve_surf_tape import retrieve_pilot_dd_calibration

restored = retrieve_pilot_dd_calibration(
    "VLBI_dd-calibration_L858656_2026_11_19-11_42_12", "/data/restored"
)
```

### Final facet and catalogue archives

Call these helpers after accepting a published run. They are standalone and
do not submit processing jobs, delete science files or mark an Airflow task
successful. Each writes to `<destination>/L<obsid>/<run>/`. Pass a different
`destination` for a test or a parallel workflow with the same run name.
The new format needs `rclone` and `zstd` on PATH. The standard library
must support `tarfile.data_filter` for restore.

| Function | Default destination | Independently restorable groups |
|---|---|---|
| `archive_pilot_facet_subtraction` | `maca_ilotss:VLBI_facet_subtract` | `geometry` and one group per final calibrated MS, e.g. `facet_45` |
| `archive_pilot_facet_imaging` | `maca_ilotss:VLBI_facet_imaging` | `restored` (trimmed apparent and PB pairs), `auxiliary` (models, residuals, PSFs) and `mosaic` when `mosaic.fits` exists |
| `archive_pilot_cataloguing` | `maca_ilotss:VLBI_cataloguing` | `catalogues` (field, SRL, GAUL, relative index, receipts and polygon table) and `maps` (RMS and mask) |

Archive subtraction once. Archive imaging and cataloguing once per accepted
resolution. Supply the target observation explicitly for the latter two
because the imaging run names use `Lfacet`. The catalogue run ID should
identify the accepted rollout. Keep the inputs stable throughout packaging.

```python
import json
from pathlib import Path
from autoPILOT.ilotss.archiving_utils import archive_surf_tape as archive
from autoPILOT.ilotss.archiving_utils.retrieve_surf_tape import retrieve_pilot_products

field = Path("/data/OUTPUT/P136+72")
sub = field / "VLBI_facet_subtract_L858656_2026_11_29-22_51_56"
image = field / "VLBI_facet_imaging_Lfacet_6.0asec_2026_12_06-16_01_32"
polygons = sub / "results_VLBI_facet_subtract/polygon_info.csv"
options = dict(archive_directory="/data/staging", cleanup_tar=True,
               rclone_config="/path/to/maca_ilotss.conf")

def save(receipt):
    Path(receipt["run"] + ".receipt.json").write_text(json.dumps(receipt, indent=2))

save(archive.archive_pilot_facet_subtraction(sub, **options))
save(archive.archive_pilot_facet_imaging(
    image, observation_id="L858656", polygon_info=polygons, **options))
save(archive.archive_pilot_cataloguing(
    "/data/catalogues", observation_id="L858656", run_id="rollout-20261209",
    polygon_info=polygons, resolution=6.0,
    combined_catalogue="/data/combined/P136+72-6.0asec.srl.fits", **options))

receipt = json.loads(Path(sub.name + ".receipt.json").read_text())
restored = retrieve_pilot_products(
    receipt, "/data/recovered", groups=["geometry", "facet_45"],
    rclone_config=options["rclone_config"])
```

The expected facet numbers come from `polygon_file` in `polygon_info.csv`.
Subtraction requires a layout, polygon regions and the final concatenated MS
for every polygon. The geometry group includes `facet-imaging-polygons` when
present. Imaging requires the six trimmed maps and either one PSF or a
contiguous numbered PSF set per facet. Check the expected number of PSFs in
the imaging QA. Cataloguing expects `catalogue_facets` outputs and the
combined source FITS produced by `combine_facet_catalogues`. Its `RESASEC`,
`NFACETS` and `NCATS` must match the requested resolution and full geometry.
The original completion receipts remain provenance records. The archived
index uses relative paths and covers only the requested resolution.

Each group is a tar stream split every 49 GB before lossless compression
(configurable with `part_bytes`). Each part is verified with the existing
immutable upload and dCache or readback checks. With `cleanup_tar=True`
the local staging copy of each verified part is released immediately.
The manifest is uploaded last. Save the returned receipt outside the staging
directory. A retry should use the same inputs, part size and software.
Transfer verification alone does not establish tape residency.

Stage offline parts and the manifest before retrieval. Omit `groups` to
restore the whole run. Retrieval checks the manifest, part order, sizes and
SHA-256 hashes, then checks the decoded tar streams before publishing the
output directory. Use a fresh output location for another selection from
the same run. Existing single-tar archives still use `retrieve_surf_archive`.

### Facet image catalogues

Run DDF-pipeline's tiered PyBDSF finder on completed facet images in a DDF
container/environment:

```bash
python -m autoPILOT.ilotss.cataloguing_utils.catalogue_facets \
  /data/facets --regions /data/regions --output /data/catalogues \
  --ddf-root /path/to/ddf-pipeline --ncores 4
```

Pairs apparent and PB-corrected MFS images, applies facet boundaries, and writes
source/Gaussian FITS catalogues and diagnostic maps per facet and resolution.
Reruns reuse completed results. Add `--dry-run` to preview; see `--help` for
selection options. Output paths must be outside the image tree and contain no spaces.

# Requirements

Pip-installable Python requirements are listed in `requirements.txt`. These can be installed via

```bash
pip install -r requirements.txt
```

Other requirements are:

* https://git.astron.nl/astron-sdc/lofar_stager_api.git
* https://github.com/mhardcastle/lotss-query
* https://github.com/mhardcastle/ddf-pipeline (ddf-pipeline/utils and ddf-pipeline/scripts on PYTHONPATH)
* https://github.com/LOFAR-VLBI/lofar-vlbi-pipeline

# Environment setup
The following environment variables should be set:

* `DDF_PIPELINE_CLUSTER`: the name of the cluster you are running on, e.g. `cosma`, `spider`, `Herts` etc.
* `DATA_DIR`: directory where data will be stored while processing.
* `LOFAR_SINGULARITY`: path to an Apptainer/Singularity container with the required processing software.
* `$HOME/.surveys` with surveys database login credentials.
* `$HOME/.stagingrc` with LTA login credentials.
