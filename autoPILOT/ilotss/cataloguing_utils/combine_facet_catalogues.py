#!/usr/bin/env python3
"""Combine one field's PyBDSF source catalogues at a single resolution."""

import argparse
import csv
import json
from pathlib import Path
import re

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table, vstack
import numpy as np


def read_centres(polygon_info):
    """Read the imaging phase centres from PILOT's polygon_info.csv."""
    centres = {}
    with polygon_info.open(newline="") as stream:
        rows = csv.DictReader(stream)
        if not {"polygon_file", "poly_center"}.issubset(rows.fieldnames or []):
            raise ValueError(f"{polygon_info} needs polygon_file and poly_center columns")
        for row in rows:
            # Use the polygon number, since idx numbers the calibrator directions.
            polygon = Path(row["polygon_file"]).name
            match = re.fullmatch(r"(?:poly|facet)_(\d+)\.reg", polygon)
            if not match:
                raise ValueError(f"Unrecognised facet polygon: {polygon}")
            facet = int(match[1])
            if facet in centres:
                raise ValueError(f"Multiple centres for facet {facet} in {polygon_info}")
            ra, dec = row["poly_center"].strip("[] ").split(",")
            centre = SkyCoord(ra.strip(), dec.strip(), frame="fk5")
            if not np.isfinite(centre.spherical.lon) or not np.isfinite(centre.spherical.lat):
                raise ValueError(f"Invalid phase centre for facet {facet}: {row['poly_center']}")
            centres[facet] = centre
    if not centres:
        raise ValueError(f"No facet centres in {polygon_info}")
    return centres


def combine(catalogues, polygon_info, resolution):
    centres = read_centres(polygon_info)
    facet_ids = np.array(sorted(centres))
    coordinates = SkyCoord([centres[facet] for facet in facet_ids])
    index = json.loads((catalogues / "index.json").read_text())
    paths = {}
    for row in index["catalogues"]:
        if row["state"] not in {"complete", "existing"} or row["resolution_arcsec"] != resolution:
            continue
        facet = row["facet"]
        if facet in paths:
            raise ValueError(f"Multiple source catalogues for facet {facet} at {resolution:g} arcsec")
        if facet not in centres:
            raise ValueError(f"No phase centre for facet {facet} in {polygon_info}")
        paths[facet] = catalogues / row["source_catalogue"]
    if not paths:
        raise ValueError(f"No completed source catalogues at {resolution:g} arcsec in {catalogues}")

    tables = []
    total = 0
    for facet, path in sorted(paths.items()):
        table = Table.read(path, format="fits")
        total += len(table)
        ra, dec = table["RA"], table["DEC"]
        if any(np.ma.getmaskarray(col).any() or not np.isfinite(col).all() for col in (ra, dec)):
            raise ValueError(f"Invalid source coordinates in {path}")
        sources = SkyCoord(ra.quantity, dec.quantity, frame="fk5")
        # Compare with every centre, including facets with no catalogue yet.
        separations = sources[:, None].separation(coordinates[None, :])
        owners = facet_ids[np.argmin(separations, axis=1)]
        selected = table[owners == facet]
        selected["Facet_id"] = np.full(len(selected), facet, dtype=np.int32)
        # Input headers describe individual images and beams.
        selected.meta.clear()
        tables.append(selected)

    field = vstack(tables, join_type="exact", metadata_conflicts="error")
    field.meta.update(RESASEC=resolution, NFACETS=len(centres), NCATS=len(paths))
    return field, total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalogues", type=Path, help="Facet catalogue directory containing index.json")
    parser.add_argument("--polygon-info", required=True, type=Path,
                        help="PILOT polygon_info.csv for the full field")
    parser.add_argument("--resolution", required=True, type=float, help="Resolution in arcsec")
    parser.add_argument("--output", required=True, type=Path, help="New field source catalogue FITS file")
    args = parser.parse_args()
    try:
        field, total = combine(args.catalogues, args.polygon_info, args.resolution)
        field.write(args.output, format="fits")
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))
    print(f"Wrote {len(field)} of {total} detections from "
          f"{field.meta['NCATS']} of {field.meta['NFACETS']} facets to {args.output}")


if __name__ == "__main__":
    main()
