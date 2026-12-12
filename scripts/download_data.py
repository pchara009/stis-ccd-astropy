#!/usr/bin/env python
# SPDX-License-Identifier: BSD-3-Clause
"""Find and download raw HST/STIS CCD files from MAST with astroquery.

  python scripts/download_data.py search "NGC 6397"
  python scripts/download_data.py get <science_obs_id> --days 4
"""
import argparse
from pathlib import Path

from astroquery.mast import Observations


def raw_products(observations, folder, limit):
    """Download up to `limit` raw files belonging to the given observations."""
    folder.mkdir(parents=True, exist_ok=True)
    products = Observations.get_product_list(observations)
    raw = Observations.filter_products(products, productSubGroupDescription="RAW")[:limit]
    if len(raw) == 0:
        print(f"No raw files found for {folder.name}")
        return
    result = Observations.download_products(raw, download_dir=str(folder / "_mast"))
    for path in result["Local Path"]:
        Path(path).replace(folder / Path(path).name)
    print(f"{folder.name}: {len(raw)} file(s)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("search").add_argument("object")
    get = sub.add_parser("get")
    get.add_argument("obs_id")
    get.add_argument("--days", type=float, default=4)
    get.add_argument("--limit", type=int, default=10)
    args = parser.parse_args()

    if args.command == "search":
        table = Observations.query_criteria(
            objectname=args.object, radius="0.05 deg", obs_collection="HST",
            instrument_name="STIS/CCD", dataproduct_type="image", dataRights="PUBLIC",
        )
        table["obs_id", "target_name", "filters", "t_exptime", "t_min"].pprint_all()
        return

    science = Observations.query_criteria(obs_id=args.obs_id, obs_collection="HST")
    if len(science) == 0:
        raise SystemExit("Science observation not found")
    raw_products(science, Path("data/science"), 1)
    date = float(science["t_min"][0])  # Modified Julian Date
    for kind in ("BIAS", "DARK"):
        cals = Observations.query_criteria(
            obs_collection="HST", instrument_name="STIS/CCD", target_name=kind,
            t_min=[date - args.days, date + args.days], dataRights="PUBLIC",
        )
        if len(cals) == 0:
            print(f"No {kind} frames found; try a larger --days")
            continue
        raw_products(cals, Path("data") / kind.lower(), args.limit)


if __name__ == "__main__":
    main()
