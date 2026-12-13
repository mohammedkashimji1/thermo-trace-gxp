#!/usr/bin/env python3
"""
ThermoTrace GxP v2.0 — Command-Line Interface & Local HTTP Server
Usage:
  python3 cli.py --scenario door_ajar --product pentavalent_vvm14 --tau 39.71
  python3 cli.py --csv sample_data/clinic_door_ajar.csv --product opv_vvm2
  python3 cli.py --serve --port 8080
"""
from __future__ import annotations
import argparse
import csv
import http.server
import json
import os
import socketserver
import sys
from typing import List, Tuple

from thermoguard_engine import (
    PRODUCT_CATALOG,
    THERMAL_BUFFER_PRESETS,
    evaluate_telemetry_series,
)


def parse_csv_file(filepath: str) -> Tuple[List[float], List[float]]:
    hours: List[float] = []
    temps: List[float] = []
    with open(filepath, "r", encoding="utf-8") as f:
        reader = csv.reader(f)
        for row in reader:
            if not row or row[0].strip().startswith("#"):
                continue
            try:
                h = float(row[0].strip())
                t = float(row[1].strip())
                hours.append(h)
                temps.append(t)
            except (ValueError, IndexError):
                continue
    return hours, temps


def main() -> int:
    parser = argparse.ArgumentParser(
        description="ThermoTrace GxP v2.0 — Biopharmaceutical Cold-Chain Excursion & Arrhenius Kinetics CLI"
    )
    parser.add_argument(
        "--product",
        default="pentavalent_vvm14",
        choices=list(PRODUCT_CATALOG.keys()),
        help="Biopharmaceutical or vaccine stability profile ID",
    )
    parser.add_argument(
        "--csv",
        type=str,
        default=None,
        help="Path to a two-column (timestamp_hours, temperature_c) CSV logger file",
    )
    parser.add_argument(
        "--tau",
        type=float,
        default=0.0,
        help="Newton's Law of Cooling thermal buffer time constant in minutes (e.g. 39.71 for Glycol Bottle)",
    )
    parser.add_argument(
        "--prior-vvm",
        type=float,
        default=12.0,
        help="Prior VVM life consumed (%) before this excursion leg",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Emit full JSON evaluation output",
    )
    parser.add_argument(
        "--serve",
        action="store_true",
        help="Start local HTTP server hosting the ThermoTrace GxP web workbench",
    )
    parser.add_argument(
        "--port",
        type=int,
        default=8080,
        help="HTTP server port when using --serve (default: 8080)",
    )
    args = parser.parse_args()

    if args.serve:
        web_dir = os.path.abspath(os.path.dirname(__file__))
        os.chdir(web_dir)
        handler = http.server.SimpleHTTPRequestHandler
        with socketserver.TCPServer(("127.0.0.1", args.port), handler) as httpd:
            print(f"Serving ThermoTrace GxP v2.0 at http://127.0.0.1:{args.port}/thermoguard_gxp.html")
            httpd.serve_forever()
        return 0

    if args.csv:
        hours, temps = parse_csv_file(args.csv)
    else:
        # Default clinic refrigerator door-ajar scenario
        pts = [
            (0, 4.5), (2, 4.6), (4, 4.4), (6, 4.8), (8, 7.9), (10, 10.6),
            (12, 12.4), (14, 13.8), (16, 13.1), (18, 11.2), (20, 8.9),
            (22, 6.4), (24, 4.9), (28, 4.5), (32, 4.4), (36, 4.5),
            (40, 4.6), (44, 4.5), (48, 4.4),
        ]
        hours = [float(p[0]) for p in pts]
        temps = [float(p[1]) for p in pts]

    res = evaluate_telemetry_series(
        hours,
        temps,
        product_id=args.product,
        initial_vvm_used_pct=args.prior_vvm,
        tau_minutes=args.tau,
    )

    if args.json:
        print(json.dumps(res, indent=2))
    else:
        print("=" * 78)
        print("THERMOGUARD GxP v2.0 — COLD-CHAIN EXCURSION DISPOSITION SUMMARY")
        print("=" * 78)
        print(f"Product Profile      : {res['product']['name']}")
        print(f"Monitored Duration   : {res['total_hours']:.2f} h ({res['sample_count']} logger points)")
        print(f"Thermal Buffer (tau) : {res['tau_minutes']:.2f} min")
        print(f"Raw Air Min/Max/MKT  : {res['raw_air_min_c']:.2f}°C / {res['raw_air_max_c']:.2f}°C / MKT {res['raw_air_mkt_c']:.2f}°C")
        print(f"Vial Min/Max/Mean    : {res['min_temp_c']:.2f}°C / {res['max_temp_c']:.2f}°C / Mean {res['arithmetic_mean_c']:.2f}°C")
        print(f"USP <1079.2> MKT     : {res['mkt_usp_default_c']:.2f}°C (Worst-24h MKT: {res['max_24h_mkt_c']:.2f}°C)")
        print(f"VVM Life Consumed    : {res['initial_vvm_used_pct']:.2f}% + {res['vvm_added_pct']:.3f}% = {res['cumulative_vvm_pct']:.2f}% ({res['product']['vvm_type']})")
        print(f"Equiv. Ref Shelf Loss: {res['equiv_ref_days_consumed']:.2f} d (Net accelerated loss: +{res['net_extra_shelf_days_lost']:.2f} d)")
        print(f"SHA-256 Audit Hash   : {res['sha256_manifest']}")
        print(f"FINAL DISPOSITION    : [{res['disposition_label']}]")
        for r in res["reasons"]:
            print(f"  - {r}")
        print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
