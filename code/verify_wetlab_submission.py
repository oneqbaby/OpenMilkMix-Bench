#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
OpenMilkMix-Bench Benchtop Submission Range & Schema Checker
============================================================
Checks physical unit bounds and schema completeness for benchtop measurements
collected under the proposed unvalidated protocol (protocol/Wet_Lab_and_Kitchen_ReTest_SOP.md).

NOTE:
- For non-feeding benchtop test data ONLY (all physical test samples must be discarded).
- Does NOT validate clinical efficacy or certify ISO compliance.
- Wet-sieve residue contains retained interstitial liquid and free-milk film; any dry-solid
  conversion from wet mass is strictly an uncalibrated rough heuristic unless Track A 105 C
  oven-drying to constant weight is performed.
"""

import argparse
import sys


def validate_submission(volume_ml: float, powder_g: float, water_temp_c: float,
                        foam_mm: float, net_sieve_wet_g: float, core_temp_c: float) -> int:
    errors = []
    warnings = []

    if not (30.0 <= volume_ml <= 360.0):
        errors.append(f"Water volume {volume_ml} mL outside plausible benchtop test range [30, 360] mL.")
    expected_powder = (volume_ml / 100.0) * 13.5
    if abs(powder_g - expected_powder) > 0.35 * expected_powder:
        warnings.append(
            f"Powder mass {powder_g:.1f} g differs >35% from 13.5 g/100 mL reference ({expected_powder:.1f} g); verify product scoop ratio."
        )
    if not (20.0 <= water_temp_c <= 80.0):
        errors.append(f"Initial test water temperature {water_temp_c} C outside [20, 80] C bounds.")
    if not (0.0 <= foam_mm <= 80.0):
        errors.append(f"Foam layer reading {foam_mm} mm outside [0, 80] mm bounds.")
    if not (-1.0 <= net_sieve_wet_g <= powder_g * 3.0):
        errors.append(f"Blank-subtracted wet sieve mass {net_sieve_wet_g} g outside plausible bounds.")
    if not (20.0 <= core_temp_c <= 80.0):
        errors.append(f"Probe core liquid temperature {core_temp_c} C outside [20, 80] C bounds.")

    print("=== OpenMilkMix-Bench Benchtop Record Sanity Check (Unvalidated Protocol) ===")
    print("  [SAFETY REMINDER] Benchtop samples are non-edible and must be discarded (never fed to infants).")
    print(f"  Test Volume / Powder        : {volume_ml:.0f} mL / {powder_g:.2f} g (Benchtop T0 = {water_temp_c:.1f} C)")
    print(f"  1:1 Ruler Foam Reading      : {foam_mm:.2f} mm")
    print(f"  Blank-Subtracted Wet Sieve  : {net_sieve_wet_g:.2f} g (Note: wet mass includes trapped water; use Track A 105 C oven drying for true dry residue)")
    print(f"  Probe Core Liquid Temp      : {core_temp_c:.2f} C (Delta from T0 = {core_temp_c - water_temp_c:+.2f} C)")

    for w in warnings:
        print(f"  [WARN] {w}")
    for e in errors:
        print(f"  [ERROR] {e}")

    if errors:
        print("Result: FAILED range sanity check.")
        return 1
    print("Result: PASSED basic physical range check (requires manual photo & replicate review before entry).")
    return 0


def main() -> None:
    p = argparse.ArgumentParser(description="Range sanity checker for proposed benchtop test records")
    p.add_argument("--volume", type=float, default=240.0)
    p.add_argument("--powder-g", type=float, default=32.4)
    p.add_argument("--water-temp", type=float, default=45.0)
    p.add_argument("--foam-mm", type=float, default=0.70)
    p.add_argument("--net-sieve-wet-g", type=float, default=0.12)
    p.add_argument("--core-temp", type=float, default=43.5)
    args = p.parse_args()
    sys.exit(validate_submission(
        args.volume, args.powder_g, args.water_temp, args.foam_mm, args.net_sieve_wet_g, args.core_temp
    ))


if __name__ == "__main__":
    main()
