#!/usr/bin/env python3
"""Verify all 12 packing records in data/ using 85-100 digit decimal arithmetic."""
import json
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent
DATA = ROOT / "data"
VER = ROOT / "verifiers"

CHECKS = [
    ("cirinttt_n41.json", "verify_cirinttt.py", "area_cert", 160.08329),
    ("cirinel_n26.json",  "verify_cirinel.py",  "ab_cert",   33.281),
    ("cirinel_n33.json",  "verify_cirinel.py",  "ab_cert",   41.987),
    ("cirinel_n34.json",  "verify_cirinel.py",  "ab_cert",   43.151),
    ("cirinel_n39.json",  "verify_cirinel.py",  "ab_cert",   49.298),
    ("cirinel_n40.json",  "verify_cirinel.py",  "ab_cert",   50.346),
    ("cirinel_n45.json",  "verify_cirinel.py",  "ab_cert",   56.451),
    ("cirinel_n47.json",  "verify_cirinel.py",  "ab_cert",   58.966),
    ("cirinel_n49.json",  "verify_cirinel.py",  "ab_cert",   61.459),
    ("hexintan_n40.json", "verify_hexintan.py", "S_cert",    16.15503),
    ("hexintan_n46.json", "verify_hexintan.py", "S_cert",    17.21966),
    ("hexintan_n50.json", "verify_hexintan.py", "S_cert",    17.88827),
]

ok = 0
for fname, vscript, key, prev in CHECKS:
    out = subprocess.check_output([sys.executable, str(VER / vscript), str(DATA / fname)], text=True)
    res = json.loads(out)
    val = float(res[key])
    assert res.get("valid") is True, f"{fname}: invalid"
    assert res.get("num_non_strict_pairs", 0) == 0, f"{fname}: non-strict pair"
    assert res.get("num_non_strict_walls", 0) == 0, f"{fname}: non-strict wall"
    assert val < prev, f"{fname}: {val} >= {prev}"
    print(f"PASS  {fname:18s}  cert={val:.8f}  prev={prev}  delta={val - prev:+.8f}")
    ok += 1

print(f"\nVerified {ok}/{len(CHECKS)} records.")
