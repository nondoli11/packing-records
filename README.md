# packing-records

12 improved packings for Erich Friedman's tables (https://erich-friedman.github.io/packing/), checked against erich-friedman/erich-friedman.github.io@909eb9e on 2026-12-07.

## Summary

Values in the "Trunc" column follow the table's truncate-plus-"+" convention; "Certified" gives the upper bound verified by the scripts in `verifiers/`.

| Problem | Metric | n | Trunc | Certified | Previous | Delta |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `cirinttt` (unit circles in a triangle) | min area `A` | 41 | 159.44074+ | 159.44074862 | 160.08329+ | -0.64254 |
| `cirinel` (unit circles in an ellipse) | min `A/pi = a*b` | 26 | 33.155+ | 33.15562142 | 33.281+ | -0.12538 |
| `cirinel` | min `A/pi = a*b` | 33 | 41.975+ | 41.97526122 | 41.987+ | -0.01174 |
| `cirinel` | min `A/pi = a*b` | 34 | 43.125+ | 43.12523761 | 43.151+ | -0.02576 |
| `cirinel` | min `A/pi = a*b` | 39 | 49.271+ | 49.27172185 | 49.298+ | -0.02628 |
| `cirinel` | min `A/pi = a*b` | 40 | 50.345+ | 50.34519168 | 50.346+ | -0.00081 |
| `cirinel` | min `A/pi = a*b` | 45 | 56.448+ | 56.44892898 | 56.451+ | -0.00207 |
| `cirinel` | min `A/pi = a*b` | 47 | 58.886+ | 58.88637004 | 58.966+ | -0.07963 |
| `cirinel` | min `A/pi = a*b` | 49 | 61.450+ | 61.45076712 | 61.459+ | -0.00823 |
| `hexintan` (unit regular hexagons in a right isosceles triangle) | min leg `s` | 40 | 16.15502+ | 16.15502076 | 16.15503+ | -0.0000092 |
| `hexintan` | min leg `s` | 46 | 17.21965+ | 17.21965463 | 17.21966+ | -0.0000054 |
| `hexintan` | min leg `s` | 50 | 17.88806+ | 17.88806755 | 17.88827+ | -0.0002024 |

## Files

- `data/`: packing coordinates (JSON)
- `svg/`: SVG drawings
- `verify_all.py` and `verifiers/`: pure Python stdlib verifiers

## Verification

```sh
python3 verify_all.py
```

The verifiers use Python's `decimal` module at 85-100 digits of precision with conservative error bounds:

- `cirinttt`: 100-digit pairwise distance check, half-plane containment, and triangle area cross-checked by half-plane formula and vertex Shoelace formula (pair and wall clearance `>= 1.9e-14`).
- `cirinel`: 100-digit pairwise distance check and ellipse containment via Descartes' rule of signs on the Weierstrass critical-point quartic (pair and wall clearance `>= 1.9e-14`).
- `hexintan`: 85-digit separating-axis disjointness check (pair clearance `>= 8.6e-14`); outer leg `s` is certified by adding a `1e-60` margin above the tightest boundary contact (`min_wall_gap_lower >= 2.9e-61`).
