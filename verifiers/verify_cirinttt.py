#!/usr/bin/env python3
"""
100-digit decimal verifier for cirinttt (n unit circles in a triangle of area A).
Cross-checks area via half-plane formula H^2/(2*s0*s1*s2) and vertex Shoelace formula.
"""
import json, sys
from decimal import Decimal, getcontext

getcontext().prec = 100

def dec_sin_cos(x: Decimal):
    # Taylor series for angles in [-2, 5]; stops once both terms drop below 1e-95 (at most 54 terms).
    s = Decimal(0)
    c = Decimal(1)
    x2 = x * x
    term_s = x
    term_c = Decimal(1)
    s = term_s
    for k in range(1, 55):
        term_c = -term_c * x2 / Decimal((2 * k - 1) * (2 * k))
        term_s = -term_s * x2 / Decimal((2 * k) * (2 * k + 1))
        c += term_c
        s += term_s
        if abs(term_c) < Decimal("1e-95") and abs(term_s) < Decimal("1e-95"):
            break
    return s, c

def verify_file(json_path: str, A_rec_str: str = None):
    with open(json_path) as f:
        d = json.load(f)
    n = int(d["n"])
    a1 = Decimal(str(d["a1"]))
    a2 = Decimal(str(d["a2"]))
    h0 = Decimal(str(d["h0"]))
    h1 = Decimal(str(d["h1"]))
    h2 = Decimal(str(d["h2"]))
    circles = d["circles"]
    assert len(circles) == n
    pts = [(Decimal(str(p[0])), Decimal(str(p[1]))) for p in circles]

    sn1, c1 = dec_sin_cos(a1)
    sn2, c2 = dec_sin_cos(a2)
    # Normalize normals explicitly to unit length in 100-digit Decimal
    nrm1 = (c1 * c1 + sn1 * sn1).sqrt()
    c1 /= nrm1; sn1 /= nrm1
    nrm2 = (c2 * c2 + sn2 * sn2).sqrt()
    c2 /= nrm2; sn2 /= nrm2

    # 1. Pairwise distances
    pad = Decimal("1e-75")
    min_pair_gap_lower = Decimal("1e99")
    num_non_strict_pairs = 0
    for i in range(n):
        xi, yi = pts[i]
        for j in range(i + 1, n):
            xj, yj = pts[j]
            dist = ((xi - xj) ** 2 + (yi - yj) ** 2).sqrt()
            gap = dist - Decimal(2) - pad
            if gap <= Decimal(0):
                num_non_strict_pairs += 1
            if gap < min_pair_gap_lower:
                min_pair_gap_lower = gap

    # 2. Half-plane wall containment gaps (u_k . p_i <= h_k - 1)
    min_wall_gap_lower = Decimal("1e99")
    num_non_strict_walls = 0
    for xi, yi in pts:
        g0 = h0 - Decimal(1) - (-yi) - pad
        g1 = h1 - Decimal(1) - (c1 * xi + sn1 * yi) - pad
        g2 = h2 - Decimal(1) - (c2 * xi + sn2 * yi) - pad
        for g in (g0, g1, g2):
            if g <= Decimal(0):
                num_non_strict_walls += 1
            if g < min_wall_gap_lower:
                min_wall_gap_lower = g

    # 3. Exact triangle vertices & Shoelace area (independent cross-check!)
    # Line 0: -y = h0 => y = -h0
    # Line 1: c1*x + sn1*y = h1
    # Line 2: c2*x + sn2*y = h2
    s0 = c1 * sn2 - sn1 * c2  # sin(a2 - a1) > 0
    s1 = -c2                  # > 0
    s2 = c1                   # > 0
    assert s0 > Decimal(0) and s1 > Decimal(0) and s2 > Decimal(0), "Invalid triangle normals"

    v2x = (h1 + sn1 * h0) / c1; v2y = -h0
    v1x = (h2 + sn2 * h0) / c2; v1y = -h0
    v0x = (h1 * sn2 - h2 * sn1) / s0
    v0y = (c1 * h2 - c2 * h1) / s0

    area_shoelace = abs((v1x - v0x) * (v2y - v0y) - (v2x - v0x) * (v1y - v0y)) / Decimal(2)
    H = s0 * h0 + s1 * h1 + s2 * h2
    area_formula = (H * H) / (Decimal(2) * s0 * s1 * s2)
    assert abs(area_shoelace - area_formula) < Decimal("1e-70"), f"Area mismatch: {area_shoelace} vs {area_formula}"

    area_cert = area_shoelace + Decimal("1e-60")
    valid = (num_non_strict_pairs == 0 and num_non_strict_walls == 0 and
             min_pair_gap_lower > Decimal(0) and min_wall_gap_lower > Decimal(0))

    res = {
        "n": n, "valid": valid,
        "area_exact": f"{area_shoelace:.25f}",
        "area_cert": f"{area_cert:.25f}",
        "min_pair_gap_lower": f"{min_pair_gap_lower:.4e}",
        "min_wall_gap_lower": f"{min_wall_gap_lower:.4e}",
        "num_non_strict_pairs": num_non_strict_pairs,
        "num_non_strict_walls": num_non_strict_walls,
        "vertices": [[float(v0x), float(v0y)], [float(v1x), float(v1y)], [float(v2x), float(v2y)]],
    }
    if A_rec_str is not None:
        rec_dec = Decimal(A_rec_str)
        dp = len(A_rec_str.split(".")[1]) if "." in A_rec_str else 0
        q = Decimal(10) ** (-dp) if dp > 0 else Decimal(1)
        A_rounded = area_cert.quantize(q)
        res["A_rec_str"] = A_rec_str
        res["delta"] = float(area_cert - rec_dec)
        res["strict_beat"] = bool(valid and area_cert < rec_dec)
        res["beats_rounded"] = bool(valid and A_rounded < rec_dec)
    return res

if __name__ == "__main__":
    out = verify_file(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
    print(json.dumps(out, indent=2))
    sys.exit(0 if out["valid"] else 1)
