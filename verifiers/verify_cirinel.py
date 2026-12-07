#!/usr/bin/env python3
"""
100-digit decimal verifier for cirinel (n unit circles in an ellipse of semi-axes a, b, area pi*a*b).
Checks pairwise separation and ellipse containment using Descartes' rule of signs on the
Weierstrass critical-point quartic P(w) in w = tan(t/2) with conservative error bounds.
"""
import json, sys, math
from decimal import Decimal, getcontext

getcontext().prec = 100

def dec_sqrt(x: Decimal) -> Decimal:
    return x.sqrt()

def exact_ellipse_min_dist_lower(x: Decimal, y: Decimal, a: Decimal, b: Decimal):
    """
    Returns (inside_strict, d_lower, d_upper) where d_lower <= min_{(X/a)^2+(Y/b)^2=1} dist((x,y),(X,Y)) <= d_upper,
    bounded via the Weierstrass critical-point quartic P(w) on w in [0, 1].
    """
    if b > a:
        a, b = b, a
        x, y = y, x
    u = abs(x)
    v = abs(y)
    # Check strict interior of ellipse: (u/a)^2 + (v/b)^2 < 1
    ell_val = (u / a) ** 2 + (v / b) ** 2
    if ell_val >= Decimal(1) - Decimal("1e-70"):
        return False, Decimal("-1"), Decimal("-1")

    a2 = a * a
    b2 = b * b
    c = a2 - b2  # >= 0

    def dist_sq_at_w(w: Decimal) -> Decimal:
        w2 = w * w
        den = Decimal(1) + w2
        ct = (Decimal(1) - w2) / den
        st = (Decimal(2) * w) / den
        dx = a * ct - u
        dy = b * st - v
        return dx * dx + dy * dy

    # Always evaluate endpoints w=0 (a,0) and w=1 (0,b)
    cand_d2 = [dist_sq_at_w(Decimal(0)), dist_sq_at_w(Decimal(1))]
    err_pad = Decimal("1e-75")

    if v == Decimal(0):
        # Exact analytical critical points on [0, 1] when v == 0:
        # P(w) = 2w [ (c + a*u)*w^2 + (a*u - c) ] = 0
        if c > Decimal(0) and a * u < c:
            w2 = (c - a * u) / (c + a * u)
            w_star = dec_sqrt(w2)
            cand_d2.append(dist_sq_at_w(w_star))
        d2_min = min(cand_d2)
        d_val = dec_sqrt(d2_min)
        return True, d_val - err_pad, d_val + err_pad

    # v > 0: P(w) = (b*v)*w^4 + 2*(c + a*u)*w^3 + 2*(a*u - c)*w - b*v
    # By Descartes' rule of signs, P has a unique root w* in (0, 1] (P(0) = -bv < 0, P(1) = 4*a*u >= 0).
    c4 = b * v
    c3 = Decimal(2) * (c + a * u)
    c1 = Decimal(2) * (a * u - c)
    c0 = -b * v

    def P(w: Decimal) -> Decimal:
        return (((c4 * w + c3) * w) * w + c1) * w + c0

    def dP(w: Decimal) -> Decimal:
        return ((Decimal(4) * c4 * w + Decimal(3) * c3) * w) * w + c1

    lo = Decimal(0)
    hi = Decimal(1)
    # P(0) < 0, P(1) = 4*a*u >= 0
    if u == Decimal(0):
        # Unique root is w = 1 (point (0, b))
        w_star = Decimal(1)
        d2_min = min(cand_d2)
        d_val = dec_sqrt(d2_min)
        return True, d_val - err_pad, d_val + err_pad

    # Safeguarded Newton-bisection on [0, 1] until hi - lo < 1e-88
    w = Decimal("0.5")
    for _ in range(350):
        pw = P(w)
        if pw < Decimal(0):
            lo = max(lo, w)
        else:
            hi = min(hi, w)
        if hi - lo < Decimal("1e-88"):
            break
        dpw = dP(w)
        if dpw > Decimal("1e-90"):
            wn = w - pw / dpw
            if lo < wn < hi:
                w = wn
                continue
        w = (lo + hi) * Decimal("0.5")

    assert P(lo) <= Decimal(0) and P(hi) >= Decimal(0), "Root bracket failed!"
    w_mid = (lo + hi) * Decimal("0.5")
    dw = hi - lo  # < 1e-88
    # Conservative Lipschitz bound on |d/dw (dist(w))| <= 2*(a + b) for w in [0, 1]
    lip = Decimal(2) * (a + b)
    d_mid = dec_sqrt(dist_sq_at_w(w_mid))
    # Also check endpoints (already in cand_d2)
    d_end = dec_sqrt(min(cand_d2))
    d_est = min(d_mid, d_end)
    d_lower = d_est - lip * dw - err_pad
    d_upper = d_est + lip * dw + err_pad
    return True, d_lower, d_upper

def verify_file(json_path: str, ab_rec_str: str = None):
    with open(json_path) as f:
        d = json.load(f)
    n = int(d["n"])
    a = Decimal(str(d["a"]))
    b = Decimal(str(d["b"]))
    circles = d["circles"]
    assert len(circles) == n, f"Expected {n} circles, got {len(circles)}"
    pts = [(Decimal(str(p[0])), Decimal(str(p[1]))) for p in circles]

    # 1. Exact pair gaps
    min_pair_gap_lower = Decimal("1e99")
    num_non_strict_pairs = 0
    pair_pad = Decimal("1e-75")
    for i in range(n):
        xi, yi = pts[i]
        for j in range(i + 1, n):
            xj, yj = pts[j]
            dx = xi - xj
            dy = yi - yj
            dist = dec_sqrt(dx * dx + dy * dy)
            gap_lo = dist - Decimal(2) - pair_pad
            if gap_lo <= Decimal(0):
                num_non_strict_pairs += 1
            if gap_lo < min_pair_gap_lower:
                min_pair_gap_lower = gap_lo

    # 2. Exact ellipse containment gaps
    min_wall_gap_lower = Decimal("1e99")
    num_non_strict_walls = 0
    for i in range(n):
        xi, yi = pts[i]
        ok_in, d_lo, d_hi = exact_ellipse_min_dist_lower(xi, yi, a, b)
        gap_lo = d_lo - Decimal(1) if ok_in else Decimal("-1")
        if (not ok_in) or gap_lo <= Decimal(0):
            num_non_strict_walls += 1
        if gap_lo < min_wall_gap_lower:
            min_wall_gap_lower = gap_lo

    # Certify ab with +1e-60 margin
    ab_exact = a * b
    ab_cert = ab_exact + Decimal("1e-60")

    valid = (num_non_strict_pairs == 0 and num_non_strict_walls == 0 and
             min_pair_gap_lower > Decimal(0) and min_wall_gap_lower > Decimal(0))

    res = {
        "n": n,
        "valid": valid,
        "a": str(a),
        "b": str(b),
        "ab_exact": f"{ab_exact:.25f}",
        "ab_cert": f"{ab_cert:.25f}",
        "min_pair_gap_lower": f"{min_pair_gap_lower:.4e}",
        "min_wall_gap_lower": f"{min_wall_gap_lower:.4e}",
        "num_non_strict_pairs": num_non_strict_pairs,
        "num_non_strict_walls": num_non_strict_walls,
    }
    if ab_rec_str is not None:
        rec_dec = Decimal(ab_rec_str)
        dp = len(ab_rec_str.split(".")[1]) if "." in ab_rec_str else 0
        q = Decimal(10) ** (-dp) if dp > 0 else Decimal(1)
        ab_rounded = ab_cert.quantize(q)
        res["ab_rec_str"] = ab_rec_str
        res["delta"] = float(ab_cert - rec_dec)
        res["strict_beat"] = bool(valid and ab_cert < rec_dec)
        res["beats_rounded"] = bool(valid and ab_rounded < rec_dec)
    return res

if __name__ == "__main__":
    p = sys.argv[1]
    r = sys.argv[2] if len(sys.argv) > 2 else None
    out = verify_file(p, r)
    print(json.dumps(out, indent=2))
    sys.exit(0 if out["valid"] else 1)
