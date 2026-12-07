#!/usr/bin/env python3
"""85-digit decimal separating-axis verifier for hexintan (unit regular hexagons in a right isosceles triangle)."""

from __future__ import annotations

import decimal
from decimal import Decimal, getcontext
import json
import math
import sys
from typing import List, Sequence, Tuple

WORK_PREC = 85
getcontext().prec = WORK_PREC

SAFETY_S = Decimal("1e-60")


def compute_pi() -> Decimal:
    getcontext().prec = WORK_PREC + 15
    C = 426880 * Decimal(10005).sqrt()
    M = Decimal(1)
    L = Decimal(13591409)
    X = Decimal(1)
    K = Decimal(6)
    S = L
    for i in range(1, 10):
        M = (M * (K ** 3 - 16 * K)) / Decimal(i ** 3)
        L += 545140134
        X *= -262537412640768000
        S += (M * L) / X
        K += 12
    val = C / S
    getcontext().prec = WORK_PREC
    return +val


PI = compute_pi()
TWO_PI = PI * 2
HALF_PI = PI / 2
PI_OVER_3 = PI / 3
PI_OVER_4 = PI / 4
PI_OVER_5 = PI / 5
PI_OVER_6 = PI / 6
SQRT2 = Decimal(2).sqrt()
SQRT3 = Decimal(3).sqrt()
SQRT5 = Decimal(5).sqrt()
HALF_SQRT3 = SQRT3 / 2
INV_SQRT2 = Decimal(1) / SQRT2


def dec_sin_cos(x: Decimal) -> Tuple[Decimal, Decimal]:
    q_float = int((x / HALF_PI).to_integral_value(rounding=decimal.ROUND_HALF_EVEN))
    r = x - Decimal(q_float) * HALF_PI
    while r > HALF_PI / 2:
        r -= HALF_PI
        q_float += 1
    while r < -HALF_PI / 2:
        r += HALF_PI
        q_float -= 1

    r2 = r * r
    s_term = r
    s_sum = r
    c_term = Decimal(1)
    c_sum = Decimal(1)
    cutoff = Decimal("1e-82")
    for k in range(1, 65):
        c_term = -c_term * r2 / Decimal((2 * k - 1) * (2 * k))
        s_term = -s_term * r2 / Decimal((2 * k) * (2 * k + 1))
        c_sum += c_term
        s_sum += s_term
        if abs(c_term) < cutoff and abs(s_term) < cutoff:
            break

    quad = q_float % 4
    if quad == 0:
        return s_sum, c_sum
    elif quad == 1:
        return c_sum, -s_sum
    elif quad == 2:
        return -s_sum, -c_sum
    else:
        return -c_sum, s_sum


def to_dec(v) -> Decimal:
    if isinstance(v, Decimal):
        return v
    if isinstance(v, int):
        return Decimal(v)
    if isinstance(v, str):
        return Decimal(v)
    if isinstance(v, float):
        return Decimal(repr(v))
    raise TypeError(f"Unsupported type: {type(v)}")


def shape_halfplanes(shape: str) -> List[Tuple[Decimal, Decimal, Decimal]]:
    """
    Returns list of (ux, uy, b) defining outer polygon P(S) = {p : p.u_m <= b_m * S}.
    """
    s = shape.lower()
    if s in ("squ", "hexinsqu"):
        half = Decimal("0.5")
        return [
            (Decimal(1), Decimal(0), half),
            (Decimal(-1), Decimal(0), half),
            (Decimal(0), Decimal(1), half),
            (Decimal(0), Decimal(-1), half),
        ]
    elif s in ("dom", "hexindom"):
        return [
            (Decimal(1), Decimal(0), Decimal(1)),
            (Decimal(-1), Decimal(0), Decimal(1)),
            (Decimal(0), Decimal(1), Decimal("0.5")),
            (Decimal(0), Decimal(-1), Decimal("0.5")),
        ]
    elif s in ("tri", "hexintri"):
        b = Decimal(1) / (Decimal(2) * SQRT3)
        return [
            (Decimal(0), Decimal(-1), b),
            (HALF_SQRT3, Decimal("0.5"), b),
            (-HALF_SQRT3, Decimal("0.5"), b),
        ]
    elif s in ("tan", "hexintan"):
        b = Decimal(1) / (Decimal(2) + SQRT2)
        return [
            (Decimal(-1), Decimal(0), b),
            (Decimal(0), Decimal(-1), b),
            (INV_SQRT2, INV_SQRT2, b),
        ]
    elif s in ("pen", "hexinpen"):
        # Regular pentagon of side S: inradius = S / (2 * tan(pi/5))
        # Exact identity: cot(pi/5) = sqrt(1 + 2/sqrt(5)) = sqrt((5 + 2*sqrt(5))/5)
        cot_pi5 = ((Decimal(5) + Decimal(2) * SQRT5) / Decimal(5)).sqrt()
        b = cot_pi5 / Decimal(2)
        res = []
        for m in range(5):
            ang = HALF_PI + Decimal(2 * m) * PI_OVER_5
            sn, cs = dec_sin_cos(ang)
            res.append((cs, sn, b))
        return res
    elif s in ("oct", "hexinoct"):
        # Regular octagon of side S: inradius = S * (1 + sqrt(2)) / 2
        b = (Decimal(1) + SQRT2) / Decimal(2)
        res = []
        for m in range(8):
            ang = Decimal(m) * PI_OVER_4
            sn, cs = dec_sin_cos(ang)
            res.append((cs, sn, b))
        return res
    else:
        raise ValueError(f"Unknown shape: {shape}")


def shape_vertices(shape: str, S: Decimal) -> List[Tuple[Decimal, Decimal]]:
    """Outer polygon vertices in CCW order, verified against halfplanes."""
    hps = shape_halfplanes(shape)
    M = len(hps)
    # Sort halfplanes by normal angle CCW
    indexed = sorted(hps, key=lambda h: math.atan2(float(h[1]), float(h[0])))
    verts = []
    for i in range(M):
        u1x, u1y, b1 = indexed[i]
        u2x, u2y, b2 = indexed[(i + 1) % M]
        det = u1x * u2y - u1y * u2x
        r1, r2 = b1 * S, b2 * S
        vx = (r1 * u2y - u1y * r2) / det
        vy = (u1x * r2 - r1 * u2x) / det
        verts.append((vx, vy))
    return verts


def hex_vertices_and_normals(
    x: Decimal, y: Decimal, th: Decimal
) -> Tuple[List[Tuple[Decimal, Decimal]], List[Tuple[Decimal, Decimal]]]:
    verts = []
    for k in range(6):
        s, c = dec_sin_cos(th + Decimal(k) * PI_OVER_3)
        verts.append((x + c, y + s))
    normals = []
    for m in range(3):
        s, c = dec_sin_cos(th + PI_OVER_6 + Decimal(m) * PI_OVER_3)
        normals.append((c, s))
    return verts, normals


def verify_edge_lengths(verts: List[Tuple[Decimal, Decimal]]) -> Decimal:
    max_err = Decimal(0)
    for k in range(6):
        x0, y0 = verts[k]
        x1, y1 = verts[(k + 1) % 6]
        d = ((x1 - x0) ** 2 + (y1 - y0) ** 2).sqrt()
        err = abs(d - Decimal(1))
        if err > max_err:
            max_err = err
    return max_err


def verify_packing(
    shape: str,
    hexes: Sequence[Tuple[object, object, object]],
    outer_center: Tuple[object, object] = (0, 0),
    claimed_S: object | None = None,
    allow_touching: bool = False,
) -> dict:
    getcontext().prec = WORK_PREC
    n = len(hexes)
    if n == 0:
        raise ValueError("Empty packing")

    cx = to_dec(outer_center[0])
    cy = to_dec(outer_center[1])
    parsed = [(to_dec(x), to_dec(y), to_dec(th)) for (x, y, th) in hexes]

    all_verts = []
    all_norms = []
    max_edge_err = Decimal(0)
    max_coord = Decimal(1)

    for (x, y, th) in parsed:
        if not (x.is_finite() and y.is_finite() and th.is_finite()):
            return {"valid": False, "reason": "non-finite coordinate"}
        v, nm = hex_vertices_and_normals(x, y, th)
        err = verify_edge_lengths(v)
        if err > max_edge_err:
            max_edge_err = err
        for vx, vy in v:
            max_coord = max(max_coord, abs(vx - cx), abs(vy - cy))
        all_verts.append(v)
        all_norms.append(nm)

    eps_v = Decimal("1e-70")
    eps_u = Decimal("1e-70")
    proj_err = Decimal(4) * ((Decimal(2) * max_coord + Decimal(4)) * eps_u + eps_v)
    gap_err = Decimal(4) * proj_err

    # 1. Pairwise SAT over ALL n*(n-1)/2 pairs
    min_pair_gap_raw = Decimal("1e99")
    min_pair_gap_lower = Decimal("1e99")
    worst_pair = (-1, -1)
    num_non_strict_pairs = 0

    for i in range(n):
        xi, yi, _ = parsed[i]
        vi_rel = [(vx - xi, vy - yi) for (vx, vy) in all_verts[i]]
        for j in range(i + 1, n):
            # Conservative quick bounding circle check: circumradius = 1, so if ||p_j-p_i|| > 2.1, gap > 0.09
            xj, yj, _ = parsed[j]
            dx_c = xj - xi
            dy_c = yj - yi
            d2_c = dx_c * dx_c + dy_c * dy_c
            if d2_c > Decimal("4.5"):
                d_lo = d2_c.sqrt() - Decimal("1e-65") - Decimal(2)
                if d_lo < min_pair_gap_raw:
                    min_pair_gap_raw = d_lo
                    worst_pair = (i, j)
                if d_lo < min_pair_gap_lower:
                    min_pair_gap_lower = d_lo
                continue

            vj_rel = [(vx - xi, vy - yi) for (vx, vy) in all_verts[j]]
            best_gap_raw = Decimal("-1e99")
            best_gap_lower = Decimal("-1e99")
            for ux, uy in all_norms[i] + all_norms[j]:
                u_norm = (ux * ux + uy * uy).sqrt()
                u_norm_hi = u_norm + Decimal("1e-70")
                pi_vals = [rx * ux + ry * uy for (rx, ry) in vi_rel]
                pj_vals = [rx * ux + ry * uy for (rx, ry) in vj_rel]
                g1 = min(pj_vals) - max(pi_vals)
                g2 = min(pi_vals) - max(pj_vals)
                raw = g1 if g1 >= g2 else g2
                raw_euclid = raw / u_norm
                if raw_euclid > best_gap_raw:
                    best_gap_raw = raw_euclid
                g_lo = (raw - gap_err) / u_norm_hi if raw > gap_err else (raw - gap_err)
                if g_lo > best_gap_lower:
                    best_gap_lower = g_lo

            if best_gap_raw < min_pair_gap_raw:
                min_pair_gap_raw = best_gap_raw
                worst_pair = (i, j)
            if best_gap_lower < min_pair_gap_lower:
                min_pair_gap_lower = best_gap_lower
            if best_gap_lower <= 0:
                num_non_strict_pairs += 1

    # 2. Outer polygon containment over ALL 6*n vertices and ALL M halfplanes
    hps = shape_halfplanes(shape)
    S_raw = Decimal(0)
    S_upper = Decimal(0)
    worst_vertex = (-1, -1, -1)
    b_err = Decimal("1e-75")

    for m, (ux, uy, b) in enumerate(hps):
        u_norm = (ux * ux + uy * uy).sqrt()
        u_norm_lo = u_norm - Decimal("1e-70")
        b_lo = b - b_err
        for i in range(n):
            for k, (vx, vy) in enumerate(all_verts[i]):
                dx = vx - cx
                dy = vy - cy
                proj = dx * ux + dy * uy
                s_r = (proj / u_norm) / b
                s_hi = ((proj + proj_err) / u_norm_lo) / b_lo
                if s_r > S_raw:
                    S_raw = s_r
                    worst_vertex = (i, k, m)
                if s_hi > S_upper:
                    S_upper = s_hi

    S_cert = S_upper + SAFETY_S

    # Also compute exact Euclidean minimum wall gap lower bound at S_cert (and claimed_S if given)
    def min_wall_gap_at(S_val: Decimal) -> Decimal:
        mg = Decimal("1e99")
        for ux, uy, b in hps:
            u_norm = (ux * ux + uy * uy).sqrt()
            u_norm_lo = u_norm - Decimal("1e-70")
            b_lo = b - b_err
            rhs_lo = S_val * b_lo
            for i in range(n):
                for vx, vy in all_verts[i]:
                    proj = (vx - cx) * ux + (vy - cy) * uy
                    d_hi = (proj + proj_err) / u_norm_lo
                    g = rhs_lo - d_hi
                    if g < mg:
                        mg = g
        return mg

    min_wall_gap_lower = min_wall_gap_at(S_cert)
    min_wall_gap_claimed = min_wall_gap_at(to_dec(claimed_S)) if claimed_S is not None else min_wall_gap_lower

    if n == 1:
        min_pair_gap_raw = Decimal("Infinity")
        min_pair_gap_lower = Decimal("Infinity")

    disjoint_ok = (min_pair_gap_lower > 0) if not allow_touching else (min_pair_gap_raw >= Decimal("-1e-65"))
    wall_ok = (min_wall_gap_claimed >= 0) if not allow_touching else (min_wall_gap_claimed >= Decimal("-1e-65"))
    if max_edge_err > Decimal("1e-68"):
        disjoint_ok = False

    return {
        "valid": bool(disjoint_ok and wall_ok),
        "strict_disjoint": bool(min_pair_gap_lower > 0),
        "shape": shape,
        "n": n,
        "S_raw": f"{S_raw:.72f}",
        "S_cert": f"{S_cert:.72f}",
        "S_cert_float": float(S_cert),
        "min_pair_gap_raw": f"{min_pair_gap_raw:.15e}" if min_pair_gap_raw.is_finite() else "inf",
        "min_pair_gap_lower": f"{min_pair_gap_lower:.15e}" if min_pair_gap_lower.is_finite() else "inf",
        "min_wall_gap_lower": f"{min_wall_gap_lower:.15e}",
        "min_wall_gap_claimed": f"{min_wall_gap_claimed:.15e}",
        "worst_pair": list(worst_pair),
        "worst_vertex": list(worst_vertex),
        "num_non_strict_pairs": num_non_strict_pairs,
        "max_edge_err": f"{max_edge_err:.3e}",
    }


def self_test() -> None:
    vs = shape_vertices("hexintan", Decimal(1))
    lens = sorted(((vs[(i + 1) % 3][0] - vs[i][0]) ** 2 + (vs[(i + 1) % 3][1] - vs[i][1]) ** 2).sqrt() for i in range(3))
    exp_s = sorted([Decimal(1), Decimal(1), SQRT2])
    assert max(abs(a - b) for a, b in zip(lens, exp_s)) < Decimal("1e-70")

    # hexintan n=1: (1 + 2*sqrt(3)) / sqrt(2) = 3.1565965239...
    s_t1 = (Decimal(1) + Decimal(2) * SQRT3) / SQRT2
    b_t = Decimal(1) / (Decimal(2) + SQRT2)
    h15 = (Decimal(1) + SQRT3) / (Decimal(2) * SQRT2)
    xy = h15 - b_t * s_t1
    r = verify_packing("hexintan", [(xy, xy, PI / Decimal(12))], allow_touching=True)
    assert abs(Decimal(r["S_raw"]) - s_t1) < Decimal("1e-70"), r

    # 1e-40 overlap rejection vs separation acceptance
    rb = verify_packing("hexintan", [(0, -HALF_SQRT3 + Decimal("1e-40"), 0), (0, HALF_SQRT3, 0)])
    assert not rb["valid"] and rb["num_non_strict_pairs"] == 1
    ro = verify_packing("hexintan", [(0, -HALF_SQRT3 - Decimal("1e-40"), 0), (0, HALF_SQRT3, 0)])
    assert ro["valid"] and ro["num_non_strict_pairs"] == 0

    # Cross-check algebraic wall formula vs explicit 6-vertex formula
    import random
    rng = random.Random(123)
    s32f = math.sqrt(3.0) * 0.5
    hps = [(float(u), float(v), float(b)) for u, v, b in shape_halfplanes("hexintan")]
    max_diff = 0.0
    for _ in range(50):
        x, y, th = rng.uniform(-3, 3), rng.uniform(-3, 3), rng.uniform(0, 2 * math.pi)
        c, s = math.cos(th), math.sin(th)
        s_alg = 0.0
        for ux, uy, b in hps:
            cd = c * uy - s * ux
            sd = c * ux + s * uy
            hm = max(abs(sd), s32f * abs(cd) + 0.5 * abs(sd))
            s_alg = max(s_alg, (x * ux + y * uy + hm) / b)
        rr = verify_packing("hexintan", [(x, y, th)], allow_touching=True)
        max_diff = max(max_diff, abs(s_alg - float(Decimal(rr["S_raw"]))))
    assert max_diff < 1e-13, f"Wall formula mismatch: {max_diff}"
    print(f"hexintan self-test passed (n=1 S={r['S_raw'][:14]}, wall max_diff={max_diff:.2e})")


def main() -> None:
    if len(sys.argv) == 2 and sys.argv[1] == "--self-test":
        self_test()
        return
    if len(sys.argv) < 2:
        print("Usage: verify_hexintan.py --self-test | <packing.json> [--claimed-S <val>]")
        sys.exit(2)
    path = sys.argv[1]
    claimed_S = None
    if "--claimed-S" in sys.argv:
        claimed_S = sys.argv[sys.argv.index("--claimed-S") + 1]
    with open(path, "r") as f:
        data = json.load(f)
    hexes = [(h[0], h[1], h[2]) for h in data["hexes"]]
    oc = tuple(data.get("outer_center", (0, 0)))
    res = verify_packing("hexintan", hexes, outer_center=oc, claimed_S=claimed_S)
    print(json.dumps(res, indent=2))
    sys.exit(0 if res["valid"] else 1)


if __name__ == "__main__":
    main()
