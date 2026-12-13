#!/usr/bin/env python3
"""
Independent exact-rational (pure Python stdlib) and optional 80-digit mpmath.iv
Kesten irreducible-bridge renewal verifier for C_38a (square-lattice SAW
connective constant lower bound).

Verifies:
  1. Span-1 closed form B_1(x) = x*(1+x)/(1-x) lies strictly inside [B_1_lo, B_1_hi]
  2. Exact Kesten recurrence I_s(x) = B_s(x) - sum_{j=1}^{s-1} I_j(x) * B_{s-j}(x) > 0
     and sum_{s=1}^{S_max} I_s(x) > 1 in BOTH:
       - exact Python stdlib fractions.Fraction arithmetic (zero external deps),
       - exact outward-rounded scale-2^52 integer recurrence (matching C11 code),
       - optional 80-digit mpmath.iv interval arithmetic (when mpmath is installed)
  3. Drop-top-span negative check (sum_{s=1}^{S_max-1} I_s_lo < 1)
  4. Optional cross-checking of RTL/LTR CPU transfer-matrix logs against cert JSON.
"""
import argparse
import json
import os
import re
import sys
from fractions import Fraction

try:
    import mpmath as mp
    from mpmath import iv
    HAS_MPMATH = True
except ImportError:
    HAS_MPMATH = False

SCALE = 1 << 52


def require(cond: bool, msg: str) -> None:
    """Runtime-enforced check that cannot be bypassed by python -O."""
    if not cond:
        raise ValueError(msg)


def parse_int_log(
    path: str,
    expected_dir: str,
    expected_P: int,
    expected_Q: int,
) -> dict[int, tuple[int, int]]:
    out: dict[int, tuple[int, int]] = {}
    dir_pat = re.compile(
        r"===\s*C11 CPU Zero-Float __int128 Transfer Matrix for C_38a \((RTL|LTR)\)\s*==="
    )
    param_pat = re.compile(
        r"x\s*=\s*(\d+)\s*/\s*(\d+)\s*\|\s*SCALE\s*=\s*2\^52\s*=\s*(\d+)"
    )
    row_pat = re.compile(r"^\s*s=\s*(\d+):\s*B_int=\[(\d+),\s*(\d+)\]")

    found_dir = None
    found_params = None
    with open(path, "r", encoding="utf-8") as f:
        for lineno, line in enumerate(f, start=1):
            if "DRY-STEP" in line or "(dry-step mode)" in line:
                raise ValueError(f"{path}:{lineno}: dry-step log is not a full span enclosure")
            md = dir_pat.search(line)
            if md:
                require(found_dir is None, f"{path}:{lineno}: duplicate header direction line")
                found_dir = md.group(1)
                continue
            mp_hdr = param_pat.search(line)
            if mp_hdr:
                require(found_params is None, f"{path}:{lineno}: duplicate header parameter line")
                found_params = (int(mp_hdr.group(1)), int(mp_hdr.group(2)), int(mp_hdr.group(3)))
                continue
            mr = row_pat.match(line)
            if mr:
                s = int(mr.group(1))
                lo = int(mr.group(2))
                hi = int(mr.group(3))
                require(s >= 1, f"{path}:{lineno}: invalid span s={s}")
                require(s not in out, f"{path}:{lineno}: duplicate span s={s}")
                require(0 < lo <= hi, f"{path}:{lineno}: invalid B_int=[{lo}, {hi}] at s={s}")
                out[s] = (lo, hi)

    require(
        found_dir == expected_dir,
        f"{path}: expected direction ({expected_dir}), found {found_dir!r}",
    )
    require(
        found_params == (expected_P, expected_Q, SCALE),
        f"{path}: header parameters {found_params!r} != expected ({expected_P}, {expected_Q}, {SCALE})",
    )
    require(bool(out), f"{path}: no B_int span lines found")
    min_s, max_s = min(out), max(out)
    expected_spans = list(range(min_s, max_s + 1))
    require(
        sorted(out.keys()) == expected_spans,
        f"{path}: non-contiguous span coverage {sorted(out.keys())} (expected {min_s}..{max_s})",
    )
    return out


def kesten_exact_fraction(b_int_map: dict[int, tuple[int, int]], s_max: int):
    B = {s: (Fraction(lo, SCALE), Fraction(hi, SCALE)) for s, (lo, hi) in b_int_map.items()}
    I = {}
    sum_lo = Fraction(0)
    sum_hi = Fraction(0)
    for s in range(1, s_max + 1):
        require(s in B, f"Missing span s={s} in certificate")
        require(0 < B[s][0] <= B[s][1], f"Invalid interval at s={s}: {B[s]}")
        sub_lo = Fraction(0)
        sub_hi = Fraction(0)
        for j in range(1, s):
            sub_lo += I[j][0] * B[s - j][0]
            sub_hi += I[j][1] * B[s - j][1]
        i_lo = B[s][0] - sub_hi
        i_hi = B[s][1] - sub_lo
        require(i_lo > 0, f"Non-positive I_{s}_lo = {float(i_lo)}")
        I[s] = (i_lo, i_hi)
        sum_lo += i_lo
        sum_hi += i_hi
    return B, I, sum_lo, sum_hi


def kesten_exact_int_scale(b_int_map: dict[int, tuple[int, int]], s_max: int):
    """Exact outward-rounded scale-2^52 integer recurrence matching c38a_transfer_cpu.c."""
    I_lo = {}
    I_hi = {}
    sum_lo = 0
    sum_hi = 0
    for s in range(1, s_max + 1):
        require(s in b_int_map, f"Missing span s={s} in certificate")
        blo, bhi = b_int_map[s]
        require(0 < blo <= bhi, f"Invalid or inverted interval at s={s}: [{blo}, {bhi}]")
        sub_hi = 0
        sub_lo = 0
        for r in range(1, s):
            sub_hi += (I_hi[r] * b_int_map[s - r][1] + (SCALE - 1)) // SCALE
            sub_lo += (I_lo[r] * b_int_map[s - r][0]) // SCALE
        require(blo > sub_hi, f"Non-positive integer I_lo at s={s}: blo={blo} <= sub_hi={sub_hi}")
        I_lo[s] = blo - sub_hi
        I_hi[s] = bhi - sub_lo
        sum_lo += I_lo[s]
        sum_hi += I_hi[s]
    return I_lo, I_hi, sum_lo, sum_hi


def kesten_mpmath_iv_from_int(b_int_map: dict[int, tuple[int, int]], s_max: int):
    mp.mp.dps = 80
    iv.dps = 80
    scale_iv = iv.mpf(SCALE)
    B_iv = {
        s: iv.mpf([iv.mpf(b_int_map[s][0]) / scale_iv, iv.mpf(b_int_map[s][1]) / scale_iv])
        for s in range(1, s_max + 1)
    }
    I_iv = {}
    sum_iv = iv.mpf(0)
    for s in range(1, s_max + 1):
        sub = iv.mpf(0)
        for j in range(1, s):
            sub += I_iv[j] * B_iv[s - j]
        I_iv[s] = B_iv[s] - sub
        require(I_iv[s].a > 0, f"Non-positive mpmath.iv I_{s}.a = {I_iv[s].a}")
        sum_iv += I_iv[s]
    return sum_iv


def load_cert_map(cert_path: str):
    with open(cert_path, "r", encoding="utf-8") as f:
        cert = json.load(f)
    P = int(cert["exact_parameters"]["P"])
    Q = int(cert["exact_parameters"]["Q"])
    s_max = int(cert["span_max"])
    raw = cert.get("B_s_exact_int_scale_2p52") or cert.get("B_s_exact_int_engineB_scale_2p52")
    require(isinstance(raw, dict) and bool(raw), "Missing B_s_exact_int_scale_2p52 table in certificate")
    b_map = {int(k): (int(v[0]), int(v[1])) for k, v in raw.items()}
    return cert, P, Q, s_max, b_map


def format_frac_outward(lo: Fraction, hi: Fraction, digits: int = 15) -> tuple[str, str]:
    """Format [lo, hi] to decimal with strictly downward rounding on lo and upward rounding on hi."""
    scale = 10 ** digits
    lo_scaled = (lo.numerator * scale) // lo.denominator
    hi_scaled = -((-hi.numerator * scale) // hi.denominator)

    def fmt(val: int) -> str:
        neg = val < 0
        aval = -val if neg else val
        ip, fp = divmod(aval, scale)
        return f"{'-' if neg else ''}{ip}.{fp:0{digits}d}"

    return fmt(lo_scaled), fmt(hi_scaled)


def _mpf_tuple_to_fraction(t) -> Fraction:
    """Convert an mpmath internal (sign, man, exp, bc) tuple exactly to a Python Fraction."""
    sign, man, exp, _ = t
    if man == 0:
        return Fraction(0, 1)
    val = Fraction(man << exp, 1) if exp >= 0 else Fraction(man, 1 << (-exp))
    return -val if sign else val


def iv_endpoints_to_fractions(iv_val) -> tuple[Fraction, Fraction]:
    """Extract exact rational (lo, hi) endpoints from an mpmath.iv interval without float rounding."""
    lo_t, hi_t = iv_val._mpi_
    return _mpf_tuple_to_fraction(lo_t), _mpf_tuple_to_fraction(hi_t)


def run_verification(args) -> None:
    cert, P, Q, s_max, b_map = load_cert_map(args.cert)
    require(0 < P < Q, f"Expected 0 < P < Q, got P={P}, Q={Q}")
    require(s_max >= 20, f"Expected span_max >= 20, got {s_max}")
    require(
        all(s in b_map for s in range(1, s_max + 1)),
        f"Certificate missing one or more spans in 1..{s_max}",
    )

    # Analytic span-1 bridge check: B_1(x) = x*(1+x)/(1-x) under strict-min / weak-max Kesten convention
    x_frac = Fraction(P, Q)
    b1_exact = x_frac * (1 + x_frac) / (1 - x_frac)
    b1_lo, b1_hi = Fraction(b_map[1][0], SCALE), Fraction(b_map[1][1], SCALE)
    require(
        b1_lo <= b1_exact <= b1_hi,
        f"Span-1 analytic B_1(x)={float(b1_exact):.15f} outside enclosure [{float(b1_lo):.15f}, {float(b1_hi):.15f}]",
    )

    _, _, sum_f_lo, sum_f_hi = kesten_exact_fraction(b_map, s_max)
    require(sum_f_lo > Fraction(1), f"Fraction sumI_lo <= 1: {float(sum_f_lo):.15f}")

    _, _, int_sum_lo, int_sum_hi = kesten_exact_int_scale(b_map, s_max)
    require(int_sum_lo > SCALE, f"Integer scale-2^52 sumI_lo <= SCALE: {int_sum_lo} <= {SCALE}")
    expected_int_lo = cert.get("kesten_renewal", {}).get("exact_sumI_lo_int")
    if expected_int_lo is not None:
        require(
            int_sum_lo == int(expected_int_lo),
            f"Mismatch vs stored exact_sumI_lo_int: {int_sum_lo} != {expected_int_lo}",
        )

    sum_iv = None
    if HAS_MPMATH:
        sum_iv = kesten_mpmath_iv_from_int(b_map, s_max)
        require(sum_iv.a > 1, f"mpmath.iv sumI_lo <= 1: {sum_iv.a}")

    _, _, sum_drop_lo, sum_drop_hi = kesten_exact_fraction(b_map, s_max - 1)
    require(sum_drop_lo < Fraction(1), f"Dropping top span s={s_max} unexpectedly had sumI_lo >= 1")
    require(sum_drop_hi < Fraction(1), f"Dropping top span s={s_max} unexpectedly had sumI_hi >= 1")

    rtl_summary = None
    if args.log_rtl:
        rtl_map = parse_int_log(args.log_rtl, "RTL", P, Q)
        exact_matches = 0
        for s, (lo, hi) in sorted(rtl_map.items()):
            require(s in b_map, f"RTL log span s={s} not present in certificate")
            clo, chi = b_map[s]
            require(lo <= chi and clo <= hi, f"RTL disjoint from cert at s={s}: [{lo}, {hi}] vs [{clo}, {chi}]")
            if (lo, hi) == (clo, chi):
                exact_matches += 1
        rtl_summary = (min(rtl_map), max(rtl_map), len(rtl_map), exact_matches)

    ltr_summary = None
    if args.log_ltr:
        ltr_map = parse_int_log(args.log_ltr, "LTR", P, Q)
        exact_matches = 0
        for s, (lo, hi) in sorted(ltr_map.items()):
            require(s in b_map, f"LTR log span s={s} not present in certificate")
            clo, chi = b_map[s]
            require(lo <= chi and clo <= hi, f"LTR disjoint from cert at s={s}: [{lo}, {hi}] vs [{clo}, {chi}]")
            if (lo, hi) == (clo, chi):
                exact_matches += 1
        ltr_summary = (min(ltr_map), max(ltr_map), len(ltr_map), exact_matches)

    # All checks passed before printing any certified output.
    mu_frac = Fraction(Q, P)
    f_lo_str, f_hi_str = format_frac_outward(sum_f_lo, sum_f_hi, 15)
    drop_lo_str, drop_hi_str = format_frac_outward(sum_drop_lo, sum_drop_hi, 15)
    print(f"=== C_38a Kesten Renewal Verification (conditional on stored s=2..{s_max} intervals; s=1 analytic; mu={Q}/{P}={float(mu_frac):.8f}) ===")
    print(
        f"  Analytic span-1 check:       B_1(x)=x(1+x)/(1-x)={b1_exact.numerator}/{b1_exact.denominator} "
        f"in [{b_map[1][0]}, {b_map[1][1]}]/2^52 (PASS)"
    )
    print(
        f"  Exact Fraction (outward):    sumI in [{f_lo_str}, {f_hi_str}] "
        f"(exact sumI_lo > 1, PASS)"
    )
    print(
        f"  Exact int scale-2^52 (C11):  sumI_lo={int_sum_lo}/{SCALE} > 1 "
        f"(sumI_hi={int_sum_hi}/{SCALE}) (PASS)"
    )
    if sum_iv is not None:
        iv_lo_f, iv_hi_f = iv_endpoints_to_fractions(sum_iv)
        iv_lo_str, iv_hi_str = format_frac_outward(iv_lo_f, iv_hi_f, 15)
        print(f"  80-digit mpmath.iv (outward): sumI in [{iv_lo_str}, {iv_hi_str}] -> STRICTLY > 1 (PASS)")
    else:
        print("  80-digit mpmath.iv:          skipped (mpmath not installed; exact stdlib Fraction + int checks PASSED)")
    print(
        f"  Conditional rational LB (given stored B_2..B_{s_max} enclosures; B_1 analytic): "
        f"mu_{{Z^2}} >= {mu_frac.numerator}/{mu_frac.denominator} = {float(mu_frac):.8f}"
    )
    print(f"  [Drop s={s_max} check] sumI(1..{s_max - 1}) in [{drop_lo_str}, {drop_hi_str}] (strictly < 1, REJECTED, PASS)")
    if rtl_summary is not None:
        s0, s1, cnt, ex = rtl_summary
        print(
            f"  [RTL CPU log check] s={s0}..{s1}: {cnt}/{cnt} intervals overlap cert "
            f"({ex}/{cnt} exact integer matches with cert, PASS)"
        )
    if ltr_summary is not None:
        s0, s1, cnt, ex = ltr_summary
        print(
            f"  [LTR CPU log check] s={s0}..{s1}: {cnt}/{cnt} intervals overlap cert "
            f"({ex}/{cnt} exact integer matches with cert, PASS)"
        )


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify C_38a Kesten renewal certificate and CPU logs.")
    ap.add_argument(
        "--cert",
        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "cert_c38a_span20.json"),
        help="Path to cert_c38a_span20.json",
    )
    ap.add_argument("--log-rtl", default="", help="Optional RTL CPU transfer-matrix log to compare")
    ap.add_argument("--log-ltr", default="", help="Optional LTR CPU transfer-matrix log to compare")
    args = ap.parse_args()
    try:
        run_verification(args)
    except ValueError as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
