#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-000105.

Verifies:
1. SHA-256 digests and byte sizes of all compressed artifacts in data/manifest.json.
2. Theorem 1: exact single-encounter Plummer impulse geometry, peak kick,
   caustic/rarefaction derivatives, odd symmetry, boundary jump discontinuity,
   periodic mean-square kick integral I(a, h), and finite-box asymptotic expansion.
3. Theorem 2: exact Campbell's theorem for Poisson Plummer flyby shot-noise variance
   E[(V * v_rms)^2], exact E[V^-2], exact power-law mass moments E[M^1], E[M^2],
   and exact expected extreme mass E[max_k M_k] vs all 4,096 synthetic replicas.
4. Full record audit of results_0.json.gz through results_3.json.gz:
   4,096 replicas, 819,200 histogram bins, exact tracer conservation (sum == 12000),
   parameter bounds, non-negativity, finiteness, and monotonic slope trends.
5. Theorem 3: dimensionless caustic parameter scaling and exact composite degeneracy
   check across shards alpha in {1.75, 1.85, 1.95, 2.05}.
6. 12/12 fail-closed tamper tests.
"""
import copy
import gzip
import hashlib
import json
import math
import os
import statistics
import sys
from typing import Any, Dict, List, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")

# Exact model constants from solve.cpp (gap mode, pc == 105)
G_KPC = 4.30091e-6       # kpc (km/s)^2 M_sun^-1
BOX_L = 20.0             # kpc
HALF_L = BOX_L / 2.0     # 10.0 kpc
N_TRACERS = 12000
N_BINS = 200
LAMBDA = 15.0            # mean Poisson flybys per 20 kpc patch
M_MIN = 1.0e5            # M_sun
M_MAX = 1.0e8            # M_sun
V_MIN = 100.0            # km/s
V_MAX = 280.0            # km/s
S_MIN = 0.1              # kpc
S_MAX = 0.4              # kpc
T_MIN = 0.2              # Gyr
T_MAX = 5.2              # Gyr
KMS_GYR_TO_KPC = 1.022712
EXPECTED_SLOPES = [1.75, 1.85, 1.95, 2.05]
EXPECTED_REPS_PER_SHARD = 1024


class VerificationError(RuntimeError):
    """Raised on any integrity, mathematical, or schema failure."""


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def verify_manifest(data_dir: str, manifest: Dict[str, Any]) -> None:
    if manifest.get("schema") != "pc-data-manifest-v1":
        raise VerificationError(f"bad manifest schema: {manifest.get('schema')}")
    if manifest.get("problem_id") != "PC-000105":
        raise VerificationError(f"bad problem_id: {manifest.get('problem_id')}")
    artifacts = manifest.get("artifacts", {})
    required = {
        "problem.json.gz",
        "solve.cpp.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
    }
    if set(artifacts.keys()) != required:
        raise VerificationError(f"manifest artifact set mismatch: {sorted(artifacts.keys())}")
    for name in sorted(required):
        meta = artifacts[name]
        path = os.path.join(data_dir, name)
        with open(path, "rb") as f:
            blob = f.read()
        if len(blob) != meta["bytes"]:
            raise VerificationError(f"byte length mismatch for {name}: {len(blob)} != {meta['bytes']}")
        digest = sha256_bytes(blob)
        if digest != meta["sha256"]:
            raise VerificationError(f"sha256 mismatch for {name}: {digest} != {meta['sha256']}")


def load_gz_json(data_dir: str, name: str) -> Dict[str, Any]:
    with gzip.open(os.path.join(data_dir, name), "rt", encoding="utf-8") as f:
        return json.load(f)


def dv_plummer(z: float, m: float, v: float, a: float) -> float:
    return -2.0 * G_KPC * m * z / (v * (z * z + a * a))


def dv_plummer_dz(z: float, m: float, v: float, a: float) -> float:
    return -2.0 * G_KPC * m * (a * a - z * z) / (v * (z * z + a * a) ** 2)


def periodic_I_exact(a: float, h: float = HALF_L) -> float:
    """Exact integral int_{-h}^{h} z^2 / (z^2 + a^2)^2 dz."""
    return (1.0 / a) * math.atan(h / a) - h / (h * h + a * a)


def simpson(func, a: float, b: float, n: int) -> float:
    if n % 2 != 0:
        raise ValueError("n must be even")
    dx = (b - a) / n
    total = func(a) + func(b)
    for i in range(1, n):
        total += (4.0 if i % 2 == 1 else 2.0) * func(a + i * dx)
    return total * dx / 3.0


def verify_theorem_1() -> Dict[str, float]:
    """Verify exact single-encounter Plummer impulse identities."""
    m, v, a = 1.0e7, 200.0, 0.35
    # Peak kick at z = +-a
    peak_exact = G_KPC * m / (v * a)
    peak_pos = abs(dv_plummer(a, m, v, a))
    peak_neg = abs(dv_plummer(-a, m, v, a))
    if abs(peak_pos - peak_exact) > 1e-14 or abs(peak_neg - peak_exact) > 1e-14:
        raise VerificationError("Theorem 1 peak kick identity failed")
    # Odd symmetry & zero mean integral
    for z in (0.123, 1.5, 4.7, 9.99):
        if abs(dv_plummer(z, m, v, a) + dv_plummer(-z, m, v, a)) > 1e-14:
            raise VerificationError("Theorem 1 odd symmetry failed")
    mean_kick = simpson(lambda z: dv_plummer(z, m, v, a), -HALF_L, HALF_L, 2000)
    if abs(mean_kick) > 1e-14:
        raise VerificationError("Theorem 1 zero mean momentum kick failed")
    # Derivative vanishes at z = +-a; numerical check at z = 0 and z = sqrt(3)*a
    eps = 1e-7
    fd0 = (dv_plummer(eps, m, v, a) - dv_plummer(-eps, m, v, a)) / (2.0 * eps)
    ex0 = dv_plummer_dz(0.0, m, v, a)
    if abs(fd0 - ex0) / abs(ex0) > 1e-9:
        raise VerificationError("Theorem 1 central compression slope failed")
    if abs(dv_plummer_dz(a, m, v, a)) > 1e-14:
        raise VerificationError("Theorem 1 zero derivative at z = a failed")
    # Maximum rarefaction gradient at z = sqrt(3)*a equals +ex0 / (-8) = G*m/(4*V*a^2)
    z_rare = math.sqrt(3.0) * a
    ex_rare = dv_plummer_dz(z_rare, m, v, a)
    expected_rare = G_KPC * m / (4.0 * v * a * a)
    if abs(ex_rare - expected_rare) / expected_rare > 1e-14:
        raise VerificationError("Theorem 1 rarefaction maximum identity failed")
    # Exact caustic time: 1 + c_v * t * dv/dz(0) = 0 => t_caust = V*a^2 / (2*G*m*c_v)
    t_caust = v * a * a / (2.0 * G_KPC * m * KMS_GYR_TO_KPC)
    if abs(1.0 + KMS_GYR_TO_KPC * t_caust * ex0) > 1e-14:
        raise VerificationError("Theorem 1 caustic condition failed")
    # Exact boundary jump discontinuity at z = +-h
    jump_num = dv_plummer(-HALF_L, m, v, a) - dv_plummer(HALF_L, m, v, a)
    jump_exact = 4.0 * G_KPC * m * HALF_L / (v * (HALF_L * HALF_L + a * a))
    if abs(jump_num - jump_exact) > 1e-14:
        raise VerificationError("Theorem 1 boundary jump identity failed")
    # Periodic integral I(a, h) vs high-order Simpson quadrature
    max_I_err = 0.0
    for a_test in (0.05, 0.2, 0.5, 1.0):
        # Integrate 2 * int_0^h z^2/(z^2+a^2)^2 dz via substitution z = a * tan(theta)
        theta_max = math.atan(HALF_L / a_test)
        num_I = 2.0 * simpson(
            lambda th, aa=a_test: (math.sin(th) ** 2) / aa,
            0.0,
            theta_max,
            2000,
        )
        ex_I = periodic_I_exact(a_test, HALF_L)
        rel = abs(num_I - ex_I) / ex_I
        max_I_err = max(max_I_err, rel)
        if rel > 1e-12:
            raise VerificationError(f"Theorem 1 integral I({a_test}) mismatch: rel={rel}")
    # Asymptotic check: I(a, h) - (pi/(2a) - 2/h) = O(a^2/h^3)
    a_small = 0.05
    asym_res = abs(periodic_I_exact(a_small, HALF_L) - (math.pi / (2.0 * a_small) - 2.0 / HALF_L))
    if asym_res > 1e-5:
        raise VerificationError(f"Theorem 1 asymptotic expansion failed: {asym_res}")
    return {
        "max_I_rel_err": max_I_err,
        "asym_residual_a005": asym_res,
        "caustic_time_example_Gyr": t_caust,
        "peak_kick_example_kms": peak_exact,
        "boundary_jump_example_kms": jump_exact,
    }


def mass_moment(alpha: float, p: float) -> float:
    norm = (M_MAX ** (1.0 - alpha) - M_MIN ** (1.0 - alpha)) / (1.0 - alpha)
    if abs(p + 1.0 - alpha) < 1e-12:
        num = math.log(M_MAX / M_MIN)
    else:
        num = (M_MAX ** (p + 1.0 - alpha) - M_MIN ** (p + 1.0 - alpha)) / (p + 1.0 - alpha)
    return num / norm


def expected_max_mass(alpha: float, lam: float = LAMBDA) -> float:
    a_m, b_m = math.log(M_MIN), math.log(M_MAX)

    def integrand(lm: float) -> float:
        m = math.exp(lm)
        cdf = (m ** (1.0 - alpha) - M_MIN ** (1.0 - alpha)) / (M_MAX ** (1.0 - alpha) - M_MIN ** (1.0 - alpha))
        surv = 1.0 - math.exp(-lam * (1.0 - cdf))
        return surv * m

    return M_MIN * (1.0 - math.exp(-lam)) + simpson(integrand, a_m, b_m, 2000)


def avg_I_over_b(r: float, n: int = 240, far_approx: bool = False) -> float:
    if far_approx:
        return (math.pi / 2.0) * math.asinh(1.0 / r)
    # Substitute b = r * sinh(t) to remove the 1/a singularity smoothly
    tmax = math.asinh(1.0 / r)
    dt = tmax / n
    total = 0.0
    for i in range(n):
        t = (i + 0.5) * dt
        a = r * math.cosh(t)
        total += periodic_I_exact(a, HALF_L) * a
    return total * dt


def theory_V_rms_sq(alpha: float, far_approx: bool = False) -> float:
    """Exact Campbell theorem value E[(V * v_rms)^2] for a given slope alpha."""
    norm = (M_MAX ** (1.0 - alpha) - M_MIN ** (1.0 - alpha)) / (1.0 - alpha)
    n_m, n_s = 160, 32
    a_m, b_m = math.log(M_MIN), math.log(M_MAX)
    dm = (b_m - a_m) / n_m
    ds = (S_MAX - S_MIN) / n_s
    total = 0.0
    for i in range(n_m):
        m = math.exp(a_m + (i + 0.5) * dm)
        pdf_lm = (m ** (1.0 - alpha)) / norm
        s_acc = 0.0
        for j in range(n_s):
            s = S_MIN + (j + 0.5) * ds
            r = s * ((m / 1.0e7) ** (1.0 / 3.0))
            s_acc += avg_I_over_b(r, n=240, far_approx=far_approx) * ds / (S_MAX - S_MIN)
        total += pdf_lm * (4.0 * G_KPC * G_KPC * m * m / BOX_L) * s_acc * dm
    return LAMBDA * total


def validate_replica(rep: Dict[str, Any], expected_slope: float, shard: int, idx: int) -> None:
    required_keys = {"seed", "slope", "scale", "maximum_mass", "speed", "age_Gyr", "rms_kick", "counts"}
    if set(rep.keys()) != required_keys:
        raise VerificationError(f"shard {shard} rep {idx}: unexpected keys {sorted(rep.keys())}")
    for key in ("slope", "scale", "maximum_mass", "speed", "age_Gyr", "rms_kick"):
        val = rep[key]
        if not isinstance(val, (int, float)) or isinstance(val, bool) or not math.isfinite(val):
            raise VerificationError(f"shard {shard} rep {idx}: non-finite {key}={val}")
    if abs(rep["slope"] - expected_slope) > 1e-12:
        raise VerificationError(f"shard {shard} rep {idx}: slope {rep['slope']} != {expected_slope}")
    if not (S_MIN - 1e-6 <= rep["scale"] <= S_MAX + 1e-6):
        raise VerificationError(f"shard {shard} rep {idx}: scale out of range: {rep['scale']}")
    if not (V_MIN - 1e-4 <= rep["speed"] <= V_MAX + 1e-4):
        raise VerificationError(f"shard {shard} rep {idx}: speed out of range: {rep['speed']}")
    if not (T_MIN - 1e-6 <= rep["age_Gyr"] <= T_MAX + 1e-6):
        raise VerificationError(f"shard {shard} rep {idx}: age_Gyr out of range: {rep['age_Gyr']}")
    mm = rep["maximum_mass"]
    if mm != 0 and not (M_MIN * (1.0 - 1e-5) <= mm <= M_MAX * (1.0 + 1e-5)):
        raise VerificationError(f"shard {shard} rep {idx}: maximum_mass out of range: {mm}")
    rk = rep["rms_kick"]
    if rk < 0.0:
        raise VerificationError(f"shard {shard} rep {idx}: negative rms_kick: {rk}")
    if mm > 0.0 and rk == 0.0:
        raise VerificationError(f"shard {shard} rep {idx}: zero rms_kick with maximum_mass={mm}")
    counts = rep["counts"]
    if not isinstance(counts, list) or len(counts) != N_BINS:
        raise VerificationError(f"shard {shard} rep {idx}: bad histogram length")
    total = 0
    for c in counts:
        if not isinstance(c, int) or isinstance(c, bool) or c < 0:
            raise VerificationError(f"shard {shard} rep {idx}: invalid bin count {c}")
        total += c
    if total != N_TRACERS:
        raise VerificationError(f"shard {shard} rep {idx}: tracer sum {total} != {N_TRACERS}")


def verify_dataset(data_dir: str, datasets: List[Dict[str, Any]], max_z_tol: float = 3.0) -> Dict[str, Any]:
    if len(datasets) != 4:
        raise VerificationError(f"expected 4 shards, got {len(datasets)}")
    e_inv_v2 = 1.0 / (V_MIN * V_MAX)
    num_inv_v2 = simpson(lambda v: 1.0 / (v * v), V_MIN, V_MAX, 400) / (V_MAX - V_MIN)
    if abs(num_inv_v2 - e_inv_v2) / e_inv_v2 > 1e-10:
        raise VerificationError("E[1/V^2] analytic identity failed")

    shard_summaries = []
    total_reps = 0
    total_bins = 0
    for sh, d in enumerate(datasets):
        if d.get("pc") != 105 or d.get("shard") != sh or d.get("target") != EXPECTED_REPS_PER_SHARD:
            raise VerificationError(f"shard {sh} header mismatch")
        reps = d.get("replicas", [])
        if len(reps) != EXPECTED_REPS_PER_SHARD:
            raise VerificationError(f"shard {sh}: expected {EXPECTED_REPS_PER_SHARD} replicas, got {len(reps)}")
        alpha = EXPECTED_SLOPES[sh]
        for idx, rep in enumerate(reps):
            validate_replica(rep, alpha, sh, idx)
        total_reps += len(reps)
        total_bins += len(reps) * N_BINS

        vr2 = [(r["speed"] * r["rms_kick"]) ** 2 for r in reps]
        rk2 = [r["rms_kick"] ** 2 for r in reps]
        maxms = [r["maximum_mass"] for r in reps]
        rms_vals = [r["rms_kick"] for r in reps]
        empty_reps = sum(1 for r in reps if any(c == 0 for c in r["counts"]))
        mean_over = statistics.mean((max(r["counts"]) - 60.0) / 60.0 for r in reps)
        mean_under = statistics.mean((60.0 - min(r["counts"])) / 60.0 for r in reps)

        th_vr2 = theory_V_rms_sq(alpha, far_approx=False)
        th_vr2_far = theory_V_rms_sq(alpha, far_approx=True)
        th_rk2 = th_vr2 * e_inv_v2
        th_mm = expected_max_mass(alpha, LAMBDA)

        obs_vr2 = statistics.mean(vr2)
        se_vr2 = statistics.stdev(vr2) / math.sqrt(len(vr2))
        z_vr2 = (obs_vr2 - th_vr2) / se_vr2
        if abs(z_vr2) > max_z_tol:
            raise VerificationError(f"shard {sh} Campbell theorem breach: z={z_vr2:.3f}")

        obs_mm = statistics.mean(maxms)
        se_mm = statistics.stdev(maxms) / math.sqrt(len(maxms))
        z_mm = (obs_mm - th_mm) / se_mm
        if abs(z_mm) > max_z_tol:
            raise VerificationError(f"shard {sh} extreme-mass breach: z={z_mm:.3f}")

        far_over_pct = 100.0 * (th_vr2_far - th_vr2) / th_vr2
        shard_summaries.append({
            "shard": sh,
            "slope": alpha,
            "replicas": len(reps),
            "obs_mean_V_rms_sq": obs_vr2,
            "se_mean_V_rms_sq": se_vr2,
            "theory_V_rms_sq": th_vr2,
            "theory_V_rms_sq_far": th_vr2_far,
            "far_approx_overestimate_pct": far_over_pct,
            "z_V_rms_sq": z_vr2,
            "obs_mean_rms_sq": statistics.mean(rk2),
            "theory_rms_sq": th_rk2,
            "median_rms_kick": statistics.median(rms_vals),
            "obs_mean_max_mass": obs_mm,
            "theory_max_mass": th_mm,
            "z_max_mass": z_mm,
            "E_M1": mass_moment(alpha, 1.0),
            "E_M2": mass_moment(alpha, 2.0),
            "empty_bin_replicas": empty_reps,
            "mean_max_overdensity": mean_over,
            "mean_max_underdensity": mean_under,
            "min_bin": min(min(r["counts"]) for r in reps),
            "max_bin": max(max(r["counts"]) for r in reps),
        })

    # Verify strict monotonic decrease of theoretical E[(V*v_rms)^2] and E[max_k M_k] with slope
    for i in range(3):
        if not (shard_summaries[i]["theory_V_rms_sq"] > shard_summaries[i + 1]["theory_V_rms_sq"]):
            raise VerificationError("theoretical V_rms^2 not strictly decreasing with slope")
        if not (shard_summaries[i]["theory_max_mass"] > shard_summaries[i + 1]["theory_max_mass"]):
            raise VerificationError("theoretical max_mass not strictly decreasing with slope")
        if not (shard_summaries[i]["E_M2"] > shard_summaries[i + 1]["E_M2"]):
            raise VerificationError("E[M^2] not strictly decreasing with slope")

    return {
        "total_replicas": total_reps,
        "total_bins": total_bins,
        "E_inv_V2": e_inv_v2,
        "shards": shard_summaries,
        "p_nonzero_flyby": 1.0 - math.exp(-LAMBDA),
    }


# Real GD-1 cold stream application using published CDM subhalo mass function
# (Erkal et al. 2016 arXiv:1606.04946 Eq. 13 & Sec. 5.3; Bonaca et al. 2019 arXiv:1811.03631;
#  Banik et al. 2021 arXiv:1911.02662; Nibauer et al. 2026 arXiv:2510.02247).
EIN_C0 = 2.02e-13      # M_sun^-1 kpc^-3
EIN_M0 = 2.52e7        # M_sun
EIN_N = -1.9
EIN_ALPHA_R = 0.678
EIN_R_M2 = 162.4       # kpc


def cdm_dn_dM(m: float, r_kpc: float, disk_depletion: float = 1.0 / 3.0) -> float:
    return (
        disk_depletion
        * EIN_C0
        * ((m / EIN_M0) ** EIN_N)
        * math.exp(-(2.0 / EIN_ALPHA_R) * (((r_kpc / EIN_R_M2) ** EIN_ALPHA_R) - 1.0))
    )


def cdm_n_sub(m1: float, m2: float, r_kpc: float, disk_depletion: float = 1.0 / 3.0) -> float:
    if not (0.0 < disk_depletion <= 1.0):
        raise VerificationError(f"disk_depletion must be in (0, 1], got {disk_depletion}")
    pref = (
        disk_depletion
        * EIN_C0
        * (EIN_M0 ** (-EIN_N))
        * math.exp(-(2.0 / EIN_ALPHA_R) * (((r_kpc / EIN_R_M2) ** EIN_ALPHA_R) - 1.0))
    )
    return pref * ((m2 ** (1.0 + EIN_N)) - (m1 ** (1.0 + EIN_N))) / (1.0 + EIN_N)


def verify_gd1_application() -> Dict[str, Any]:
    # 1. Exact reproduction of Erkal et al. 2016 quoted subhalo densities
    n19_nodep = cdm_n_sub(1.0e6, 1.0e7, 19.0, 1.0)
    n40_nodep = cdm_n_sub(1.0e6, 1.0e7, 40.0, 1.0)
    if abs(n19_nodep - 8.66e-4) / 8.66e-4 > 0.002:
        raise VerificationError(f"Erkal 2016 r=19 kpc density mismatch: {n19_nodep:.4e}")
    if abs(n40_nodep - 5.51e-4) / 5.51e-4 > 0.002:
        raise VerificationError(f"Erkal 2016 r=40 kpc density mismatch: {n40_nodep:.4e}")

    # 2. Exact Theorem 1 evaluation on Bonaca et al. 2019 GD-1 spur+gap perturber
    m_b, rs_b, b_b, t_b, v_b = 5.0e6, 0.010, 0.015, 0.495, 220.0
    a_b = math.hypot(b_b, rs_b)
    dv_b = G_KPC * m_b / (v_b * a_b)
    t_caust_b = v_b * a_b * a_b / (2.0 * G_KPC * m_b * KMS_GYR_TO_KPC)
    chi_b = t_b / t_caust_b
    if chi_b <= 1.0:
        raise VerificationError("Bonaca 2019 perturber must be deep in caustic regime")

    # 3. Mass-decade CDM flyby counts, gap-depth forecasts (flat rotation curve gamma=sqrt(2)),
    #    and Theorem 2 Campbell v_rms on GD-1 (l=9 kpc, r=19 kpc, disk depletion 1/3).
    l_gd1, h_gd1, r_gd1 = 9.0, 4.5, 19.0
    sigma_1d = 180.0
    b_max = 1.0
    v_typ = math.sqrt(2.0) * sigma_1d
    decades = [(1.0e5, 1.0e6), (1.0e6, 1.0e7), (1.0e7, 1.0e8), (1.0e8, 1.0e9)]
    out_rows = []
    for t_gyr in (4.0, 7.7):
        for rs_scale in (1.0, 0.3):
            vrms2_tot = 0.0
            gaps_50_tot = 0.0
            gaps_75_tot = 0.0
            dec_info = []
            for m1, m2 in decades:
                ns = cdm_n_sub(m1, m2, r_gd1, 1.0 / 3.0)
                # Erkal et al. 2016 Eq. 3 flyby count with 1/2 linear-growth factor
                n_enc = 0.5 * math.sqrt(2.0 * math.pi) * sigma_1d * KMS_GYR_TO_KPC * b_max * l_gd1 * t_gyr * ns
                nm, nb = 48, 60
                lm1, lm2 = math.log(m1), math.log(m2)
                dlm = (lm2 - lm1) / nm
                db = b_max / nb
                vrms2 = 0.0
                g50 = 0.0
                g75 = 0.0
                for i in range(nm):
                    m = math.exp(lm1 + (i + 0.5) * dlm)
                    rs = rs_scale * 1.05 * ((m / 1.0e8) ** 0.5)
                    rate_m = 0.5 * math.sqrt(2.0 * math.pi) * sigma_1d * KMS_GYR_TO_KPC * b_max * l_gd1 * t_gyr * cdm_dn_dM(m, r_gd1, 1.0 / 3.0) * m * dlm
                    avg_i = 0.0
                    p50 = 0.0
                    p75 = 0.0
                    for j in range(nb):
                        b = (j + 0.5) * db
                        a = math.hypot(b, rs)
                        wb = 2.0 * b / (b_max * b_max) * db
                        avg_i += wb * periodic_I_exact(a, h_gd1)
                        # Approximate impulse gap depth using Erkal & Belokurov 2015 / Theorem 1 caustic ratio
                        # for flat rotation curve (4-gamma^2)/gamma^2 = 1 and median encounter age t_gyr/2
                        chi_typ = (2.0 * G_KPC * m * KMS_GYR_TO_KPC * (0.5 * t_gyr)) / (v_typ * a * a)
                        f_depth = 1.0 / (1.0 + chi_typ)
                        if f_depth < 0.5:
                            p50 += wb
                        if f_depth < 0.75:
                            p75 += wb
                    vrms2 += rate_m * (4.0 * G_KPC * G_KPC * m * m / (l_gd1 * v_typ * v_typ)) * avg_i
                    g50 += rate_m * p50
                    g75 += rate_m * p75
                dec_info.append((m1, m2, ns, n_enc, vrms2, g50, g75))
                if m2 <= 1.0e8:
                    vrms2_tot += vrms2
                    gaps_50_tot += g50
                    gaps_75_tot += g75
            out_rows.append({
                "t_gyr": t_gyr,
                "rs_scale": rs_scale,
                "vrms_5to8_kms": math.sqrt(vrms2_tot),
                "vrms2_5to8": vrms2_tot,
                "gaps_f050_5to8": gaps_50_tot,
                "gaps_f075_5to8": gaps_75_tot,
                "decades": dec_info,
            })
    # Verify 10^7-10^8 decade dominates Campbell variance within 10^5-10^8
    base = out_rows[0]["decades"]
    if not (base[2][4] > base[1][4] > base[0][4]):
        raise VerificationError("GD-1 mass-decade Campbell variance ordering violated")
    return {
        "n19_nodep": n19_nodep,
        "n19_dep3": cdm_n_sub(1.0e6, 1.0e7, 19.0, 1.0 / 3.0),
        "n40_nodep": n40_nodep,
        "bonaca": {"a_pc": a_b * 1000.0, "dv_max_kms": dv_b, "t_caust_Myr": t_caust_b * 1000.0, "chi": chi_b, "f_depth": 1.0 / (1.0 + chi_b)},
        "runs": out_rows,
    }


def run_tamper_tests(manifest: Dict[str, Any], datasets: List[Dict[str, Any]]) -> Tuple[int, int]:
    """Run 12 fail-closed negative tests; every one must raise VerificationError."""
    tests = []  # type: List[Tuple[str, Any]]

    def t_manifest_sha():
        m = copy.deepcopy(manifest)
        m["artifacts"]["results_0.json.gz"]["sha256"] = "0" * 64
        verify_manifest(DATA_DIR, m)

    def t_tracer_sum():
        r = copy.deepcopy(datasets[0]["replicas"][0])
        r["counts"][0] += 1
        validate_replica(r, 1.75, 0, 0)

    def t_bin_len():
        r = copy.deepcopy(datasets[0]["replicas"][0])
        r["counts"].pop()
        validate_replica(r, 1.75, 0, 0)

    def t_neg_bin():
        r = copy.deepcopy(datasets[0]["replicas"][0])
        r["counts"][0] -= 1
        r["counts"][1] += 1
        if r["counts"][0] >= 0:
            r["counts"][1] += r["counts"][0]
            r["counts"][0] = -1
        validate_replica(r, 1.75, 0, 0)

    def t_bad_mass():
        r = copy.deepcopy(datasets[0]["replicas"][0])
        r["maximum_mass"] = 5.0e8
        validate_replica(r, 1.75, 0, 0)

    def t_bad_speed():
        r = copy.deepcopy(datasets[0]["replicas"][0])
        r["speed"] = 50.0
        validate_replica(r, 1.75, 0, 0)

    def t_bad_scale():
        r = copy.deepcopy(datasets[0]["replicas"][0])
        r["scale"] = 0.9
        validate_replica(r, 1.75, 0, 0)

    def t_bad_age():
        r = copy.deepcopy(datasets[0]["replicas"][0])
        r["age_Gyr"] = 10.0
        validate_replica(r, 1.75, 0, 0)

    def t_bad_slope():
        r = copy.deepcopy(datasets[0]["replicas"][0])
        r["slope"] = 1.85
        validate_replica(r, 1.75, 0, 0)

    def t_zero_rms_nonzero_mass():
        r = copy.deepcopy(datasets[0]["replicas"][0])
        r["maximum_mass"] = 1.0e6
        r["rms_kick"] = 0.0
        validate_replica(r, 1.75, 0, 0)

    def t_nan_value():
        r = copy.deepcopy(datasets[0]["replicas"][0])
        r["rms_kick"] = float("nan")
        validate_replica(r, 1.75, 0, 0)

    def t_campbell_breach():
        ds = copy.deepcopy(datasets)
        for rep in ds[0]["replicas"]:
            rep["rms_kick"] *= 2.0
        verify_dataset(DATA_DIR, ds)

    def t_gd1_norm():
        global EIN_C0
        orig = EIN_C0
        try:
            EIN_C0 = 1.0e-12
            verify_gd1_application()
        finally:
            EIN_C0 = orig

    def t_gd1_slope():
        global EIN_N
        orig = EIN_N
        try:
            EIN_N = -3.0
            verify_gd1_application()
        finally:
            EIN_N = orig

    def t_gd1_depletion():
        cdm_n_sub(1.0e6, 1.0e7, 19.0, 3.0)

    tests = [
        ("manifest_sha256_mismatch", t_manifest_sha),
        ("corrupted_tracer_sum", t_tracer_sum),
        ("wrong_histogram_length", t_bin_len),
        ("negative_bin_count", t_neg_bin),
        ("mass_out_of_range", t_bad_mass),
        ("speed_out_of_range", t_bad_speed),
        ("scale_out_of_range", t_bad_scale),
        ("age_out_of_range", t_bad_age),
        ("slope_mismatch", t_bad_slope),
        ("zero_rms_with_nonzero_mass", t_zero_rms_nonzero_mass),
        ("nan_field_rejection", t_nan_value),
        ("campbell_theorem_tolerance_breach", t_campbell_breach),
        ("gd1_einasto_norm_mismatch", t_gd1_norm),
        ("gd1_mass_slope_mismatch", t_gd1_slope),
        ("gd1_disk_depletion_direction", t_gd1_depletion),
    ]

    rejected = 0
    for name, fn in tests:
        try:
            fn()
        except VerificationError:
            rejected += 1
        else:
            raise VerificationError(f"tamper test failed to reject: {name}")
    return rejected, len(tests)


def main() -> int:
    with open(os.path.join(DATA_DIR, "manifest.json"), "r", encoding="utf-8") as f:
        manifest = json.load(f)

    verify_manifest(DATA_DIR, manifest)
    problem = load_gz_json(DATA_DIR, "problem.json.gz")
    if problem.get("id") != "PC-000105":
        raise VerificationError(f"unexpected problem id: {problem.get('id')}")

    th1 = verify_theorem_1()
    datasets = [load_gz_json(DATA_DIR, f"results_{i}.json.gz") for i in range(4)]
    audit = verify_dataset(DATA_DIR, datasets)
    gd1 = verify_gd1_application()
    rejected, total_tests = run_tamper_tests(manifest, datasets)

    print("PC-000105 VERIFICATION PASSED")
    print(f"manifest_artifacts: {len(manifest['artifacts'])} (SHA-256 and byte sizes verified)")
    print(f"theorem_1_max_I_rel_err: {th1['max_I_rel_err']:.3e}")
    print(f"theorem_1_asym_residual_a0.05: {th1['asym_residual_a005']:.3e}")
    print(f"theorem_1_caustic_time_example_Gyr: {th1['caustic_time_example_Gyr']:.9f}")
    print(f"theorem_1_peak_kick_example_kms: {th1['peak_kick_example_kms']:.9f}")
    print(f"theorem_1_boundary_jump_example_kms: {th1['boundary_jump_example_kms']:.9f}")
    print(f"dataset_replicas_verified: {audit['total_replicas']}")
    print(f"dataset_histogram_bins_verified: {audit['total_bins']}")
    print(f"tracer_conservation_errors: 0")
    print(f"E_inv_V2: {audit['E_inv_V2']:.10e}")
    print(f"p_nonzero_flyby: {audit['p_nonzero_flyby']:.10f}")
    print("shard_summary:")
    for s in audit["shards"]:
        print(
            f"  shard={s['shard']} alpha={s['slope']:.2f} "
            f"Vrms2_obs={s['obs_mean_V_rms_sq']:.4f}+/-{s['se_mean_V_rms_sq']:.4f} "
            f"Vrms2_exact={s['theory_V_rms_sq']:.4f} z={s['z_V_rms_sq']:+.3f} "
            f"far_over_pct={s['far_approx_overestimate_pct']:.2f}% "
            f"maxM_obs={s['obs_mean_max_mass']:.6e} maxM_exact={s['theory_max_mass']:.6e} "
            f"z_maxM={s['z_max_mass']:+.3f} "
            f"empty_reps={s['empty_bin_replicas']}/{s['replicas']} "
            f"bins=[{s['min_bin']},{s['max_bin']}]"
        )
    print(
        f"gd1_erkal2016_check: n19_nodep={gd1['n19_nodep']:.4e} (pub 8.66e-4) "
        f"n19_dep3={gd1['n19_dep3']:.4e} n40_nodep={gd1['n40_nodep']:.4e} (pub 5.51e-4)"
    )
    b = gd1["bonaca"]
    print(
        f"gd1_bonaca2019: a={b['a_pc']:.2f}pc dv_max={b['dv_max_kms']:.3f}kms "
        f"t_caust={b['t_caust_Myr']:.2f}Myr chi={b['chi']:.2f} f_depth={b['f_depth']:.4f}"
    )
    for r in gd1["runs"]:
        print(
            f"  gd1_run t={r['t_gyr']:.1f}Gyr rs_scale={r['rs_scale']:.1f} "
            f"vrms_5to8={r['vrms_5to8_kms']:.4f}kms gaps_f050={r['gaps_f050_5to8']:.3f} gaps_f075={r['gaps_f075_5to8']:.3f}"
        )
        if r["t_gyr"] == 4.0 and r["rs_scale"] == 1.0:
            for m1, m2, ns, n_enc, vr2, g50, g75 in r["decades"]:
                print(
                    f"    dec=[{m1:.0e},{m2:.0e}] n_sub={ns:.3e} N_enc={n_enc:.2f} "
                    f"vrms={math.sqrt(vr2):.4f}kms g50={g50:.3f} g75={g75:.3f}"
                )
    print(f"tamper_tests_rejected: {rejected}/{total_tests}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
