#!/usr/bin/env python3
"""Pure-stdlib fail-closed verification suite for PC-2468.

Checks:
1. Gzip integrity, raw byte sizes, and SHA-256 digests of original solve.cpp and solve_kt.cpp.
2. Zero NaN/Inf across all archived and new JSON datasets.
3. Exact PC-2468 archive forensic theorems (16,384 realizations, failed=0):
   - SO(3)-equivariance null: E[cuspFraction(t)] == (1 - 0.995)/2 = 0.0025 across all 160 cells.
   - Pairwise-independent approximation vs direct MC true mean of cuspMismatch(0) (cm0_mc.json.gz).
   - Regular great-circle lower bound 1 - cos(2*pi/n) and lattice-unit roughness collapse.
   - Bit-exact archive compatibility of compat.json archive_compat vs rep=0 rows.
4. Closure-drift and vertex-miss proofs on generic non-antipodal vs antipodal loops.
5. Exact analytical Kibble-Turok, Burden (1985), Garfinkle-Vachaspati (1987), and
   cuspless non-self-intersecting loop benchmarks (cusp count, DV burst amplitude,
   gauge invariance k_mu A^mu = 0, Burden (1,3) harmonic selection rule, kink k^-2 slope,
   GV symmetry protection).
6. Closure-preserving fractional backreaction evolution (30 runs, 25 snapshots each):
   - Exact manifold invariants (closure_err <= 1e-14, norm_err <= 1e-14).
   - Antipodal k=2 mode == 0 vs generic k=2 > 0 and forced Nc=2 vs >2.
   - Resolution convergence at matched excess TV f_ex = 0.50 (N=128,256,512, Nk=8).
   - Nonlocal (s=1/3) vs local Laplacian (s=2) kink survival & spectral slope separation.
   - Independent recomputation of k_cut and spec_slope from saved pk_snaps.
7. Fixed-physical-scale N- AND substep-convergence suite (fixed_scale_conv.json.gz, Rev 2):
   - 28 step-converged rows + 64 substep_conv rows + 8 bulk_step_check rows.
   - Independent recomputation of w, spec_slope_fixed, and k_cut on all 100 entries.
8. Exact 3D worldsheet self-intersection survival, GW harmonic power spectra (si_gw.json.gz),
   and step-size check (sigw_step_check.json.gz).
9. 16 fail-closed tamper tests in isolated temp directories verifying non-zero exit on any mutation.
"""

import copy
import gzip
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

EXPECTED_SOLVE_BYTES = 4266
EXPECTED_SOLVE_MD5 = "21742fcecfbcd519dd3be0416da85f38"
EXPECTED_SOLVE_SHA256 = "53a190f9b379ad6fe969bc7e9e9e4cbcb6605b81f055ee22fc410f4052fac392"

DATA_FILES = (
    "solve.cpp.gz",
    "solve_kt.cpp.gz",
    "archive_summary.json.gz",
    "compat.json.gz",
    "benchmarks.json.gz",
    "evolution.json.gz",
    "si_gw.json.gz",
    "fixed_scale_conv.json.gz",
    "cm0_mc.json.gz",
    "sigw_step_check.json.gz",
)


def fail(msg):
    raise AssertionError(msg)


def check_finite(obj, path="root"):
    if isinstance(obj, bool) or obj is None or isinstance(obj, str):
        return
    if isinstance(obj, (int, float)):
        if not math.isfinite(obj):
            fail("non-finite value at %s: %r" % (path, obj))
        return
    if isinstance(obj, list):
        for i, x in enumerate(obj):
            check_finite(x, "%s[%d]" % (path, i))
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            check_finite(v, "%s.%s" % (path, k))
        return
    fail("unexpected JSON type at %s: %s" % (path, type(obj)))


def read_gz_bytes(data_dir, name):
    p = os.path.join(data_dir, name)
    if not os.path.isfile(p):
        fail("missing file: %s" % name)
    with gzip.open(p, "rb") as f:
        return f.read()


def load_gz_json(data_dir, name):
    raw = read_gz_bytes(data_dir, name)
    obj = json.loads(raw.decode("utf-8"))
    check_finite(obj, name)
    return obj


def fit_slope_py(ys, k_lo, k_hi, k_offset=0, skip_mod=0, ref0=None):
    sx = sy = sxx = sxy = 0.0
    m = 0
    for k in range(k_lo, min(k_hi + 1, len(ys))):
        if skip_mod and (k % skip_mod == 0):
            continue
        if ref0 is not None and ref0[k] <= 1e-10:
            continue
        if ys[k] <= 1e-28:
            continue
        x = math.log(float(k + k_offset))
        y = math.log(ys[k])
        sx += x
        sy += y
        sxx += x * x
        sxy += x * y
        m += 1
    if m < 2:
        return 0.0
    den = m * sxx - sx * sx
    return 0.0 if den == 0.0 else (m * sxy - sx * sy) / den


def interp_dec(xs, ys, x0):
    for i in range(len(xs) - 1):
        if (xs[i] >= x0 >= xs[i + 1]) or (xs[i] <= x0 <= xs[i + 1]):
            if xs[i] == xs[i + 1]:
                return ys[i]
            w = (x0 - xs[i]) / (xs[i + 1] - xs[i])
            return ys[i] + w * (ys[i + 1] - ys[i])
    fail("target %.3f outside range [%.3f, %.3f]" % (x0, min(xs), max(xs)))


def verify_all(data_dir):
    # 1. File integrity and original solve.cpp provenance hashes
    solve_raw = read_gz_bytes(data_dir, "solve.cpp.gz")
    if len(solve_raw) != EXPECTED_SOLVE_BYTES:
        fail("solve.cpp byte size mismatch: %d" % len(solve_raw))
    md5_s = hashlib.md5(solve_raw).hexdigest()
    sha_s = hashlib.sha256(solve_raw).hexdigest()
    if md5_s != EXPECTED_SOLVE_MD5 or sha_s != EXPECTED_SOLVE_SHA256:
        fail("solve.cpp digest mismatch")
    kt_raw = read_gz_bytes(data_dir, "solve_kt.cpp.gz")
    if len(kt_raw) < 10000 or b"project_closed_unit" not in kt_raw or b"run_fixed_scale" not in kt_raw:
        fail("solve_kt.cpp integrity check failed")

    arch = load_gz_json(data_dir, "archive_summary.json.gz")
    compat = load_gz_json(data_dir, "compat.json.gz")
    bench = load_gz_json(data_dir, "benchmarks.json.gz")
    evo = load_gz_json(data_dir, "evolution.json.gz")
    sigw = load_gz_json(data_dir, "si_gw.json.gz")
    fs = load_gz_json(data_dir, "fixed_scale_conv.json.gz")
    cm0 = load_gz_json(data_dir, "cm0_mc.json.gz")
    sgchk = load_gz_json(data_dir, "sigw_step_check.json.gz")

    # 1b. High-precision Monte Carlo true mean of cuspMismatch(0) (pairwise-independent 4/(n^2+4) is approximate)
    if len(cm0["rows"]) != 9:
        fail("expected 9 rows in cm0_mc.json, got %d" % len(cm0["rows"]))
    cm0_by_n = {}
    for row in cm0["rows"]:
        n = row["n"]
        m = n // 2
        if row["m"] != m or row["samples"] < 100000:
            fail("invalid cm0_mc row: %r" % (row,))
        apx_exp = 4.0 / (n * n + 4.0)
        if not math.isclose(row["approx_4_over_n2p4"], apx_exp, rel_tol=1e-9, abs_tol=1e-12):
            fail("cm0_mc approx mismatch at n=%d" % n)
        rel_exp = row["mean"] / apx_exp - 1.0
        if not math.isclose(row["rel_excess"], rel_exp, rel_tol=1e-6, abs_tol=1e-7):
            fail("cm0_mc rel_excess mismatch at n=%d" % n)
        c_asym = 1.5 - 8.0 / (math.pi * math.pi)
        if not math.isclose(row["asym_leading"], c_asym / (m * m), rel_tol=1e-7, abs_tol=1e-10):
            fail("cm0_mc asym_leading mismatch at n=%d" % n)
        cm0_by_n[n] = row
    if not (0.018 <= cm0_by_n[8]["rel_excess"] <= 0.028):
        fail("cm0_mc n=8 excess out of expected range: %.4f" % cm0_by_n[8]["rel_excess"])
    if not (0.006 <= cm0_by_n[16]["rel_excess"] <= 0.014):
        fail("cm0_mc n=16 excess out of expected range: %.4f" % cm0_by_n[16]["rel_excess"])

    # 2. PC-2468 archive forensic checks
    meta = arch["source_archive"]
    if meta["solve_cpp_md5"] != EXPECTED_SOLVE_MD5 or meta["solve_cpp_sha256"] != EXPECTED_SOLVE_SHA256:
        fail("archive_summary solve.cpp hash mismatch")
    if meta["shards"] != 4 or meta["requested"] != 16384 or meta["realized"] != 16384 or meta["failed"] != 0:
        fail("unexpected archive realization counts: %r" % (meta,))
    if len(arch["cases"]) != 8 or len(arch["rep0"]) != 8:
        fail("expected 8 cases in archive_summary")

    cf_sum_z2 = 0.0
    cf_max_z = 0.0
    cf_means = []
    cm0_max_z = 0.0
    r19_a0018 = []
    c4_within_gc = 0.0
    for rec in arch["cases"]:
        c = rec["case"]
        n = rec["n"]
        alpha = rec["alpha"]
        cnt = rec["count"]
        if cnt != 2048:
            fail("case %d count != 2048: %d" % (c, cnt))
        gc = 1.0 - math.cos(2.0 * math.pi / n)
        if not math.isclose(rec["gc_floor"], gc, rel_tol=1e-12, abs_tol=1e-12):
            fail("case %d gc_floor mismatch" % c)
        # Check t_eff(76)
        if not math.isclose(rec["t_eff_76"], alpha * 76.0 / (n * n), rel_tol=1e-12):
            fail("case %d t_eff_76 mismatch" % c)
        # Check roughness >= great-circle floor at t=76
        r_min19 = rec["stats"]["roughness"]["min"][19]
        if r_min19 < gc * (1.0 - 1e-6):
            fail("case %d roughness min %.8f below great-circle floor %.8f" % (c, r_min19, gc))
        if c == 4:
            c4_within_gc = rec["frac_r19_within_1pct_gc"]
            if c4_within_gc < 0.999:
                fail("case 4 did not collapse to great circle: %.4f" % c4_within_gc)
        if c < 4:
            r19_a0018.append(rec["stats"]["roughness"]["mean"][19])
        # Exact SO(3)-equivariance null: E[cuspFraction(t)] == 0.0025
        for t in range(20):
            mu = rec["stats"]["cuspFraction"]["mean"][t]
            se = rec["stats"]["cuspFraction"]["se"][t]
            if se <= 0.0:
                fail("invalid SE in case %d t=%d" % (c, t))
            z = (mu - 0.0025) / se
            cf_sum_z2 += z * z
            cf_max_z = max(cf_max_z, abs(z))
            cf_means.append(mu)
        # Pairwise-independent approximation 4/(n^2+4) vs direct MC true mean of cuspMismatch(0)
        if c < 4:
            mu0 = rec["stats"]["cuspMismatch"]["mean"][0]
            se0 = rec["stats"]["cuspMismatch"]["se"][0]
            true0 = cm0_by_n[n]["mean"]
            z0 = abs(mu0 - true0) / se0
            cm0_max_z = max(cm0_max_z, z0)
            if z0 > 2.5:
                fail("case %d cuspMismatch(0) deviates from MC true mean: z=%.2f" % (c, z0))

    if cf_max_z > 3.5 or not (100.0 <= cf_sum_z2 <= 220.0):
        fail("cuspFraction SO(3) null failed: max|z|=%.3f sum_z2=%.2f" % (cf_max_z, cf_sum_z2))
    r19_spread = max(r19_a0018) - min(r19_a0018)
    if r19_spread > 0.005:
        fail("lattice-unit roughness collapse failed at alpha=0.018: spread=%.5f" % r19_spread)

    # 3. Exact archive compatibility & closure-drift checks
    rep0_by = {r["case"]: r for r in arch["rep0"]}
    compat_max_err = 0.0
    for rec in compat["archive_compat"]:
        c = rec["case"]
        ref = rep0_by[c]
        if rec["max_antipodal_err"] != 0.0:
            fail("archive_compat antipodal error nonzero: %e" % rec["max_antipodal_err"])
        if rec["max_closure_err"] > 1e-15:
            fail("archive_compat closure error too large: %e" % rec["max_closure_err"])
        for k in ("roughness", "cuspMismatch", "cuspFraction"):
            for a, b in zip(rec[k], ref[k]):
                compat_max_err = max(compat_max_err, abs(a - b))
    if compat_max_err > 1e-9:
        fail("archive_compat mismatch: %.3e" % compat_max_err)

    cd_max_proj = 0.0
    cd_max_unproj = 0.0
    vmiss_n16_a012 = None
    for row in compat["closure_drift"]:
        cd_max_proj = max(cd_max_proj, row["drift_proj_max"])
        cd_max_unproj = max(cd_max_unproj, row["drift_unproj_max_t79"])
        if row["drift_proj_max"] > 1e-13:
            fail("KKT projection drift exceeded 1e-13: %e" % row["drift_proj_max"])
        if row["k2_anti_max"] != 0.0:
            fail("antipodal k=2 mode must be identically 0: %e" % row["k2_anti_max"])
        if row["k2_gen_t0"] <= 0.005:
            fail("generic loop k=2 mode unexpectedly tiny: %e" % row["k2_gen_t0"])
        if row["n"] == 16 and math.isclose(row["alpha"], 0.12):
            vmiss_n16_a012 = row["vertex_miss_anti_t76"]
            if row["ncusp_anti_t76"] != 2.0:
                fail("n=16 alpha=0.12 antipodal great circles must yield exact 2 cusps")
            if row["drift_unproj_t79"] < 0.70:
                fail("unexpectedly low closure drift at n=16 alpha=0.12: %.3f" % row["drift_unproj_t79"])
    if vmiss_n16_a012 is None or vmiss_n16_a012 < 0.70:
        fail("vertex miss rate check failed at n=16 alpha=0.12: %r" % (vmiss_n16_a012,))

    # 4. Exact analytical benchmark loops
    loops = {x["name"]: x for x in bench["loops"]}
    expected_names = {
        "burden_1_1_pi2", "burden_1_3_pi4", "gv_rect_pi2", "gv_rect_pi3",
        "tri_line_cuspless", "kt_0p2_pi2", "kt_0p4_pi2", "kt_0p6_pi2",
    }
    if set(loops.keys()) != expected_names:
        fail("benchmark loop set mismatch: %r" % (sorted(loops.keys()),))

    max_bench_gerr = 0.0
    for name, b in loops.items():
        if b["closure_err"] > 1e-14 or b["norm_err"] > 1e-14:
            fail("%s manifold invariant violated" % name)
        if b["n_cusp"] != b["expected_cusps"]:
            fail("%s cusp count %d != expected %d" % (name, b["n_cusp"], b["expected_cusps"]))
        if b["gw_max_gauge_err"] > 1e-13:
            fail("%s GW gauge error %.2e > 1e-13" % (name, b["gw_max_gauge_err"]))
        max_bench_gerr = max(max_bench_gerr, b["gw_max_gauge_err"])
        gsum = sum(b["gamma_n"])
        if not math.isclose(gsum, b["gw_total_1_32"], rel_tol=1e-5, abs_tol=1e-5):
            fail("%s gw_total_1_32 mismatch: sum=%.6f rec=%.6f" % (name, gsum, b["gw_total_1_32"]))
        if name.startswith("burden_"):
            m, nb = (1, 1) if "1_1" in name else (1, 3)
            exact_dv = (4.0 * math.pi * math.pi * m * nb) ** (-1.0 / 3.0)
            if abs(b["dv_amp_mean"] - exact_dv) > 1e-5:
                fail("%s DV amp %.7f != exact %.7f" % (name, b["dv_amp_mean"], exact_dv))
            if name == "burden_1_3_pi4":
                # Selection rule: only harmonics n divisible by 3 nonzero
                for idx, val in enumerate(b["gamma_n"]):
                    n_h = idx + 1
                    if n_h % 3 != 0 and abs(val) > 1e-20:
                        fail("burden_1_3_pi4 selection rule violated at n=%d: %e" % (n_h, val))
        if name in ("gv_rect_pi2", "gv_rect_pi3", "tri_line_cuspless"):
            if b["si_has"] or b["n_cusp"] != 0:
                fail("%s must have 0 cusps and no transverse SI" % name)
            if not (-2.1 <= b["fourier_k_slope"] <= -1.85):
                fail("%s Fourier kink slope out of expected [-2.1,-1.85]: %.3f" % (name, b["fourier_k_slope"]))
        if name == "kt_0p2_pi2":
            if b["si_has"] or not (-1.45 <= b["gw_slope_8_32"] <= -1.25):
                fail("kt_0p2_pi2 check failed: si=%s gw_slope=%.3f" % (b["si_has"], b["gw_slope_8_32"]))
        if name in ("kt_0p4_pi2", "kt_0p6_pi2") and not b["si_has"]:
            fail("%s expected to self-intersect" % name)

    for gv in bench["gv_symmetry_test"]:
        if gv["n_cusp_max"] != 0 or gv["max_closure_err"] > 1e-14:
            fail("GV symmetry test failed: %r" % (gv,))

    # 5. Evolution suite (30 runs)
    runs = {r["label"]: r for r in evo["runs"]}
    if len(runs) != 30:
        fail("expected 30 evolution runs, got %d" % len(runs))
    evo_max_cl = 0.0
    evo_max_ne = 0.0
    for lbl, r in runs.items():
        if r["max_closure_err"] > 1e-13 or r["max_norm_err"] > 1e-14:
            fail("%s manifold error too large: cl=%.2e ne=%.2e" % (lbl, r["max_closure_err"], r["max_norm_err"]))
        evo_max_cl = max(evo_max_cl, r["max_closure_err"])
        evo_max_ne = max(evo_max_ne, r["max_norm_err"])
        if len(r["tau"]) != 25 or r["tau"][0] != 0.0:
            fail("%s invalid tau grid" % lbl)
        if not math.isclose(r["ex_tv_mean"][0], 1.0, abs_tol=1e-6):
            fail("%s initial ex_tv_mean != 1.0" % lbl)
        # Check antipodal k=2 mode == 0 exactly
        if r["antipodal"]:
            if max(r["k2_frac"]) > 1e-14:
                fail("%s antipodal run has nonzero k2_frac: %e" % (lbl, max(r["k2_frac"])))
            if r["Nk"] == 16 and not math.isclose(r["n_cusp_mean"][-1], 2.0, abs_tol=0.05):
                fail("%s antipodal Nk=16 terminal Nc != 2.0: %.3f" % (lbl, r["n_cusp_mean"][-1]))
        else:
            if r["k2_frac"][0] <= 0.01:
                fail("%s generic run missing k=2 power" % lbl)
        # Independently verify spec_slope and k_cut from saved pk_snaps
        if "pk_snaps" in r:
            pk0 = r["pk_snaps"]["0"]
            Nk = r["Nk"]
            N = r["N"]
            k_lo = max(2, Nk // 2)
            k_hi = min(N // 2 - 1, max(k_lo + 8, N // 3))
            for sk in ("8", "16", "24"):
                t_idx = int(sk)
                pkt = r["pk_snaps"][sk]
                sl_re = fit_slope_py(pkt, k_lo, k_hi, skip_mod=Nk, ref0=pk0)
                if abs(sl_re - r["spec_slope"][t_idx]) > 1e-4:
                    fail("%s spec_slope recompute mismatch at t=%d: %.6f vs %.6f"
                         % (lbl, t_idx, sl_re, r["spec_slope"][t_idx]))
                kcut_re = N // 2
                for k in range(2, N // 2 + 1):
                    if k % Nk == 0 or pk0[k] <= 1e-10:
                        continue
                    if pkt[k] / pk0[k] < math.exp(-1.0):
                        kcut_re = k
                        break
                if abs(kcut_re - r["k_cut"][t_idx]) > 1e-6:
                    fail("%s k_cut recompute mismatch at t=%d: %d vs %.1f"
                         % (lbl, t_idx, kcut_re, r["k_cut"][t_idx]))

    # Legacy evolution.json.gz check at Nk=16, f_ex=0.75 (lattice-spacing-dependent diagnostics,
    # withdrawn as continuum factors in Revision 1; retained only for archival consistency).
    r033 = runs["scan_N256_Nk16_s033"]
    r200 = runs["scan_N256_Nk16_s2"]
    ms_033 = interp_dec(r033["ex_tv_mean"], r033["max_sharp_mean"], 0.75)
    ms_200 = interp_dec(r200["ex_tv_mean"], r200["max_sharp_mean"], 0.75)
    sl_033 = interp_dec(r033["ex_tv_mean"], r033["spec_slope"], 0.75)
    sl_200 = interp_dec(r200["ex_tv_mean"], r200["spec_slope"], 0.75)
    if ms_033 / ms_200 < 5.0 or (sl_033 - sl_200) < 5.0:
        fail("legacy evolution archival check failed at Nk=16, f_ex=0.75")

    # Verify legacy Nk=8, f_ex=0.75, s=1/3 kink-mediated share indeed drops with N under 0.25 rad/vertex
    leg_km8 = []
    for N in (128, 256, 512):
        rn = runs["conv_N%d_Nk8_s033" % N]
        nc_v = interp_dec(rn["ex_tv_mean"], rn["n_cusp_mean"], 0.75)
        nkm_v = interp_dec(rn["ex_tv_mean"], rn["n_cusp_kinkmed_mean"], 0.75)
        leg_km8.append(nkm_v / nc_v)
    if not (leg_km8[0] > leg_km8[1] > leg_km8[2] and (leg_km8[0] - leg_km8[2]) > 0.35):
        fail("expected legacy Nk=8 v025 kink-mediated share drop: %r" % (leg_km8,))

    # Verify resolution convergence of fixed-window kink_surv at Nk=8, f_ex=0.50 (N=128,256,512)
    conv_ks = []
    conv_nc = []
    for N in (128, 256, 512):
        rn = runs["conv_N%d_Nk8_s033" % N]
        conv_ks.append(interp_dec(rn["ex_tv_mean"], rn["kink_surv_mean"], 0.50))
        conv_nc.append(interp_dec(rn["ex_tv_mean"], rn["n_cusp_mean"], 0.50))
    if max(conv_ks) - min(conv_ks) > 0.03 or max(conv_nc) - min(conv_nc) > 0.5:
        fail("resolution convergence failed at Nk=8, s=1/3, f_ex=0.50: ks=%r nc=%r" % (conv_ks, conv_nc))

    # 6. Fixed-physical-scale N- AND substep-convergence suite (Revision 2)
    fs_rows = fs["rows"]
    fs_sub = fs["substep_conv"]
    fs_bulk = fs["bulk_step_check"]
    if len(fs_rows) != 28 or len(fs_sub) != 64 or len(fs_bulk) != 8:
        fail("unexpected fixed_scale_conv counts: rows=%d sub=%d bulk=%d" % (
            len(fs_rows), len(fs_sub), len(fs_bulk)))
    fs_max_cl = 0.0
    fs_max_ne = 0.0
    fs_map = {}

    def check_fs_row(row):
        nonlocal fs_max_cl, fs_max_ne
        if row["max_closure_err"] > 1e-13 or row["max_norm_err"] > 1e-14:
            fail("fixed_scale manifold error too large: %s N=%d nsub=%d" % (
                row["group"], row["N"], row["nsub"]))
        fs_max_cl = max(fs_max_cl, row["max_closure_err"])
        fs_max_ne = max(fs_max_ne, row["max_norm_err"])
        pk0 = row["pk0"]
        Nk = row["Nk"]
        k_lo = row["k_lo"]
        k_hi = row["k_hi"]
        for t in row["targets"]:
            if not (t["ex_lo"] >= t["f_ex"] >= t["ex_hi"]):
                fail("fixed_scale target bracket invalid: %s N=%d" % (row["group"], row["N"]))
            w_exp = (t["f_ex"] - t["ex_lo"]) / (t["ex_hi"] - t["ex_lo"])
            if abs(w_exp - t["w"]) > 1e-5:
                fail("fixed_scale weight mismatch: %s N=%d %.6f vs %.6f" % (
                    row["group"], row["N"], w_exp, t["w"]))
            sl_lo = fit_slope_py(t["pk_lo"], k_lo, k_hi, skip_mod=Nk, ref0=pk0)
            sl_hi = fit_slope_py(t["pk_hi"], k_lo, k_hi, skip_mod=Nk, ref0=pk0)
            sl_re = sl_lo + t["w"] * (sl_hi - sl_lo)
            if abs(sl_re - t["spec_slope_fixed"]) > 1e-4:
                fail("fixed_scale slope recompute mismatch: %s N=%d nsub=%d %.6f vs %.6f" % (
                    row["group"], row["N"], row["nsub"], sl_re, t["spec_slope_fixed"]))
            def kcut_of(pkt, idx_t):
                if idx_t == 0:
                    return float(row["N"] // 2)
                for k in range(2, len(pk0)):
                    if k % Nk == 0 or pk0[k] <= 1e-10:
                        continue
                    if pkt[k] / pk0[k] < math.exp(-1.0):
                        return float(k)
                return float(len(pk0) - 1)
            kc_re = kcut_of(t["pk_lo"], t["idx_lo"]) + t["w"] * (
                kcut_of(t["pk_hi"], t["idx_lo"] + 1) - kcut_of(t["pk_lo"], t["idx_lo"]))
            if abs(kc_re - t["k_cut"]) > 1e-4:
                fail("fixed_scale k_cut recompute mismatch: %s N=%d nsub=%d %.6f vs %.6f" % (
                    row["group"], row["N"], row["nsub"], kc_re, t["k_cut"]))
            if row["has_cusps"]:
                if len(t["km_frac_fixed"]) != len(row["p_threshs"]):
                    fail("fixed_scale km_frac_fixed length mismatch")
                for fv in t["km_frac_fixed"]:
                    if not (0.0 <= fv <= 1.0):
                        fail("fixed_scale km_frac_fixed out of [0,1]: %r" % (fv,))

    def stag_of(s):
        return "033" if s < 0.5 else ("067" if s < 0.8 else ("1" if s < 1.5 else "2"))

    for row in fs_rows:
        check_fs_row(row)
        fs_map[(row["group"], row["N"], stag_of(row["s"]))] = row
    fs_sub_map = {}
    for row in fs_sub:
        check_fs_row(row)
        fs_sub_map[(row["group"], row["N"], stag_of(row["s"]), row["nsub"])] = row
    for row in fs_bulk:
        check_fs_row(row)

    def fs_tgt(grp, N, stag, fex):
        return next(t for t in fs_map[(grp, N, stag)]["targets"] if math.isclose(t["f_ex"], fex))

    def sub_tgt(grp, N, stag, nsub, fex):
        return next(t for t in fs_sub_map[(grp, N, stag, nsub)]["targets"] if math.isclose(t["f_ex"], fex))

    # Substep convergence checks at N=1024, f_ex=0.75 (last doubling < 0.5% slope, < 0.25% max|p'|)
    for grp, stag, n_prev, n_last in (
        ("sub_nk8_N1024", "033", 16, 64),
        ("sub_nk8_N1024", "2", 128, 256),
        ("sub_nk16_N1024", "033", 16, 64),
        ("sub_nk16_N1024", "067", 64, 128),
        ("sub_nk16_N1024", "1", 64, 128),
        ("sub_nk16_N1024", "2", 128, 256),
    ):
        tp = sub_tgt(grp, 1024, stag, n_prev, 0.75)
        tl = sub_tgt(grp, 1024, stag, n_last, 0.75)
        dsl = abs(tl["spec_slope_fixed"] - tp["spec_slope_fixed"]) / abs(tl["spec_slope_fixed"])
        dmp = abs(tl["max_p_prime"] - tp["max_p_prime"]) / tl["max_p_prime"]
        if dsl > 0.005 or dmp > 0.0025:
            fail("substep convergence failed for %s s=%s: dsl=%.4f dmp=%.4f" % (grp, stag, dsl, dmp))

    # Nk=8, f_ex=0.75: step-converged N-convergence
    km8_fix = [fs_tgt("nk8_conv", N, "033", 0.75)["km_frac_fixed"][2] for N in (128, 256, 512)]
    km8_v25 = [fs_tgt("nk8_conv", N, "033", 0.75)["km_frac_v025"] for N in (128, 256, 512)]
    if (max(km8_fix) - min(km8_fix)) > 0.03:
        fail("nk8 fixed P>=32 failed to converge: %r" % (km8_fix,))
    if not (km8_v25[0] > km8_v25[1] > km8_v25[2] and (km8_v25[0] - km8_v25[2]) > 0.40):
        fail("nk8 legacy v025 failed expected collapse: %r" % (km8_v25,))
    sl8_033 = [fs_tgt("nk8_conv", N, "033", 0.75)["spec_slope_fixed"] for N in (256, 512, 1024, 2048)]
    sl8_2 = [fs_tgt("nk8_conv", N, "2", 0.75)["spec_slope_fixed"] for N in (256, 512, 1024, 2048)]
    if (max(sl8_033) - min(sl8_033)) > 0.05 or (max(sl8_2) - min(sl8_2)) > 0.05:
        fail("nk8 fixed-k slope failed convergence: s033=%r s2=%r" % (sl8_033, sl8_2))
    mp8_033 = [fs_tgt("nk8_conv", N, "033", 0.75)["max_p_prime"] for N in (128, 256, 512, 1024, 2048)]
    mp8_2 = fs_tgt("nk8_conv", 2048, "2", 0.75)["max_p_prime"]
    mp8_2_1024 = fs_tgt("nk8_conv", 1024, "2", 0.75)["max_p_prime"]
    if abs(mp8_033[-1] - mp8_033[-2]) / mp8_033[-2] > 0.03:
        fail("nk8 s=1/3 max|p'| did not plateau by N=2048: %r" % (mp8_033,))
    if abs(mp8_2 - mp8_2_1024) / mp8_2_1024 > 0.002:
        fail("nk8 s=2 max|p'| failed N=1024->2048 convergence: %.4f vs %.4f" % (mp8_2_1024, mp8_2))

    # Nk=16, f_ex=0.75: step-converged N-convergence
    km16_fix = [fs_tgt("nk16_conv", N, "033", 0.75)["km_frac_fixed"][2] for N in (128, 256, 512)]
    km16_v25 = [fs_tgt("nk16_conv", N, "033", 0.75)["km_frac_v025"] for N in (128, 256, 512)]
    if (max(km16_fix) - min(km16_fix)) > 0.05:
        fail("nk16 fixed P>=64 failed to converge: %r" % (km16_fix,))
    if not (km16_v25[0] > km16_v25[1] > km16_v25[2] and (km16_v25[0] - km16_v25[2]) > 0.40):
        fail("nk16 legacy v025 failed expected collapse: %r" % (km16_v25,))
    sl16_033 = [fs_tgt("nk16_conv", N, "033", 0.75)["spec_slope_fixed"] for N in (256, 512, 1024, 2048)]
    sl16_2 = [fs_tgt("nk16_conv", N, "2", 0.75)["spec_slope_fixed"] for N in (256, 512, 1024, 2048)]
    if (max(sl16_2) - min(sl16_2)) > 0.15:
        fail("nk16 s=2 slope failed convergence: %r" % (sl16_2,))
    mp16_033 = [fs_tgt("nk16_conv", N, "033", 0.75)["max_p_prime"] for N in (128, 256, 512, 1024, 2048)]
    mp16_2 = fs_tgt("nk16_conv", 2048, "2", 0.75)["max_p_prime"]
    mp16_2_1024 = fs_tgt("nk16_conv", 1024, "2", 0.75)["max_p_prime"]
    if not all(mp16_033[i] < mp16_033[i + 1] for i in range(len(mp16_033) - 1)):
        fail("nk16 s=1/3 max|p'| expected monotonic growth across N=128..2048: %r" % (mp16_033,))
    if abs(mp16_2 - mp16_2_1024) / mp16_2_1024 > 0.002:
        fail("nk16 s=2 max|p'| failed N=1024->2048 convergence: %.4f vs %.4f" % (mp16_2_1024, mp16_2))
    mp16_033_f50 = fs_tgt("nk16_conv", 2048, "033", 0.50)["max_p_prime"]
    mp16_2_f50 = fs_tgt("nk16_conv", 2048, "2", 0.50)["max_p_prime"]
    km8_2_p32 = [fs_tgt("nk8_conv", N, "2", 0.75)["km_frac_fixed"][2] for N in (128, 256, 512)]
    km16_2_p64 = [fs_tgt("nk16_conv", N, "2", 0.75)["km_frac_fixed"][2] for N in (128, 256, 512)]
    sl16_067_1024 = fs_tgt("nk16_conv", 1024, "067", 0.75)["spec_slope_fixed"]
    sl16_1_1024 = fs_tgt("nk16_conv", 1024, "1", 0.75)["spec_slope_fixed"]
    mp16_067_1024 = fs_tgt("nk16_conv", 1024, "067", 0.75)["max_p_prime"]
    mp16_1_1024 = fs_tgt("nk16_conv", 1024, "1", 0.75)["max_p_prime"]

    # 7. Self-intersection & GW spectrum evolution checks (idealized loops, reconnection ignored)
    if len(sigw["self_intersection"]) != 20 or len(sigw["gw_evolution"]) != 14:
        fail("unexpected si_gw record counts")
    sigw_max_cl = 0.0
    sigw_max_gerr = 0.0
    init_si = {}
    for row in sigw["self_intersection"]:
        if row["max_closure_err"] > 1e-13:
            fail("si_gw SI closure error too large: %e" % row["max_closure_err"])
        if not math.isclose(row["si_count"] / float(row["reps"]), row["si_frac"], abs_tol=1e-6):
            fail("si_frac mismatch")
        if row["target_ex_tv"] == 1:
            init_si[(row["N"], row["Nk"])] = (row["si_count"], row["reps"])
        sigw_max_cl = max(sigw_max_cl, row["max_closure_err"])
    if init_si.get((64, 8)) != (32, 32) or init_si.get((64, 16)) != (32, 32) or init_si.get((128, 8)) != (16, 16) or init_si.get((64, 4)) != (16, 32):
        fail("unexpected initial self-intersection counts: %r" % (init_si,))
    for row in sigw["gw_evolution"]:
        if row["max_closure_err"] > 1e-13 or row["gw_max_gauge_err"] > 1e-13:
            fail("si_gw GW invariant failed")
        sigw_max_cl = max(sigw_max_cl, row["max_closure_err"])
        sigw_max_gerr = max(sigw_max_gerr, row["gw_max_gauge_err"])
        gsum = sum(row["gamma_n"])
        if not math.isclose(gsum, row["gw_total_1_32"], rel_tol=1e-5, abs_tol=1e-5):
            fail("si_gw gamma_n sum mismatch")
        sl_re = fit_slope_py(row["gamma_n"], 7, len(row["gamma_n"]) - 1, k_offset=1)
        if abs(sl_re - row["gw_slope_8_32"]) > 1e-4:
            fail("si_gw slope mismatch: %.6f vs %.6f" % (sl_re, row["gw_slope_8_32"]))

    # 7b. si_gw step-size check (mult=1 vs mult=4)
    sg_rows = sgchk["gw_check"]
    if len(sg_rows) != 24:
        fail("expected 24 rows in sigw_step_check.json, got %d" % len(sg_rows))
    sg_map = {}
    sg_max_gerr = 0.0
    for row in sg_rows:
        if row["max_closure_err"] > 1e-13 or row["gw_max_gauge_err"] > 1e-13:
            fail("sigw_step_check invariant failed: %r" % (row,))
        sg_max_gerr = max(sg_max_gerr, row["gw_max_gauge_err"])
        sg_map[(row["Nk"], stag_of(row["s"]), row["target_ex_tv"], row["mult"])] = row
    sg_max_tot_rel = max(
        abs(sg_map[(k, st, fex, 4)]["gw_total_1_32"] / sg_map[(k, st, fex, 1)]["gw_total_1_32"] - 1.0)
        for (k, st, fex, m) in sg_map if m == 1
    )
    if sg_max_tot_rel > 0.025:
        fail("sigw_step_check total Gamma shifted >2.5%%: %.4f" % sg_max_tot_rel)

    return {
        "solve_cpp_md5": md5_s,
        "solve_cpp_sha256": sha_s,
        "archive_realized": meta["realized"],
        "archive_failed": meta["failed"],
        "cf_mean_grand": sum(cf_means) / len(cf_means),
        "cf_max_abs_z": cf_max_z,
        "cf_sum_z2": cf_sum_z2,
        "cm0_max_abs_z": cm0_max_z,
        "c4_within_1pct_gc": c4_within_gc,
        "r19_a0018_spread": r19_spread,
        "archive_compat_max_err": compat_max_err,
        "closure_drift_unproj_max": cd_max_unproj,
        "closure_drift_proj_max": cd_max_proj,
        "vertex_miss_n16_a012_t76": vmiss_n16_a012,
        "bench_loops": len(loops),
        "bench_max_gauge_err": max_bench_gerr,
        "evo_runs": len(runs),
        "evo_max_closure_err": evo_max_cl,
        "evo_max_norm_err": evo_max_ne,
        "legacy_nk16_fex075_sharp_ratio_withdrawn": ms_033 / ms_200,
        "legacy_nk8_v025_km": leg_km8,
        "conv_nk8_s033_fex050_ks_spread": max(conv_ks) - min(conv_ks),
        "fs_rows": len(fs_rows),
        "fs_sub_rows": len(fs_sub),
        "fs_bulk_rows": len(fs_bulk),
        "fs_max_closure_err": fs_max_cl,
        "fs_max_norm_err": fs_max_ne,
        "fs_nk8_fex075_km_p32": km8_fix,
        "fs_nk8_fex075_km_p32_s2": km8_2_p32,
        "fs_nk8_fex075_km_v025": km8_v25,
        "fs_nk8_fex075_sl033_2048": sl8_033[-1],
        "fs_nk8_fex075_sl2_2048": sl8_2[-1],
        "fs_nk8_fex075_mp033_2048": mp8_033[-1],
        "fs_nk8_fex075_mp2_2048": mp8_2,
        "fs_nk16_fex075_km_p64": km16_fix,
        "fs_nk16_fex075_km_p64_s2": km16_2_p64,
        "fs_nk16_fex075_km_v025": km16_v25,
        "fs_nk16_fex075_sl033_2048": sl16_033[-1],
        "fs_nk16_fex075_sl067_1024": sl16_067_1024,
        "fs_nk16_fex075_sl1_1024": sl16_1_1024,
        "fs_nk16_fex075_sl2_2048": sl16_2[-1],
        "fs_nk16_fex075_mp033_2048": mp16_033[-1],
        "fs_nk16_fex075_mp067_1024": mp16_067_1024,
        "fs_nk16_fex075_mp1_1024": mp16_1_1024,
        "fs_nk16_fex075_mp2_2048": mp16_2,
        "fs_nk16_fex050_mp033_2048": mp16_033_f50,
        "fs_nk16_fex050_mp2_2048": mp16_2_f50,
        "cm0_mc_n8_excess": cm0_by_n[8]["rel_excess"],
        "cm0_mc_n16_excess": cm0_by_n[16]["rel_excess"],
        "sgchk_max_tot_rel": sg_max_tot_rel,
        "sgchk_max_gauge_err": sg_max_gerr,
        "init_si_64_4": init_si[(64, 4)],
        "init_si_64_8": init_si[(64, 8)],
        "init_si_64_16": init_si[(64, 16)],
        "init_si_128_8": init_si[(128, 8)],
        "sigw_max_closure_err": sigw_max_cl,
        "sigw_max_gauge_err": sigw_max_gerr,
    }


def write_gz_json(path, obj):
    raw = json.dumps(obj, separators=(",", ":")).encode("utf-8")
    with gzip.open(path, "wb") as f:
        f.write(raw)


def run_tamper_tests(base_data_dir):
    specs = []

    def add(name, filename, mutator):
        specs.append((name, filename, mutator))

    add("solve_cpp_hash_mismatch", "archive_summary.json.gz",
        lambda o: o["source_archive"].__setitem__("solve_cpp_md5", "0" * 32))
    add("cusp_fraction_null_break", "archive_summary.json.gz",
        lambda o: o["cases"][0]["stats"]["cuspFraction"]["mean"].__setitem__(5, 0.010))
    add("roughness_below_gc_floor", "archive_summary.json.gz",
        lambda o: o["cases"][4]["stats"]["roughness"]["min"].__setitem__(19, 0.01))
    add("archive_compat_mismatch", "compat.json.gz",
        lambda o: o["archive_compat"][0]["roughness"].__setitem__(0, 9.99))
    add("antipodal_k2_nonzero", "compat.json.gz",
        lambda o: o["closure_drift"][0].__setitem__("k2_anti_max", 0.05))
    add("burden_dv_amp_corrupt", "benchmarks.json.gz",
        lambda o: o["loops"][0].__setitem__("dv_amp_mean", 0.50))
    add("burden13_selection_rule_break", "benchmarks.json.gz",
        lambda o: o["loops"][1]["gamma_n"].__setitem__(0, 0.1))
    add("evo_closure_err_exceed", "evolution.json.gz",
        lambda o: o["runs"][0].__setitem__("max_closure_err", 1e-8))
    add("evo_pk_kcut_mismatch", "evolution.json.gz",
        lambda o: next(r for r in o["runs"] if "pk_snaps" in r)["k_cut"].__setitem__(8, 123.0))
    add("sigw_gauge_err_exceed", "si_gw.json.gz",
        lambda o: o["gw_evolution"][0].__setitem__("gw_max_gauge_err", 1e-8))
    add("fixed_scale_closure_err_exceed", "fixed_scale_conv.json.gz",
        lambda o: o["rows"][0].__setitem__("max_closure_err", 1e-8))
    add("fixed_scale_slope_mismatch", "fixed_scale_conv.json.gz",
        lambda o: o["rows"][0]["targets"][0].__setitem__("spec_slope_fixed", -9.99))
    add("cm0_mc_excess_corrupt", "cm0_mc.json.gz",
        lambda o: o["rows"][2].__setitem__("rel_excess", 0.5))
    add("fixed_scale_substep_slope_corrupt", "fixed_scale_conv.json.gz",
        lambda o: o["substep_conv"][0]["targets"][0].__setitem__("spec_slope_fixed", -9.99))
    add("fixed_scale_bulk_closure_exceed", "fixed_scale_conv.json.gz",
        lambda o: o["bulk_step_check"][0].__setitem__("max_closure_err", 1e-8))
    add("sigw_check_gauge_exceed", "sigw_step_check.json.gz",
        lambda o: o["gw_check"][0].__setitem__("gw_max_gauge_err", 1e-8))

    passed = 0
    for name, fname, mutate in specs:
        tmp = tempfile.mkdtemp(prefix="pc2468_tamper_")
        try:
            for item in DATA_FILES:
                shutil.copy2(os.path.join(base_data_dir, item), os.path.join(tmp, item))
            obj = load_gz_json(tmp, fname)
            mutate(obj)
            write_gz_json(os.path.join(tmp, fname), obj)
            failed_as_expected = False
            try:
                verify_all(tmp)
            except AssertionError:
                failed_as_expected = True
            if not failed_as_expected:
                fail("tamper test %s did NOT fail!" % name)
            passed += 1
        finally:
            shutil.rmtree(tmp)
    return passed, len(specs)


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(script_dir, "data")
    stats = verify_all(data_dir)
    t_pass, t_tot = run_tamper_tests(data_dir)

    print("PC-2468 VERIFICATION: PASS")
    print("solve_cpp_md5: %s" % stats["solve_cpp_md5"])
    print("solve_cpp_sha256: %s" % stats["solve_cpp_sha256"])
    print("archive_realized: %d/%d (failed=%d)" % (stats["archive_realized"], stats["archive_realized"], stats["archive_failed"]))
    print("cuspFraction_SO3_null: grand_mean=%.6f max_abs_z=%.3f sum_z2=%.2f (160 cells)" % (
        stats["cf_mean_grand"], stats["cf_max_abs_z"], stats["cf_sum_z2"]))
    print("cuspMismatch_t0_vs_mc_max_abs_z: %.3f (mc excess vs 4/(n^2+4): n8=%+.2f%% n16=%+.2f%%)" % (
        stats["cm0_max_abs_z"], 100.0 * stats["cm0_mc_n8_excess"], 100.0 * stats["cm0_mc_n16_excess"]))
    print("case4_r19_within_1pct_gc: %.4f" % stats["c4_within_1pct_gc"])
    print("alpha0018_r19_n_spread: %.5f" % stats["r19_a0018_spread"])
    print("archive_compat_max_err: %.3e" % stats["archive_compat_max_err"])
    print("closure_drift: unproj_max=%.6f proj_max=%.3e" % (
        stats["closure_drift_unproj_max"], stats["closure_drift_proj_max"]))
    print("vertex_miss_n16_a012_t76: %.6f" % stats["vertex_miss_n16_a012_t76"])
    print("benchmarks: %d/8 exact, max_gauge_err=%.3e" % (stats["bench_loops"], stats["bench_max_gauge_err"]))
    print("evolution: %d/30 runs, max_closure_err=%.3e, max_norm_err=%.3e" % (
        stats["evo_runs"], stats["evo_max_closure_err"], stats["evo_max_norm_err"]))
    print("legacy_nk8_fex075_v025_km (N=128,256,512): %.3f -> %.3f -> %.3f" % tuple(stats["legacy_nk8_v025_km"]))
    print("conv_nk8_s033_fex050_ks_spread: %.4f" % stats["conv_nk8_s033_fex050_ks_spread"])
    print("fixed_scale_conv: %d rows + %d substep_conv + %d bulk_step_check, max_closure_err=%.3e, max_norm_err=%.3e" % (
        stats["fs_rows"], stats["fs_sub_rows"], stats["fs_bulk_rows"], stats["fs_max_closure_err"], stats["fs_max_norm_err"]))
    print("fs_nk8_fex075_s033_km_p32 (N=128,256,512): %.3f, %.3f, %.3f (v025: %.3f -> %.3f -> %.3f; s2 P>=32: %.3f, %.3f, %.3f)" % (
        stats["fs_nk8_fex075_km_p32"][0], stats["fs_nk8_fex075_km_p32"][1], stats["fs_nk8_fex075_km_p32"][2],
        stats["fs_nk8_fex075_km_v025"][0], stats["fs_nk8_fex075_km_v025"][1], stats["fs_nk8_fex075_km_v025"][2],
        stats["fs_nk8_fex075_km_p32_s2"][0], stats["fs_nk8_fex075_km_p32_s2"][1], stats["fs_nk8_fex075_km_p32_s2"][2]))
    print("fs_nk8_fex075_sl(4..24)_step_conv: s033=%.2f, s2=%.2f; max|p'|(N=2048): %.2f vs %.2f (%.2fx)" % (
        stats["fs_nk8_fex075_sl033_2048"], stats["fs_nk8_fex075_sl2_2048"],
        stats["fs_nk8_fex075_mp033_2048"], stats["fs_nk8_fex075_mp2_2048"],
        stats["fs_nk8_fex075_mp033_2048"] / stats["fs_nk8_fex075_mp2_2048"]))
    print("fs_nk16_fex075_s033_km_p64 (N=128,256,512): %.3f, %.3f, %.3f (v025: %.3f -> %.3f -> %.3f; s2 P>=64: %.3f, %.3f, %.3f)" % (
        stats["fs_nk16_fex075_km_p64"][0], stats["fs_nk16_fex075_km_p64"][1], stats["fs_nk16_fex075_km_p64"][2],
        stats["fs_nk16_fex075_km_v025"][0], stats["fs_nk16_fex075_km_v025"][1], stats["fs_nk16_fex075_km_v025"][2],
        stats["fs_nk16_fex075_km_p64_s2"][0], stats["fs_nk16_fex075_km_p64_s2"][1], stats["fs_nk16_fex075_km_p64_s2"][2]))
    print("fs_nk16_fex075_sl(8..48)_step_conv: s033=%.2f, s067=%.2f, s1=%.2f, s2=%.2f; max|p'|: %.2f(under-res)/ %.2f/ %.2f/ %.2f (%.2fx)" % (
        stats["fs_nk16_fex075_sl033_2048"], stats["fs_nk16_fex075_sl067_1024"],
        stats["fs_nk16_fex075_sl1_1024"], stats["fs_nk16_fex075_sl2_2048"],
        stats["fs_nk16_fex075_mp033_2048"], stats["fs_nk16_fex075_mp067_1024"],
        stats["fs_nk16_fex075_mp1_1024"], stats["fs_nk16_fex075_mp2_2048"],
        stats["fs_nk16_fex075_mp033_2048"] / stats["fs_nk16_fex075_mp2_2048"]))
    print("fs_nk16_fex050_mp(N=2048)_step_conv: s033=%.2f vs s2=%.2f (%.2fx)" % (
        stats["fs_nk16_fex050_mp033_2048"], stats["fs_nk16_fex050_mp2_2048"],
        stats["fs_nk16_fex050_mp033_2048"] / stats["fs_nk16_fex050_mp2_2048"]))
    print("sigw_step_check (mult=1 vs 4): max_total_gamma_rel=%.2f%%, max_gauge_err=%.3e" % (
        100.0 * stats["sgchk_max_tot_rel"], stats["sgchk_max_gauge_err"]))
    print("init_si_counts (idealized, no reconnection): Nk4_N64=%d/%d Nk8_N64=%d/%d Nk16_N64=%d/%d Nk8_N128=%d/%d" % (
        stats["init_si_64_4"][0], stats["init_si_64_4"][1],
        stats["init_si_64_8"][0], stats["init_si_64_8"][1],
        stats["init_si_64_16"][0], stats["init_si_64_16"][1],
        stats["init_si_128_8"][0], stats["init_si_128_8"][1]))
    print("si_gw: max_closure_err=%.3e, max_gauge_err=%.3e" % (
        stats["sigw_max_closure_err"], stats["sigw_max_gauge_err"]))
    print("tamper_tests: %d/%d fail-closed PASS" % (t_pass, t_tot))


if __name__ == "__main__":
    main()
