#!/usr/bin/env python3
"""Pure-stdlib verifier and 15/15 fail-closed tamper suite for PC-004227."""

import copy
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

B0 = 0.12
DX = 0.125
DT = 0.04
NX = 128
NY = 64
MI_ME = 25
ME = 1.0 / MI_ME
AMP = 0.12 * B0
KX = 2.0 * math.pi / (NX * DX)
KY = 2.0 * math.pi / (NY * DX)
EB0_ANALYTIC = 0.5 * B0 * B0 + 1.5 * AMP * AMP
EB_WAVE_ANALYTIC = 1.5 * AMP * AMP
EE_UNPROJ_ANALYTIC = 0.5 * B0 * B0 * 3.0 * AMP * AMP
HELMHOLTZ_RET = sum(1.0 / (1.0 + (l * KY / KX) ** 2) for l in (1, 2, 3)) / 3.0
EE0_ANALYTIC = EE_UNPROJ_ANALYTIC * HELMHOLTZ_RET
CURL_B_SQ = sum(((l * KY) ** 2 + KX ** 2) * AMP ** 2 for l in (1, 2, 3))
STEP1_PRED_J0 = -0.5 * CURL_B_SQ * DT * DT
JE_KE_CURLB = 0.5 * ME * CURL_B_SQ
EXPECTED_SOLVE_MD5 = "09cf10e29988011193c770e57b33f8a9"
EXPECTED_SOLVE_FIXED_SHA256 = "3a198096de979251cfe79d36657bd6f37ede09b19997cee6dd8e1fb74bb249a4"
IMBS = (0.0, 0.4, 0.7, 0.9)
BETAS = (0.05, 0.20)


def ms(xs: List[float]) -> Tuple[float, float]:
    n = len(xs)
    m = sum(xs) / n
    v = sum((x - m) ** 2 for x in xs) / (n - 1) if n > 1 else 0.0
    return m, math.sqrt(v / n)


def ols_slope(ts: List[float], ys: List[float]) -> float:
    mt = sum(ts) / len(ts)
    my = sum(ys) / len(ys)
    return sum((t - mt) * (y - my) for t, y in zip(ts, ys)) / sum(
        (t - mt) ** 2 for t in ts
    )


def k19(beta_i: float, tau: float) -> float:
    return 35.0 / (1.0 + (beta_i / 15.0) ** (-1.4) * math.exp(-0.1 / tau))


def verify_data_manifest(manifest: dict, data_dir: Path) -> Tuple[str, str]:
    assert manifest.get("schema") == "pc-data-manifest-v1", "bad data manifest schema"
    assert manifest.get("problem_id") == "PC-004227", "bad data manifest problem_id"
    files = manifest["files"]
    expected = {
        "problem.json.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
        "solve.cpp.gz",
        "solve_fixed.cpp.gz",
    }
    assert set(files.keys()) == expected, f"unexpected data files: {set(files.keys())}"
    tot_gz = tot_raw = 0
    solve_md5 = ""
    solve_fixed_sha = ""
    for name in sorted(expected):
        meta = files[name]
        p = data_dir / name
        assert p.is_file(), f"missing {name}"
        gb = p.read_bytes()
        assert len(gb) == meta["gz_bytes"], f"gz_bytes mismatch for {name}"
        assert hashlib.sha256(gb).hexdigest() == meta["gz_sha256"], (
            f"gz_sha256 mismatch for {name}"
        )
        rb = gzip.decompress(gb)
        assert len(rb) == meta["raw_bytes"], f"raw_bytes mismatch for {name}"
        rsha = hashlib.sha256(rb).hexdigest()
        assert rsha == meta["raw_sha256"], f"raw_sha256 mismatch for {name}"
        tot_gz += len(gb)
        tot_raw += len(rb)
        if name == "solve.cpp.gz":
            solve_md5 = hashlib.md5(rb).hexdigest()
            assert solve_md5 == EXPECTED_SOLVE_MD5, f"unexpected solve.cpp md5: {solve_md5}"
        elif name == "solve_fixed.cpp.gz":
            solve_fixed_sha = rsha
            assert solve_fixed_sha == EXPECTED_SOLVE_FIXED_SHA256, (
                f"unexpected solve_fixed.cpp sha256: {solve_fixed_sha}"
            )
            txt = rb.decode("utf-8")
            for token in ("waveFields", "lorentzBoost", "work_exact", "work_epar", "work_eperp"):
                assert token in txt, f"missing patch token {token} in solve_fixed.cpp"
    assert tot_gz == manifest["total_gz_bytes"], "total_gz_bytes mismatch"
    assert tot_raw == manifest["total_raw_bytes"], "total_raw_bytes mismatch"
    return solve_md5, solve_fixed_sha


def check_shards_and_summary(shards: List[dict], summary: dict) -> dict:
    assert len(shards) == 4, "expected 4 shards"
    cases: List[dict] = []
    for idx, sh in enumerate(shards):
        assert sh.get("problem") == "PC-4227", f"bad problem in shard {idx}"
        assert sh.get("task") == idx, f"bad task in shard {idx}"
        assert sh.get("failed") == 0, f"nonzero failed in shard {idx}"
        assert len(sh.get("cases", [])) == 128, f"expected 128 cases in shard {idx}"
        cases.extend(sh["cases"])

    assert len(cases) == 512, f"expected 512 total cases, got {len(cases)}"
    seen = set()
    by_key: Dict[Tuple[int, int], List[dict]] = {}
    n_snaps = 0
    max_gauss = 0.0
    max_divB = 0.0
    max_etot_resid = 0.0
    max_rand_resid = 0.0
    max_spec_err = 0.0
    max_dP = 0.0
    max_eb0_err = 0.0
    max_ee0_err = 0.0
    max_sc0_err = 0.0

    for c in cases:
        assert c.get("complete") is True, f"incomplete run case={c.get('case')}"
        cid = c["case"]
        key = (cid, c["seed_pair"], c["ppc"])
        assert key not in seen, f"duplicate run key {key}"
        seen.add(key)
        assert c["grid"] == [NX, NY, 1], "unexpected grid"
        assert math.isclose(c["dx"], DX, abs_tol=1e-12), "unexpected dx"
        assert math.isclose(c["dt"], DT, abs_tol=1e-12), "unexpected dt"
        assert c["mi_me"] == MI_ME, "unexpected mi_me"
        assert math.isclose(c["B0"], B0, abs_tol=1e-12), "unexpected B0"
        assert math.isclose(c["beta"], BETAS[cid // 4], abs_tol=1e-12), "unexpected beta"
        assert math.isclose(c["imbalance"], IMBS[cid % 4], abs_tol=1e-12), "unexpected imb"
        assert c["Ti_Te"] == 1, "unexpected Ti_Te"
        ser = c["series"]
        assert len(ser) == 33, f"expected 33 snapshots, got {len(ser)}"
        assert ser[0]["t"] == 0.0, "expected t0 == 0"
        assert math.isclose(ser[-1]["t"], 133.32, abs_tol=1e-6), "unexpected t_end"
        s0 = ser[0]
        eb0_err = abs(s0["Eb"] - EB0_ANALYTIC)
        ee0_err = abs(s0["Ee"] - EE0_ANALYTIC)
        assert eb0_err <= 1e-8, f"Eb(0) mismatch: {eb0_err}"
        assert ee0_err <= 1e-10, f"Ee(0) Helmholtz mismatch: {ee0_err}"
        max_eb0_err = max(max_eb0_err, eb0_err)
        max_ee0_err = max(max_ee0_err, ee0_err)
        ep0, em0 = s0["Elsasser_plus"], s0["Elsasser_minus"]
        assert math.isfinite(ep0) and math.isfinite(em0) and ep0 > 0 and em0 > 0
        sc0 = (ep0 - em0) / (ep0 + em0)
        sc0_err = abs(sc0 - IMBS[cid % 4])
        assert sc0_err <= 0.01, f"sigma_c(0) mismatch for c={cid}: {sc0} vs {IMBS[cid % 4]}"
        assert 0.95 < (ep0 + em0) / (2.0 * EB_WAVE_ANALYTIC) < 1.0, "unexpected Elsasser total"
        max_sc0_err = max(max_sc0_err, sc0_err)

        for s in ser:
            n_snaps += 1
            vals = [
                s["t"], s["Eb"], s["Ee"], s["gauss"], s["divB"], s["Etot"],
                s["Elsasser_plus"], s["Elsasser_minus"],
                *s["P"],
            ]
            for sp in s["species"]:
                vals.extend([
                    sp["kinetic"], sp["bulk"], sp["random"],
                    sp["tail_frame"], sp["jet_max"], sp["JdotE"],
                ])
                vals.extend(sp["spectrum"])
            for v in vals:
                assert math.isfinite(v), f"non-finite value detected: {v}"
            assert s["gauss"] <= 1e-17, f"gauss violation: {s['gauss']}"
            assert s["divB"] <= 1e-17, f"divB violation: {s['divB']}"
            max_gauss = max(max_gauss, s["gauss"])
            max_divB = max(max_divB, s["divB"])
            et_calc = s["Eb"] + s["Ee"] + s["species"][0]["kinetic"] + s["species"][1]["kinetic"]
            et_res = abs(s["Etot"] - et_calc)
            assert et_res <= 1e-10, f"Etot residual violation: {et_res}"
            max_etot_resid = max(max_etot_resid, et_res)
            for sp in s["species"]:
                r_res = abs(sp["random"] - (sp["kinetic"] - sp["bulk"]))
                assert r_res <= 1e-10, f"random residual violation: {r_res}"
                max_rand_resid = max(max_rand_resid, r_res)
                assert len(sp["spectrum"]) == 80, "bad spectrum length"
                s_err = abs(sum(sp["spectrum"]) - 1.0)
                assert s_err <= 1e-7, f"spectrum sum violation: {s_err}"
                max_spec_err = max(max_spec_err, s_err)
            dP = math.sqrt(sum((s["P"][k] - s0["P"][k]) ** 2 for k in range(3)))
            assert dP <= 2e-5, f"momentum drift violation: {dP}"
            max_dP = max(max_dP, dP)
        by_key.setdefault((cid, c["ppc"]), []).append(c)

    assert n_snaps == 16896, f"expected 16896 snapshots, got {n_snaps}"
    inv = summary["invariants"]
    assert math.isclose(inv["max_gauss"], max_gauss, rel_tol=1e-9, abs_tol=1e-22)
    assert math.isclose(inv["max_divB"], max_divB, rel_tol=1e-9, abs_tol=1e-22)
    assert math.isclose(inv["max_etot_resid"], max_etot_resid, rel_tol=1e-9, abs_tol=1e-15)
    assert math.isclose(inv["max_rand_resid"], max_rand_resid, rel_tol=1e-9, abs_tol=1e-15)
    assert math.isclose(inv["max_spec_err"], max_spec_err, rel_tol=1e-9, abs_tol=1e-12)
    assert math.isclose(inv["max_dP"], max_dP, rel_tol=1e-9, abs_tol=1e-10)
    assert math.isclose(inv["helmholtz_retention_fraction"], HELMHOLTZ_RET, abs_tol=1e-12)
    assert math.isclose(inv["analytic_step1_dEb_J0"], STEP1_PRED_J0, rel_tol=1e-9)
    assert math.isclose(summary["model"]["missing_Je_curlB_kinetic_energy"], JE_KE_CURLB, rel_tol=1e-9)

    strata_rows = {}
    for cid in range(8):
        for ppc in (16, 32):
            runs = by_key[(cid, ppc)]
            assert len(runs) == 32, f"expected 32 runs for c={cid}, ppc={ppc}"
            m_deb, _ = ms([r["series"][-1]["Eb"] - r["series"][0]["Eb"] for r in runs])
            m_dee, _ = ms([r["series"][-1]["Ee"] - r["series"][0]["Ee"] for r in runs])
            m_det, _ = ms([r["series"][-1]["Etot"] - r["series"][0]["Etot"] for r in runs])
            m_dki, se_dki = ms([r["series"][-1]["species"][0]["kinetic"] - r["series"][0]["species"][0]["kinetic"] for r in runs])
            m_dke, se_dke = ms([r["series"][-1]["species"][1]["kinetic"] - r["series"][0]["species"][1]["kinetic"] for r in runs])
            m_dri, _ = ms([r["series"][-1]["species"][0]["random"] - r["series"][0]["species"][0]["random"] for r in runs])
            m_dre, _ = ms([r["series"][-1]["species"][1]["random"] - r["series"][0]["species"][1]["random"] for r in runs])
            m_sc0, _ = ms([(r["series"][0]["Elsasser_plus"] - r["series"][0]["Elsasser_minus"]) / (r["series"][0]["Elsasser_plus"] + r["series"][0]["Elsasser_minus"]) for r in runs])
            m_scf, _ = ms([(r["series"][-1]["Elsasser_plus"] - r["series"][-1]["Elsasser_minus"]) / (r["series"][-1]["Elsasser_plus"] + r["series"][-1]["Elsasser_minus"]) for r in runs])
            m_epf, _ = ms([r["series"][-1]["Elsasser_plus"] for r in runs])
            m_emf, _ = ms([r["series"][-1]["Elsasser_minus"] for r in runs])
            m_jee, _ = ms([
                sum(
                    0.5 * (r["series"][k + 1]["species"][1]["JdotE"] + r["series"][k]["species"][1]["JdotE"])
                    * (r["series"][k + 1]["t"] - r["series"][k]["t"])
                    for k in range(32)
                )
                for r in runs
            ])
            ts_all = [runs[0]["series"][k]["t"] for k in range(33)]
            dki_all = [sum(r["series"][k]["species"][0]["kinetic"] - r["series"][0]["species"][0]["kinetic"] for r in runs) / len(runs) for k in range(33)]
            dke_all = [sum(r["series"][k]["species"][1]["kinetic"] - r["series"][0]["species"][1]["kinetic"] for r in runs) / len(runs) for k in range(33)]
            dri_all = [sum(r["series"][k]["species"][0]["random"] - r["series"][0]["species"][0]["random"] for r in runs) / len(runs) for k in range(33)]
            dre_all = [sum(r["series"][k]["species"][1]["random"] - r["series"][0]["species"][1]["random"] for r in runs) / len(runs) for k in range(33)]
            em_all = [sum(r["series"][k]["Elsasser_minus"] for r in runs) / len(runs) for k in range(33)]
            assert all(dke_all[k] > 0.0 for k in range(1, 33)), f"non-positive ensemble dEk_e c={cid} ppc={ppc}"
            ratios_all = [(ts_all[k], dki_all[k] / dke_all[k]) for k in range(1, 33)]
            ratios_60 = [(t, v) for t, v in ratios_all if t >= 60.0]
            n_neg_all = sum(1 for _, v in ratios_all if v < 0.0)
            r_min_all = min(ratios_all, key=lambda x: x[1])
            r_max_all = max(ratios_all, key=lambda x: x[1])
            r_min_60 = min(ratios_60, key=lambda x: x[1])
            r_max_60 = max(ratios_60, key=lambda x: x[1])
            rr_60 = [dri_all[k] / dre_all[k] for k in range(1, 33) if ts_all[k] >= 60.0]
            em_pairs = list(zip(ts_all, em_all))
            em_pk = max(em_pairs, key=lambda x: x[1])
            em_min_after = min([x for x in em_pairs if x[0] >= em_pk[0]], key=lambda x: x[1])
            if ppc == 32:
                assert n_neg_all >= 2, f"expected negative intermediate dEk_i/dEk_e in c={cid} ppc=32"
            ts_late = ts_all[8:33]
            ki_late = dki_all[8:33]
            ke_late = dke_all[8:33]
            et_late = [sum(r["series"][k]["Etot"] - r["series"][0]["Etot"] for r in runs) / len(runs) for k in range(8, 33)]
            sr = summary["strata"][2 * cid + (0 if ppc == 16 else 1)]
            assert sr["case"] == cid and sr["ppc"] == ppc
            assert math.isclose(sr["dEb_mean"], m_deb, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEe_mean"], m_dee, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEtot_mean"], m_det, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEk_i_mean"], m_dki, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEk_e_mean"], m_dke, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEk_i_over_dEk_e_end"], m_dki / m_dke, rel_tol=1e-9, abs_tol=1e-12), (
                f"summary dEk_i_over_dEk_e_end mismatch c={cid} ppc={ppc}"
            )
            assert math.isclose(sr["dRand_i_over_dRand_e_end"], m_dri / m_dre, rel_tol=1e-9, abs_tol=1e-12)
            assert sr["dEk_i_over_dEk_e_n_neg_t_gt_0"] == n_neg_all
            assert math.isclose(sr["dEk_i_over_dEk_e_min_t_gt_0"], r_min_all[1], rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEk_i_over_dEk_e_min_t_gt_0_t"], r_min_all[0], abs_tol=1e-6)
            assert math.isclose(sr["dEk_i_over_dEk_e_max_t_gt_0"], r_max_all[1], rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEk_i_over_dEk_e_max_t_gt_0_t"], r_max_all[0], abs_tol=1e-6)
            assert math.isclose(sr["dEk_i_over_dEk_e_min_t_ge_60"], r_min_60[1], rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEk_i_over_dEk_e_min_t_ge_60_t"], r_min_60[0], abs_tol=1e-6)
            assert math.isclose(sr["dEk_i_over_dEk_e_max_t_ge_60"], r_max_60[1], rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEk_i_over_dEk_e_max_t_ge_60_t"], r_max_60[0], abs_tol=1e-6)
            assert math.isclose(sr["dRand_i_over_dRand_e_min_t_ge_60"], min(rr_60), rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dRand_i_over_dRand_e_max_t_ge_60"], max(rr_60), rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["Elsasser_minus_peak"], em_pk[1], rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["Elsasser_minus_peak_t"], em_pk[0], abs_tol=1e-6)
            assert math.isclose(sr["Elsasser_minus_min_after_peak"], em_min_after[1], rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["Elsasser_minus_min_after_peak_t"], em_min_after[0], abs_tol=1e-6)
            assert math.isclose(sr["Elsasser_minus_peak_over_init"], em_pk[1] / em_all[0], rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["Elsasser_minus_end_over_init"], em_all[-1] / em_all[0], rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["sigma_c_0"], m_sc0, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["sigma_c_f"], m_scf, rel_tol=1e-9, abs_tol=1e-12), (
                f"summary sigma_c_f mismatch c={cid} ppc={ppc}"
            )
            assert math.isclose(sr["Elsasser_plus_f"], m_epf, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["Elsasser_minus_f"], m_emf, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["int_JdotE_e"], m_jee, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["slope_t33_133_dEk_i"], ols_slope(ts_late, ki_late), rel_tol=1e-9, abs_tol=1e-14)
            assert math.isclose(sr["slope_t33_133_dEk_e"], ols_slope(ts_late, ke_late), rel_tol=1e-9, abs_tol=1e-14)
            assert math.isclose(sr["slope_t33_133_dEtot"], ols_slope(ts_late, et_late), rel_tol=1e-9, abs_tol=1e-14)
            strata_rows[(cid, ppc)] = (m_dki, se_dki, m_dke, se_dke, m_det, m_scf)

    for cid in range(8):
        ex = summary["extrapolations"][cid]
        i16, si16, e16, se16, t16, _ = strata_rows[(cid, 16)]
        i32, si32, e32, se32, t32, _ = strata_rows[(cid, 32)]
        ki0 = 2.0 * i32 - i16
        ke0 = 2.0 * e32 - e16
        assert math.isclose(ex["dEk_i_over_dEk_e_end_extrap_0"], ki0 / ke0, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(ex["dEtot_ratio_16_32"], t16 / t32, rel_tol=1e-9, abs_tol=1e-12)
        di = i32 - i16
        sdi = math.hypot(si32, si16)
        assert math.isclose(ex["shift_32_minus_16_dEk_i_z"], di / sdi, rel_tol=1e-9, abs_tol=1e-9)

    lit = summary["literature_context_not_comparable"]
    assert math.isclose(lit["K19_Eq2_steady_balanced_beta_i_0p025_tau_1"], k19(0.025, 1.0), rel_tol=1e-9, abs_tol=1e-12)
    assert math.isclose(lit["K19_Eq2_steady_balanced_beta_i_0p100_tau_1"], k19(0.100, 1.0), rel_tol=1e-9, abs_tol=1e-12)

    # Verify local early ablations (all 8 cases), full fixed runs (4 corners), and thermal64 controls
    early = summary["local_controls"]["early_ablations_t16_rep1_ppc32"]
    assert len(early) == 8
    for row in early:
        assert abs(row["orig"]["t0p04"]["dEb"] - STEP1_PRED_J0) / abs(STEP1_PRED_J0) < 0.01
        assert abs(row["fixed"]["sigma_c_0"] - row["imbalance"]) < 0.001
        assert row["step1_dEb_reduction"] > 18.0
        assert abs(row["fixed"]["t16p00"]["work_exact_i"] - row["fixed"]["t16p00"]["dEk_i"]) < 1e-11
        assert abs(row["fixed"]["t16p00"]["work_exact_e"] - row["fixed"]["t16p00"]["dEk_e"]) < 1e-11

    full = summary["local_controls"]["full_t133p32_orig_vs_fixed_rep1_ppc32"]
    assert len(full) == 4
    for row in full:
        fx = row["fixed"]
        oa = row["orig_archive"]
        assert fx["work_exact_err_i"] < 1e-11 and fx["work_exact_err_e"] < 1e-11
        assert fx["max_gauss"] <= 1e-17 and fx["max_divB"] <= 1e-17
        fac = fx["dEk_i_over_dEk_e_end"] / oa["dEk_i_over_dEk_e_end"]
        ion_fac = fx["dEk_i"] / oa["dEk_i"]
        elec_fac = oa["dEk_e"] / fx["dEk_e"]
        dki_shift = fx["dEk_i"] - oa["dEk_i"]
        dke_shift = oa["dEk_e"] - fx["dEk_e"]
        dbe_shift = oa["dBulk_e"] - fx["dBulk_e"]
        dri_shift = fx["dRand_i"] - oa["dRand_i"]
        dre_shift = fx["dRand_e"] - oa["dRand_e"]
        pct_below = 100.0 * (JE_KE_CURLB - dke_shift) / JE_KE_CURLB
        pct_above = 100.0 * (dbe_shift - JE_KE_CURLB) / JE_KE_CURLB
        assert math.isclose(ion_fac * elec_fac, fac, rel_tol=1e-12, abs_tol=1e-15)
        assert math.isclose(row["dEk_i_over_dEk_e_end_factor_fixed_over_orig"], fac, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(row["dEk_i_factor_fixed_over_orig"], ion_fac, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(row["dEk_e_factor_orig_over_fixed"], elec_fac, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(row["dEk_i_shift_fixed_minus_orig"], dki_shift, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(row["dEk_e_shift_orig_minus_fixed"], dke_shift, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(row["dBulk_e_shift_orig_minus_fixed"], dbe_shift, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(row["dEk_e_shift_pct_below_Je_curlB_KE"], pct_below, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(row["dBulk_e_shift_pct_above_Je_curlB_KE"], pct_above, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(row["dRand_i_shift_fixed_minus_orig"], dri_shift, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(row["dRand_e_shift_fixed_minus_orig"], dre_shift, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(row["dEk_i_log_share_of_ratio_change"], math.log(ion_fac) / math.log(fac), rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(row["dEk_e_log_share_of_ratio_change"], math.log(elec_fac) / math.log(fac), rel_tol=1e-9, abs_tol=1e-12)
        assert 1.7 < fac < 2.3
        assert 1.35 < ion_fac < 1.75
        assert 1.2 < elec_fac < 1.35
        assert 1.9e-5 < dki_shift < 4.0e-5
        assert 0.0 < pct_below < 20.0
        if row["case"] == 3:
            assert fac < 2.0
        assert abs(fx["dEe"]) < 2e-6
        assert 3.0e-5 < dbe_shift < 4.5e-5

    th = summary["local_controls"]["thermal_baseline_64x32_t133p32"]
    assert len(th) == 8
    for b in (0.05, 0.20):
        tb = {r["ppc"]: r for r in th if math.isclose(r["beta"], b)}
        assert set(tb.keys()) == {16, 32, 64, 128}
        assert tb[16]["dEtot"] > tb[32]["dEtot"] > tb[64]["dEtot"] > tb[128]["dEtot"] > 0.0
        assert tb[16]["dBulk_e"] > tb[32]["dBulk_e"] > tb[64]["dBulk_e"] > tb[128]["dBulk_e"] > 0.0
    th_shifts = summary["local_controls"]["thermal_control_shifts_32_minus_16"]
    assert len(th_shifts) == 2
    for entry in th_shifts:
        b = entry["beta"]
        tb = {r["ppc"]: r for r in th if math.isclose(r["beta"], b)}
        s16s = [s for s in summary["strata"] if math.isclose(s["beta"], b) and s["ppc"] == 16]
        s32s = [s for s in summary["strata"] if math.isclose(s["beta"], b) and s["ppc"] == 32]
        for field in ("dEtot", "dEk_i", "dEk_e", "dEe", "dEb", "dBulk_i", "dBulk_e", "dRand_i", "dRand_e"):
            assert math.isclose(entry["thermal_64x32_32_minus_16"][field], tb[32][field] - tb[16][field], rel_tol=1e-9, abs_tol=1e-12)
            diffs = [s32[field + "_mean"] - s16[field + "_mean"] for s16, s32 in zip(s16s, s32s)]
            assert math.isclose(entry["archive_32_minus_16_min"][field], min(diffs), rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(entry["archive_32_minus_16_max"][field], max(diffs), rel_tol=1e-9, abs_tol=1e-12)

    return {
        "total_runs": len(cases),
        "total_snapshots": n_snaps,
        "max_gauss": max_gauss,
        "max_divB": max_divB,
        "max_etot_resid": max_etot_resid,
        "max_rand_resid": max_rand_resid,
        "max_spec_err": max_spec_err,
        "max_dP": max_dP,
        "max_eb0_err": max_eb0_err,
        "max_ee0_err": max_ee0_err,
        "max_sc0_err": max_sc0_err,
    }


def run_tamper_tests(shards: List[dict], summary: dict, data_manifest: dict) -> int:
    def mutate_shards(fn):
        s_copy = list(shards)
        sh0 = dict(shards[0])
        c_list = list(sh0["cases"])
        c0 = copy.deepcopy(c_list[0])
        c_list[0] = c0
        fn(c0, c_list)
        sh0["cases"] = c_list
        s_copy[0] = sh0
        return s_copy

    tests = [
        ("T1_Eb0_analytic", lambda c0, _: c0["series"][0].__setitem__("Eb", c0["series"][0]["Eb"] + 1e-5)),
        ("T2_Ee0_Helmholtz", lambda c0, _: c0["series"][0].__setitem__("Ee", c0["series"][0]["Ee"] + 1e-6)),
        ("T3_Etot_balance", lambda c0, _: c0["series"][-1].__setitem__("Etot", c0["series"][-1]["Etot"] + 1e-6)),
        ("T4_random_identity", lambda c0, _: c0["series"][-1]["species"][0].__setitem__("random", c0["series"][-1]["species"][0]["random"] + 1e-6)),
        ("T5_gauss_bound", lambda c0, _: c0["series"][-1].__setitem__("gauss", 1e-10)),
        ("T6_divB_bound", lambda c0, _: c0["series"][-1].__setitem__("divB", 1e-10)),
        ("T7_spectrum_norm", lambda c0, _: c0["series"][-1]["species"][0]["spectrum"].__setitem__(0, c0["series"][-1]["species"][0]["spectrum"][0] + 1e-3)),
        ("T8_momentum_drift", lambda c0, _: c0["series"][-1]["P"].__setitem__(0, c0["series"][-1]["P"][0] + 1e-3)),
        ("T9_Elsasser_sc0", lambda c0, _: c0["series"][0].__setitem__("Elsasser_plus", c0["series"][0]["Elsasser_plus"] * 1.15)),
        ("T10_nan_injection", lambda c0, _: c0["series"][-1].__setitem__("Eb", float("nan"))),
        ("T11_incomplete_flag", lambda c0, _: c0.__setitem__("complete", False)),
        ("T12_duplicate_key", lambda c0, cl: cl.__setitem__(1, copy.deepcopy(c0))),
    ]

    passed = 0
    for name, fn in tests:
        mutated = mutate_shards(fn)
        try:
            check_shards_and_summary(mutated, summary)
        except AssertionError:
            passed += 1
            print(f"TAMPER {name}: REJECTED")
        else:
            raise SystemExit(f"FAIL: tamper test {name} was NOT rejected!")

    sum_mut = copy.deepcopy(summary)
    sum_mut["strata"][15]["dEk_i_over_dEk_e_end"] += 0.01
    try:
        check_shards_and_summary(shards, sum_mut)
    except AssertionError:
        passed += 1
        print("TAMPER T13_summary_dEki_over_dEke_end: REJECTED")
    else:
        raise SystemExit("FAIL: tamper test T13_summary_dEki_over_dEke_end was NOT rejected!")

    sum_mut2 = copy.deepcopy(summary)
    sum_mut2["strata"][7]["sigma_c_f"] += 0.01
    try:
        check_shards_and_summary(shards, sum_mut2)
    except AssertionError:
        passed += 1
        print("TAMPER T14_summary_sigma_cf: REJECTED")
    else:
        raise SystemExit("FAIL: tamper test T14_summary_sigma_cf was NOT rejected!")

    man_mut = copy.deepcopy(data_manifest)
    old = man_mut["files"]["solve.cpp.gz"]["raw_sha256"]
    man_mut["files"]["solve.cpp.gz"]["raw_sha256"] = ("0" if old[0] != "0" else "1") + old[1:]
    try:
        verify_data_manifest(man_mut, DATA)
    except AssertionError:
        passed += 1
        print("TAMPER T15_manifest_sha256: REJECTED")
    else:
        raise SystemExit("FAIL: tamper test T15_manifest_sha256 was NOT rejected!")

    return passed


def main() -> int:
    data_manifest = json.loads((DATA / "manifest.json").read_text(encoding="utf-8"))
    solve_md5, solve_fixed_sha = verify_data_manifest(data_manifest, DATA)
    print(f"DATA_MANIFEST: OK (7 gz files, {data_manifest['total_gz_bytes']} gz / {data_manifest['total_raw_bytes']} raw bytes)")
    print(f"SOLVE_CPP_MD5: {solve_md5} (shared with PC-8963 #7317, PC-755 #7336, PC-4850)")
    print(f"SOLVE_FIXED_SHA256: {solve_fixed_sha} (byte-identical to PC-755 #7336)")

    shards = [
        json.loads(gzip.decompress((DATA / f"results_{i}.json.gz").read_bytes()))
        for i in range(4)
    ]
    summary = json.loads((ROOT / "summary.json").read_text(encoding="utf-8"))
    stats = check_shards_and_summary(shards, summary)

    print(f"ARCHIVE: {stats['total_runs']}/512 complete, failed=0, {stats['total_snapshots']} snapshots")
    print(
        f"INVARIANTS: max_gauss={stats['max_gauss']:.4e} max_divB={stats['max_divB']:.4e} "
        f"max_etot_resid={stats['max_etot_resid']:.4e} max_rand_resid={stats['max_rand_resid']:.4e} "
        f"max_spec_err={stats['max_spec_err']:.4e} max_dP={stats['max_dP']:.4e}"
    )
    print(
        f"INIT_ANALYTIC: Eb0={EB0_ANALYTIC:.9f} (max_err={stats['max_eb0_err']:.3e}) "
        f"Ee0_proj={EE0_ANALYTIC:.9e} (ret={HELMHOLTZ_RET:.6f}, max_err={stats['max_ee0_err']:.3e}) "
        f"max_sc0_err={stats['max_sc0_err']:.4f} step1_dEb_J0={STEP1_PRED_J0:.4e} Je_curlB_KE={JE_KE_CURLB:.4e}"
    )
    print("STRATA_PPC_SUMMARY (endpoint t=133.32 ratios, NOT steady-state Qi/Qe):")
    for e in summary["extrapolations"]:
        cid = e["case"]
        s16 = summary["strata"][2 * cid]
        s32 = summary["strata"][2 * cid + 1]
        print(
            f"  c={cid} beta={e['beta']:.2f} imb={e['imbalance']:.1f} dx/lDe={e['dx_over_lambda_De']:.2f} | "
            f"dEt/|dEb|=({100*s16['dEtot_over_abs_dEb']:.2f}%,{100*s32['dEtot_over_abs_dEb']:.2f}%) | "
            f"dEki/dEke_end=({s16['dEk_i_over_dEk_e_end']:.4f},{s32['dEk_i_over_dEk_e_end']:.4f}->extrap {e['dEk_i_over_dEk_e_end_extrap_0']:.4f}+/-{e['dEk_i_over_dEk_e_end_extrap_0_se']:.4f}) | "
            f"sc_f=({s16['sigma_c_f']:+.4f},{s32['sigma_c_f']:+.4f}->extrap {e['sigma_c_f_extrap_0']:+.4f})"
        )
    print("INTERMEDIATE_TIME_RATIO_PPC32 (ensemble-mean dEk_i(t)/dEk_e(t)):")
    for cid in range(8):
        s32 = summary["strata"][2 * cid + 1]
        print(
            f"  c={cid} n_neg={s32['dEk_i_over_dEk_e_n_neg_t_gt_0']:2d} | "
            f"t>0=[{s32['dEk_i_over_dEk_e_min_t_gt_0']:+.4f}@{s32['dEk_i_over_dEk_e_min_t_gt_0_t']:.2f},{s32['dEk_i_over_dEk_e_max_t_gt_0']:+.4f}@{s32['dEk_i_over_dEk_e_max_t_gt_0_t']:.2f}] | "
            f"t>=60=[{s32['dEk_i_over_dEk_e_min_t_ge_60']:+.4f}@{s32['dEk_i_over_dEk_e_min_t_ge_60_t']:.2f},{s32['dEk_i_over_dEk_e_max_t_ge_60']:+.4f}@{s32['dEk_i_over_dEk_e_max_t_ge_60_t']:.2f}] | "
            f"end={s32['dEk_i_over_dEk_e_end']:+.4f}"
        )
    print("ELSASSER_MINUS_PPC32 (non-monotonic evolution):")
    for cid in range(8):
        s32 = summary["strata"][2 * cid + 1]
        print(
            f"  c={cid} E-(0)={s32['Elsasser_minus_0']:.4e} peak={s32['Elsasser_minus_peak']:.4e}@{s32['Elsasser_minus_peak_t']:.2f} "
            f"min_after={s32['Elsasser_minus_min_after_peak']:.4e}@{s32['Elsasser_minus_min_after_peak_t']:.2f} "
            f"end={s32['Elsasser_minus_f']:.4e} (end/0={s32['Elsasser_minus_end_over_init']:.3f}x pk/0={s32['Elsasser_minus_peak_over_init']:.3f}x)"
        )
    print("FULL_CORNER_FACTOR_DECOMP (rep=1, ppc=32; Je_curlB_KE=3.7733e-5 matches electron channel only; larger ion gain not yet explained):")
    for row in summary["local_controls"]["full_t133p32_orig_vs_fixed_rep1_ppc32"]:
        print(
            f"  c={row['case']} ion_shift={row['dEk_i_shift_fixed_minus_orig']:+.3e} "
            f"ion_fac={row['dEk_i_factor_fixed_over_orig']:.3f}x ({100*row['dEk_i_log_share_of_ratio_change']:.1f}% log) | "
            f"e_shift={row['dEk_e_shift_orig_minus_fixed']:+.3e} ({row['dEk_e_shift_pct_below_Je_curlB_KE']:.2f}% below Je_KE) "
            f"dBe_shift={row['dBulk_e_shift_orig_minus_fixed']:+.3e} ({row['dBulk_e_shift_pct_above_Je_curlB_KE']:+.2f}% vs Je_KE) "
            f"e_fac={row['dEk_e_factor_orig_over_fixed']:.3f}x ({100*row['dEk_e_log_share_of_ratio_change']:.1f}% log) | "
            f"ratio_fac={row['dEk_i_over_dEk_e_end_factor_fixed_over_orig']:.3f}x"
        )
    print("THERMAL_VS_ARCHIVE_32M16 (64x32 zero-wave control vs archive 32-16 range):")
    for row in summary["local_controls"]["thermal_control_shifts_32_minus_16"]:
        th_d = row["thermal_64x32_32_minus_16"]
        mn_d = row["archive_32_minus_16_min"]
        mx_d = row["archive_32_minus_16_max"]
        print(
            f"  beta={row['beta']:.2f} dEtot: th={th_d['dEtot']:+.3e} ar=[{mn_d['dEtot']:+.3e},{mx_d['dEtot']:+.3e}] | "
            f"dEki: th={th_d['dEk_i']:+.3e} ar=[{mn_d['dEk_i']:+.3e},{mx_d['dEk_i']:+.3e}] | "
            f"dEke: th={th_d['dEk_e']:+.3e} ar=[{mn_d['dEk_e']:+.3e},{mx_d['dEk_e']:+.3e}] | "
            f"dBe: th={th_d['dBulk_e']:+.3e} ar=[{mn_d['dBulk_e']:+.3e},{mx_d['dBulk_e']:+.3e}]"
        )
    lit = summary["literature_context_not_comparable"]
    print(
        f"LIT_REF_NONCOMPARABLE (steady balanced K19 Eq.2, not comparable to endpoint dEki/dEke): "
        f"beta_i=0.025->{lit['K19_Eq2_steady_balanced_beta_i_0p025_tau_1']:.4f} "
        f"beta_i=0.100->{lit['K19_Eq2_steady_balanced_beta_i_0p100_tau_1']:.4f}"
    )
    print("RATIO_CAVEAT: SEs and 1/ppc extrapolations cover fixed-t=133.32 sampling variance only, NOT intermediate-time oscillations/sign reversals.")
    print("TAMPER_TESTS:")
    n_tamper = run_tamper_tests(shards, summary, data_manifest)
    print(f"VERDICT: PASS ({n_tamper}/{n_tamper} tamper tests rejected)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
