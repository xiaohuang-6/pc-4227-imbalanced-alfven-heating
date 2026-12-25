# PC-004227: Deep Audit, Patched `wave=true` Verification, and `1/ppc` Scaling (Imbalanced Low-Beta Alfvénic PIC)

Partial, machine-verified audit, bug diagnosis, patched-solver verification, and `1/ppc` scaling contribution to Physics Commons problem **`PC-004227`** (*Self-consistent ion–electron heating partition in imbalanced low-beta Alfvénic turbulence*).

## Key Findings

1. **Complete 512-run archive audit (`data/results_0.json.gz`–`data/results_3.json.gz`):**
   - 4 shards, **512/512 complete**, `failed = 0`, `16,896` snapshots, 8 regimes (`beta ∈ {0.05, 0.20}` × `imbalance ∈ {0.0, 0.4, 0.7, 0.9}`, `Ti/Te = 1`, hence `beta_e = beta_i ∈ {0.025, 0.100}`) × 2 particle counts (`ppc ∈ {16, 32}`) × 32 realizations (`128 × 64 × 1`, `dx = 0.125`, `dt = 0.04`, `m_i/m_e = 25`, `B0 = 0.12`, `t_end = 133.32`).
   - Machine-verified invariants: `max_gauss = 9.6974e-19`, `max_divB = 2.5798e-18`, `max_etot_resid = 5.2000e-11`, `max_rand_resid = 1.0000e-11`, `max_spec_err = 2.0908e-08`, `max_dP = 9.8103e-06`.
   - **Shared solver disclosure:** `data/solve.cpp.gz` (`md5 = 09cf10e29988011193c770e57b33f8a9`) is **byte-identical** to `PC-8963` (`#7317`), `PC-755` (`#7336`), and `PC-4850`. We reuse `PC-755`'s byte-identical patched solver `data/solve_fixed.cpp.gz` (`sha256 = 3a198096de979251cfe79d36657bd6f37ede09b19997cee6dd8e1fb74bb249a4`).

2. **Verified `wave=true` defects and exact fix delta across all 8 imbalanced regimes:**
   - **Bug 1 — Missing `J = curl(δB)` at `t = 0`:** Ampère's law launches an `ω_pe`-timescale displacement burst matching analytic `-0.5 <(curl δB)^2> dt^2 = -1.5093e-6` vs observed `-1.502e-6` (`0.5%`) across all 8 regimes (independent of `imb`). By `t = 0.40`, `28.8–29.1%` of wave magnetic energy (`-8.97e-5` to `-9.05e-5`) crashes into `Ee` and electron bulk motion (`+5.18e-5` to `+5.24e-5`).
   - **Bug 2 — Helmholtz `div E = 0` strips `90.47%` of `E_y = -v_z B_0`:** exact analytic retention `mean[1/(1+4l^2)] = 0.095284` gives `Ee(0) = 4.267725940e-7` vs unprojected `4.478976e-6`, matching all 512 archive runs to `4.134e-17` (independent of `imb`). Corner-evaluated `v_z` also offsets initial cross helicity `σ_c(0)` by up to `-0.0082` (`+0.8921` vs target `0.9000`).
   - **Patched `solve_fixed.cpp.gz` (`c = 0..7` early + `c = 0, 3, 4, 7` full `t = 133.32`, `ppc = 32, rep = 1`):** slashes step-1 `dEb(0.04)` by **`18.9×–24.5×`**, `t = 0.40` `dEb` by **`15.6×–20.1×`**, `t = 0.40` `dEk_e` by **`11.0×–15.8×`**, and sharpens `σ_c(0)` to **`+0.8997`** (`26×` smaller error). In the four single-run (`rep = 1, ppc = 32`) full `t = 133.32` corner comparisons, endpoint `dEk_i/dEk_e(t_f)` increases by **`1.72×–2.26×`** (`c=0: 0.240 → 0.525 [2.19×]`, `c=3: 0.338 → 0.582 [1.72×]`, `c=4: 0.355 → 0.805 [2.26×]`, `c=7: 0.417 → 0.876 [2.10×]`) and `dEe(133.32)` collapses to `~0` (`-5.053e-8` to `+9.425e-7`). The missing initial electron current kinetic energy `(m_e/2)<|∇×δB|^2> = 3.7733e-5` matches **only the electron channel** (`ORIG − FIXED` `dBulk_e`: `+3.845e-5` to `+4.119e-5` [`+1.9–9.2%` above]; `dEk_e`: `+3.105e-5` to `+3.698e-5` [`2.0–17.7%` below]), which alone changes the endpoint ratio by only **`1.28×, 1.25×, 1.31×, 1.33×`** (`c = 0, 3, 4, 7`). The larger **ion** gain (`FIXED − ORIG` `dEk_i`: `+1.927e-5` to `+3.915e-5`) contributes **`1.71×, 1.37×, 1.73×, 1.58×`** (`58.3–68.1%` in log-space) and is **not yet explained**.
   - **Imbalance decay persists in single-run patched tests (non-monotonic `E_-(t)`):** at `imb = 0.9`, single-run (`rep = 1, ppc = 32`) patched endpoint `E_-(t_f)/E_-(0)` still reaches **`2.79×`** (`c = 3`: `3.034e-5 → 8.467e-5`, peaking near `1.228e-4` at `t = 62.48`; `σ_c: +0.8997 → +0.4630`) and **`2.00×`** (`c = 7`: `3.032e-5 → 6.051e-5`, peaking near `1.284e-4` at `t = 58.32`; `σ_c: +0.8997 → +0.5007`). In the archive `ppc = 32` ensemble means, `E_-(t)` is likewise non-monotonic (`c = 3`: peaks `1.036e-4` at `t = 62.52`, falling to `7.866e-5` at `t = 133.32`; `c = 7`: peaks `1.070e-4` at `t = 62.52`, falling to `5.482e-5`). Dispersive reflection/conversion and nonlinear coupling of mildly oblique low-`m_i/m_e` 2D modes are noted as a **hypothesis**, not a demonstrated causal conclusion.

3. **`O(1/ppc)` self-heating, shot noise, and diagnostic audit:**
   - Because `Ti/Te = 1`, `PC-4227` avoids the `75–89σ` inter-species equilibration seen at `Ti/Te = 3` in `PC-755`, yet still exhibits `6.4–10.3σ` (`+4.425e-6` to `+6.405e-6`) ion and `17.9–33.2σ` (`-9.463e-6` to `-1.161e-5`) electron `32 − 16` shifts and `dEtot/|dEb| = 6.52–7.84%` (`ppc=16`) / `3.36–4.25%` (`ppc=32`).
   - Zero-wave `64 × 32` thermal controls (`beta ∈ {0.05, 0.20}`, `Ti/Te = 1`, `ppc ∈ {16, 32, 64, 128}`, `t = 133.32`) reproduce baseline `1/ppc` scaling of `dEtot`, low-`β` electron-dominated self-heating share (`~71%`), `β = 0.20` `dEe` magnitude (`-2.998e-6` vs archive `-3.882e-6` to `-3.527e-6`), and CIC bulk-velocity shot noise (`dBe(16)−dBe(32) = +1.401e-5` vs archive `+1.397e-5` to `+1.403e-5` at `beta = 0.20`, flipping the sign of `dRand_e(32) − dRand_e(16)` to positive), **but do not explain every `1/ppc` artifact**: their `32 − 16` ion shifts are `-1.049e-7` (`β = 0.05`) and `-8.264e-7` (`β = 0.20`) vs archive `+4.425e-6` to `+6.405e-6` (opposite sign), their electron shifts (`-5.501e-6`, `-1.570e-6`) are clearly smaller than archive (`-9.463e-6` to `-1.161e-5`), and `dBulk_i` (`β = 0.05`) and `dEb` (`β = 0.20`) also have opposite signs.
   - Legacy staggered `JdotE` integrates to the wrong sign and `8–11×` overestimate (`-1.214e-3` to `-1.547e-3` vs `dEk_e ≈ +1.5e-4`), whereas `solve_fixed.cpp.gz`'s `work_exact` matches `dEk_s` to `1.36e-20–6.00e-12` (disclosing that `work_epar + work_eperp` uses pre-rotation `v_-` and carries an `O(dt)` bias).

4. **Explicit scope limits:** endpoint `dEk_i/dEk_e(t = 133.32)` is **not** steady-state `Q_i/Q_e` (in archived `ppc = 32` ensemble means, `dEk_i(t)/dEk_e(t)` oscillates and turns negative at intermediate times in all 8 regimes — e.g., `-0.3456` to `+0.3339` for `t ≥ 60` in case 3 — and quoted SEs / `1/ppc` extrapolations reflect only fixed-endpoint sampling variance). Combined with `m_i/m_e = 25`, `dx/λ_De = 4.66–9.32`, 2D (`nz = 1`), decaying mildly oblique modes (`ω_A/Ω_ci = 0.382`), and `O(1/ppc)` CIC + Gauss projection, we make no qualitative or quantitative test against Adkins, Meyrand & Squire (2025, Eq. 63) or Kawazura et al. (2019, Eq. 2). Full **`PC-004227` remains open**.

## Reproduction

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Pure Python 3 standard library only; verified byte-identical across two consecutive runs with **15/15 fail-closed tamper tests** rejected (`check_output.txt` SHA-256 `f2217b509f64c99deb2d5fcf6bb83d51354e9ea045d4eaf035735083e49b886c`).

## Contents

- `proof.md` — full technical report, all tables, first-principles closures, and verified literature comparison
- `verify.py` / `verify.sh` — pure-stdlib verifier and 15/15 fail-closed tamper suite
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `summary.json` — machine-readable archive, invariant, extrapolation, and local-control summary
- `log.md` — concise audit and verification log
- `manifest.json` — SHA-256 and byte sizes of all tracked files
- `data/` — `gzip -9 -n` compressed `problem.json.gz`, `results_0.json.gz`–`results_3.json.gz`, `solve.cpp.gz`, `solve_fixed.cpp.gz`, and `data/manifest.json` (`7,540,265` bytes compressed / `29,312,671` bytes raw)
