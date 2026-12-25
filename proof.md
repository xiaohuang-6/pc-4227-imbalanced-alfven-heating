# PC-004227: Deep Audit, Patched `wave=true` Verification, and `1/ppc` Scaling for Imbalanced Low-Beta Alfvénic PIC

## 1. Scope and Problem Statement

Physics Commons problem **`PC-004227`** (*Self-consistent ion–electron heating partition in imbalanced low-beta Alfvénic turbulence*, posed via Bowen et al. 2024, Nature Astronomy 8, 482–490, [arXiv:2306.04881](https://arxiv.org/abs/2306.04881), and Adkins, Meyrand & Squire 2025, ApJ 990, 138, [arXiv:2504.16177](https://arxiv.org/abs/2504.16177), Sec. IV.3.3 & Sec. V) asks how steady-state $Q_i/Q_e$ and outer-scale normalized cross helicity $\sigma_c = (E_+ - E_-)/(E_+ + E_-)$ jointly depend on forcing parameters, $\beta_e$, and $\tau = T_i/T_e$ as strongly magnetized proton–electron turbulence passes from the low-$\beta$/weak-imbalance regime to the helicity-barrier regime.

This submission is a **partial result** and **does not resolve full `PC-004227`**. It contributes:
1. A machine-verified audit of a 512-run 2D relativistic spectral-Maxwell PIC archive (`4` shards, `512/512` complete, `16,896` snapshots, `data/results_0.json.gz`–`data/results_3.json.gz`).
2. Quantitative verification that the known `fam03 wave=true` initialization defects directly corrupt `PC-004227` across all 8 imbalanced low-$\beta$ regimes (`imb ∈ {0.0, 0.4, 0.7, 0.9}`, `beta ∈ {0.05, 0.20}`), plus exact `1/ppc` convergence analysis and `64 × 32` zero-wave thermal controls isolating finite-grid electron self-heating, spontaneous thermal field emission, and CIC bulk-velocity shot noise.
3. Full `t = 133.32` and early-transient (`t = 0–16`) verification of `PC-755`'s byte-identical patched solver **`data/solve_fixed.cpp.gz`** on `PC-004227`, matching the missing initial electron current kinetic energy $(m_e/2)\langle|\nabla\times\delta\mathbf{B}|^2\rangle = 3.7733\times 10^{-5}$ **strictly in the electron channel** (`dEk_e` shift `2.0–17.7%` below `3.7733e-5`, electron ratio factor `1.25×–1.33×`; the larger ion gain `+1.93e-5` to `+3.92e-5`, contributing `1.37×–1.73×`, is **not yet explained**) and finding that in single-run (`rep = 1, ppc = 32`) patched tests at `imb = 0.9`, endpoint $E_-(t_f)/E_-(0)$ still reaches `2.00×–2.79×` (after peaking earlier in time).
4. Diagnostic audit of legacy staggered `JdotE`, `solve_fixed.cpp.gz`'s exact per-step Boris `work_exact`, and disclosure of the pre-rotation $v_-$ bias in `work_epar + work_eperp`.

### Shared-Solver Disclosure

`data/solve.cpp.gz` (`10,803` bytes uncompressed, MD5 `09cf10e29988011193c770e57b33f8a9`, SHA-256 `f43656dbda721baee2961cadf6a0d6cb3a0f2510bede960bf29fa8dc17764c24`) is **byte-identical** to the solver archived in `PC-8963` (issue `#7317`, `!wave` branch), `PC-755` (issue `#7336`, balanced `wave=true` branch), and `PC-4850`. We reuse `PC-755`'s exact byte-identical patched solver `data/solve_fixed.cpp.gz` (`13,643` bytes uncompressed, SHA-256 `3a198096de979251cfe79d36657bd6f37ede09b19997cee6dd8e1fb74bb249a4`), whose `case 4227:` branch implements `imb ∈ {0.0, 0.4, 0.7, 0.9}` and `beta ∈ {0.05, 0.20}` with `tau = 1`.

---

## 2. Archived Model, Normalization, and Machine-Verified Invariants

Units set $c = \varepsilon_0 = \mu_0 = m_i = q_i = n_0 = 1$. Every archived run uses:
- Grid: `128 × 64 × 1` (`dx = 0.125 = 0.625 d_e`, $L_x = 16\,d_i$, $L_y = 8\,d_i$), `dt = 0.04`, `m_i/m_e = 25`, `B0 = 0.12` (along $\hat{x}$), `guide = 0`, `Ti/Te = 1` ($\tau = 1$).
- Total plasma beta $\beta = 2(T_i + T_e)/B_0^2 = \beta_i + \beta_e$, so `beta ∈ {0.05, 0.20}` gives $\beta_e = \beta_i \in \{0.025, 0.100\}$ — both well below the observational solar-wind helicity-barrier threshold $\beta_i \lesssim 0.5$ (McIntyre et al. 2025), while `imb ∈ {0.0, 0.4, 0.7, 0.9}` straddles $|\sigma_c| \gtrsim 0.4$.
- Relativistic Alfvén speed $v_A = B_0/\sqrt{1 + B_0^2 + m_e/m_i} = 0.116863$, $\Omega_{ci} = 0.12$, $\omega_{pe} = 5.0$, $k_x = \pi/8 = 0.392699\,d_i^{-1}$, $k_y = l\pi/4$ ($l \in \{1,2,3\}$), $\omega_A = k_x v_A = 0.045892 = 0.382\,\Omega_{ci}$.
- Initial counterpropagating oblique modes ($s \in \{-1, +1\}$) with imbalance-weighted amplitudes $a_s = 0.12\sqrt{1 + s\,\mathrm{imb}}\,B_0$:
  $$\delta B_z = \sum_{l=1}^3\sum_{s=\pm 1} a_s\cos(l k_y y + s k_x x + 2.13 l s + 0.38\,\mathrm{rep}), \qquad v_z = \sum_{l,s} s\,a_s\cos(\cdots), \qquad E_y^{\text{unproj}} = -B_0 v_z.$$
  Because $a_+^2 + a_-^2 = 2(0.12 B_0)^2$ is independent of `imb` and the $+k_x$ and $-k_x$ modes are Fourier-orthogonal, $E_b(0)$, $E_{b,\text{wave}}(0)$, $E_{e,\text{unproj}}(0)$, $E_{e,\text{proj}}(0)$, and $\langle|\nabla\times\delta\mathbf{B}|^2\rangle$ are strictly independent of `imb`.
- Control matrix: `8` regimes × `2` particle counts (`ppc ∈ {16, 32}`, alternating by `rep % 2`) × `32` realizations = **512 runs**, evolved to $t_{\text{end}} = 133.32 \approx L_x/B_0$ (`3,333` steps, `33` snapshots).

Verified invariants across **512/512 complete runs (`failed = 0`, `16,896` snapshots, zero `NaN`/`Inf`)**:
- `max_gauss = 9.6974e-19`, `max_divB = 2.5798e-18` (projected filtered-source spectral equations; not exact trajectory continuity).
- `max |Etot - (Eb + Ee + Ek_i + Ek_e)| = 5.2000e-11`.
- `max |random - (kinetic - bulk)| = 1.0000e-11`.
- `max |sum(spectrum) - 1.0| = 2.0908e-08` (80 bins, uniform unit density).
- `max |P(t) - P(0)|_2 = 9.8103e-06`.
- Exact analytic initial energies:
  - $E_b(0) = \frac{1}{2}B_0^2 + \frac{3}{2}a^2 = 0.007511040$ (`max_err = 0.000e+00`, $E_{b,\text{wave}} = 3.1104\times 10^{-4}$).
  - Unprojected $E_{e,\text{unproj}}(0) = \frac{1}{2}B_0^2(3a^2) = 4.478976\times 10^{-6}$; after Helmholtz projection $\mathbf{E}_k \leftarrow \mathbf{E}_k - \hat{\mathbf{k}}(\hat{\mathbf{k}}\cdot\mathbf{E}_k)$, mode retention $\frac{1}{3}\sum_{l=1}^3 1/(1+4l^2) = 0.095284$ (**`90.4716%` stripped**), yielding $E_{e,\text{proj}}(0) = 4.267725940\times 10^{-7}$ (`max_err = 4.134e-17`).
  - Analytic initial Elsasser balance $(E_+ - E_-)/(E_+ + E_-) = \mathrm{imb}$ with $E_+ + E_- = 2 E_{b,\text{wave}} = 6.2208\times 10^{-4}$; observed `Ep0 + Em0 = 6.0410e-4` (`beta = 0.05`) / `6.0377e-4` (`beta = 0.20`), and `max |σ_c(0) − imb| = 0.0082` across all 512 runs due to corner-evaluated $v_z$, Gaussian filtering, and thermal $1/\gamma$ factors.

---

## 3. Complete 16-Stratum Archive Results, `1/ppc → 0` Extrapolation, and Time Dependence

All ratios below ($\Delta E_{k,i}/\Delta E_{k,e}$ and $\Delta E_{\text{rand},i}/\Delta E_{\text{rand},e}$) are **cumulative single-time endpoint ratios at $t_f = 133.32$**, **not** steady-state irreversible heating-rate ratios $Q_i/Q_e$.

| `c` | $\beta$ | `imb` | `ppc` | $\Delta E_b$ | $\Delta E_e$ | $\Delta E_{\text{tot}}$ | $\Delta E_{\text{tot}}/|\Delta E_b|$ | $\Delta E_{k,i}$ | $\Delta E_{k,e}$ | $\Delta E_{k,i}/\Delta E_{k,e}(t_f)$ | $\Delta E_{\text{rand},i}/\Delta E_{\text{rand},e}(t_f)$ | $\sigma_c(0)$ | $\sigma_c(t_f)$ | $\int J_e\!\cdot\!E\,dt$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.05 | 0.0 | 16 | -1.968e-04 | +1.640e-05 | +1.543e-05 | 7.84% | +2.884e-05 | +1.670e-04 | 0.1726 | 0.8315 | -0.0024 | -0.0256 | -1.494e-03 |
| 0 | 0.05 | 0.0 | 32 | -1.972e-04 | +1.526e-05 | +8.385e-06 | 4.25% | +3.484e-05 | +1.555e-04 | 0.2241 | 0.9033 | -0.0024 | -0.0218 | -1.452e-03 |
| 1 | 0.05 | 0.4 | 16 | -1.981e-04 | +1.622e-05 | +1.515e-05 | 7.65% | +3.044e-05 | +1.666e-04 | 0.1827 | 0.8672 | +0.3952 | +0.1564 | -1.241e-03 |
| 1 | 0.05 | 0.4 | 32 | -1.987e-04 | +1.503e-05 | +8.249e-06 | 4.15% | +3.610e-05 | +1.558e-04 | 0.2317 | 0.9404 | +0.3952 | +0.1616 | -1.214e-03 |
| 2 | 0.05 | 0.7 | 16 | -2.026e-04 | +1.607e-05 | +1.520e-05 | 7.50% | +3.473e-05 | +1.670e-04 | 0.2080 | 0.9380 | +0.6933 | +0.3189 | -1.330e-03 |
| 2 | 0.05 | 0.7 | 32 | -2.031e-04 | +1.479e-05 | +8.310e-06 | 4.09% | +4.113e-05 | +1.555e-04 | 0.2646 | 1.0238 | +0.6933 | +0.3261 | -1.355e-03 |
| 3 | 0.05 | 0.9 | 16 | -2.082e-04 | +1.615e-05 | +1.526e-05 | 7.33% | +4.094e-05 | +1.664e-04 | 0.2460 | 1.0206 | +0.8921 | +0.4563 | -1.537e-03 |
| 3 | 0.05 | 0.9 | 32 | -2.088e-04 | +1.504e-05 | +8.335e-06 | 3.99% | +4.735e-05 | +1.548e-04 | 0.3059 | 1.1114 | +0.8921 | +0.4641 | -1.544e-03 |
| 4 | 0.20 | 0.0 | 16 | -2.133e-04 | +1.814e-05 | +1.396e-05 | 6.54% | +4.750e-05 | +1.616e-04 | 0.2939 | 1.5846 | -0.0024 | -0.0002 | -1.547e-03 |
| 4 | 0.20 | 0.0 | 32 | -2.115e-04 | +1.441e-05 | +7.209e-06 | 3.41% | +5.246e-05 | +1.519e-04 | 0.3455 | 1.6777 | -0.0024 | +0.0001 | -1.528e-03 |
| 5 | 0.20 | 0.4 | 16 | -2.136e-04 | +1.812e-05 | +1.405e-05 | 6.58% | +4.879e-05 | +1.607e-04 | 0.3037 | 1.6133 | +0.3952 | +0.1975 | -1.509e-03 |
| 5 | 0.20 | 0.4 | 32 | -2.124e-04 | +1.424e-05 | +7.130e-06 | 3.36% | +5.419e-05 | +1.511e-04 | 0.3586 | 1.7083 | +0.3952 | +0.2089 | -1.473e-03 |
| 6 | 0.20 | 0.7 | 16 | -2.151e-04 | +1.795e-05 | +1.425e-05 | 6.62% | +5.169e-05 | +1.597e-04 | 0.3236 | 1.6729 | +0.6933 | +0.3544 | -1.510e-03 |
| 6 | 0.20 | 0.7 | 32 | -2.132e-04 | +1.420e-05 | +7.215e-06 | 3.38% | +5.612e-05 | +1.501e-04 | 0.3738 | 1.7679 | +0.6933 | +0.3824 | -1.459e-03 |
| 7 | 0.20 | 0.9 | 16 | -2.161e-04 | +1.761e-05 | +1.410e-05 | 6.52% | +5.445e-05 | +1.582e-04 | 0.3443 | 1.7471 | +0.8921 | +0.4739 | -1.462e-03 |
| 7 | 0.20 | 0.9 | 32 | -2.147e-04 | +1.408e-05 | +7.238e-06 | 3.37% | +5.917e-05 | +1.487e-04 | 0.3979 | 1.8449 | +0.8921 | +0.5144 | -1.358e-03 |

### Linear `1/ppc → 0` Extrapolation at Fixed Endpoint $t_f = 133.32$ ($f(0) = 2f(32) - f(16)$)

*(The quoted `±` standard errors and linear `1/ppc → 0` extrapolations reflect only cross-realization sampling variance across `ppc ∈ {16, 32}` at fixed endpoint $t_f = 133.32$. They do **not** cover the large intermediate-time oscillations, sign reversals, or non-stationarity documented immediately below.)*

| `c` | $\beta$ | $\beta_e$ | `imb` | $\Delta x/\lambda_{De}$ | $v_{\text{th},e}/v_A$ | $\Delta E_{\text{tot}}(16)/\Delta E_{\text{tot}}(32)$ | $\Delta E_{k,i}(32-16)$ ($z$) | $\Delta E_{k,e}(32-16)$ ($z$) | $(\Delta E_{k,i}/\Delta E_{k,e})_{t_f,0}$ | $(\Delta E_{\text{rand},i}/\Delta E_{\text{rand},e})_{t_f,0}$ | $\sigma_c(t_f)_0$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.05 | 0.025 | 0.0 | 9.32 | 0.812 | 1.8404 | +6.003e-06 (+9.7σ) | -1.156e-05 (-28.3σ) | 0.2838 ± 0.0067 | 0.9826 ± 0.0091 | -0.0179 ± 0.0045 |
| 1 | 0.05 | 0.025 | 0.4 | 9.32 | 0.812 | 1.8370 | +5.660e-06 (+7.4σ) | -1.076e-05 (-28.3σ) | 0.2879 ± 0.0086 | 1.0204 ± 0.0080 | +0.1667 ± 0.0047 |
| 2 | 0.05 | 0.025 | 0.7 | 9.32 | 0.812 | 1.8293 | +6.400e-06 (+7.7σ) | -1.155e-05 (-30.4σ) | 0.3303 ± 0.0094 | 1.1189 ± 0.0072 | +0.3333 ± 0.0046 |
| 3 | 0.05 | 0.025 | 0.9 | 9.32 | 0.812 | 1.8312 | +6.405e-06 (+10.3σ) | -1.161e-05 (-33.2σ) | 0.3754 ± 0.0074 | 1.2119 ± 0.0081 | +0.4719 ± 0.0038 |
| 4 | 0.20 | 0.100 | 0.0 | 4.66 | 1.624 | 1.9359 | +4.963e-06 (+7.8σ) | -9.771e-06 (-17.9σ) | 0.4041 ± 0.0076 | 1.7650 ± 0.0102 | +0.0004 ± 0.0026 |
| 5 | 0.20 | 0.100 | 0.4 | 4.66 | 1.624 | 1.9707 | +5.401e-06 (+7.9σ) | -9.563e-06 (-24.7σ) | 0.4210 ± 0.0078 | 1.7970 ± 0.0084 | +0.2203 ± 0.0026 |
| 6 | 0.20 | 0.100 | 0.7 | 4.66 | 1.624 | 1.9746 | +4.425e-06 (+6.4σ) | -9.600e-06 (-22.6σ) | 0.4309 ± 0.0080 | 1.8565 ± 0.0099 | +0.4104 ± 0.0023 |
| 7 | 0.20 | 0.100 | 0.9 | 4.66 | 1.624 | 1.9481 | +4.723e-06 (+8.6σ) | -9.463e-06 (-22.7σ) | 0.4589 ± 0.0068 | 1.9360 ± 0.0104 | +0.5549 ± 0.0022 |

### Intermediate-Time Oscillation of $\Delta E_{k,i}(t)/\Delta E_{k,e}(t)$ and Non-Monotonic $E_-(t)$ (`ppc = 32` Ensemble Means)

In all eight archived `ppc = 32` ensemble means (`n = 32` runs per regime), $\Delta E_{k,e}(t) > 0$ at every snapshot $t > 0$, yet $\Delta E_{k,i}(t)$ oscillates across zero, driving $\Delta E_{k,i}(t)/\Delta E_{k,e}(t)$ negative multiple times before $t_f = 133.32$. Likewise, $E_-(t)$ is **non-monotonic** for `imb ≥ 0.7`, peaking near $t \approx 58\text{–}63$ before decaying significantly prior to $t_f$:

| `c` | $\beta$ | `imb` | `#(t>0, ratio<0)` | `dEk_i/dEk_e` ($t>0$) `[min@t, max@t]` | `dEk_i/dEk_e` ($t\ge 60$) `[min@t, max@t]` | End ($133.32$) | $E_-(0)$ | $E_-$ peak@`t` | $E_-$ min after peak@`t` | $E_-(t_f)$ (`end/0`) |
|---:|---:|---:|---:|---|---|---:|---:|---|---|---:|
| 0 | 0.05 | 0.0 | 10 | `[-0.3520@79.16, +0.5809@12.52]` | `[-0.3520@79.16, +0.2828@62.52]` | +0.2241 | 3.028e-04 | 3.028e-04@0.00 | 1.630e-04@133.32 | 1.630e-04 (0.538×) |
| 1 | 0.05 | 0.4 | 10 | `[-0.3545@79.16, +0.5097@12.52]` | `[-0.3545@79.16, +0.2844@62.52]` | +0.2317 | 1.827e-04 | 1.832e-04@8.32 | 1.314e-04@112.48 | 1.317e-04 (0.721×) |
| 2 | 0.05 | 0.7 | 10 | `[-0.3543@79.16, +0.4351@12.52]` | `[-0.3543@79.16, +0.2955@62.52]` | +0.2646 | 9.263e-05 | 1.314e-04@62.52 | 9.764e-05@116.68 | 1.025e-04 (1.106×) |
| 3 | 0.05 | 0.9 | 11 | `[-0.3456@79.16, +0.3818@12.52]` | `[-0.3456@79.16, +0.3339@120.84]` | +0.3059 | 3.259e-05 | 1.036e-04@62.52 | 7.253e-05@116.68 | 7.866e-05 (2.414×) |
| 4 | 0.20 | 0.0 | 4 | `[-0.1196@4.16, +0.7115@16.68]` | `[-0.0807@75.00, +0.3455@133.32]` | +0.3455 | 3.026e-04 | 3.026e-04@0.00 | 1.189e-04@133.32 | 1.189e-04 (0.393×) |
| 5 | 0.20 | 0.4 | 4 | `[-0.1276@4.16, +0.6246@16.68]` | `[-0.0730@75.00, +0.3586@133.32]` | +0.3586 | 1.826e-04 | 1.826e-04@0.00 | 9.324e-05@133.32 | 9.324e-05 (0.511×) |
| 6 | 0.20 | 0.7 | 4 | `[-0.1322@4.16, +0.5624@16.68]` | `[-0.0440@75.00, +0.3884@108.32]` | +0.3738 | 9.257e-05 | 1.204e-04@58.32 | 6.925e-05@120.84 | 7.123e-05 (0.769×) |
| 7 | 0.20 | 0.9 | 2 | `[-0.1345@4.16, +0.5350@16.68]` | `[-0.0059@75.00, +0.4401@108.32]` | +0.3979 | 3.257e-05 | 1.070e-04@62.52 | 4.852e-05@120.84 | 5.482e-05 (1.683×) |

*(For completeness, ensemble-mean $\Delta E_{\text{rand},i}(t)/\Delta E_{\text{rand},e}(t)$ at `ppc = 32` is also negative at one early snapshot in every regime — `t = 4.16` at $\beta = 0.05$ and `t = 8.32` at $\beta = 0.20$ — then stays positive for $t \ge 60$ within `[0.821, 1.845]`, still drifting upward and carrying `dBulk_s` shot-noise bias; it is therefore likewise not a steady-state $Q_i/Q_e$ measurement.)*

Key archive observations:
1. Unlike `PC-755`'s $T_i/T_e = 3$ regimes (`75–89σ` inter-species thermal equilibration), `PC-4227` has $T_i/T_e = 1$, so the `32 − 16` shift is smaller (`+6.4σ to +10.3σ` ions, `-17.9σ to -33.2σ` electrons) and does **not** reverse the monotonic ordering of the *endpoint* ratio $\Delta E_{k,i}/\Delta E_{k,e}(t_f)$ with `beta` or `imb`. Fixed-endpoint `1/ppc → 0` extrapolation raises $\Delta E_{k,i}/\Delta E_{k,e}(t_f)$ by **`+0.056 to +0.070`** (`+15–32%`) above raw `ppc = 32` across all 8 regimes — however, this extrapolation and its `±` SE apply only to the fixed `t = 133.32` snapshot and do not account for the intermediate-time oscillations and sign reversals above.
2. At `beta = 0.05` (`dx/λ_De = 9.32`), `dEtot(16)/dEtot(32) = 1.829–1.840` (extrapolated floor `+1.34e-6` to `+1.42e-6`), reflecting under-resolved Debye-length self-heating; at `beta = 0.20` (`dx/λ_De = 4.66`), `dEtot(16)/dEtot(32) = 1.936–1.975`.
3. In the archive at `ppc = 32`, $E_-(t)$ evolves **non-monotonically** at moderate-to-strong imbalance: `c = 2` peaks at `1.314e-4` (`t = 62.52`, `1.419×`) before falling to `9.764e-5` (`t = 116.68`) and ending at `1.025e-4` (`1.106×`); `c = 3` peaks at **`1.036e-4`** (`t = 62.52`, `3.178×`) before falling to `7.253e-5` (`t = 116.68`) and ending at **`7.866e-5`** (`2.414×`); `c = 6` peaks at `1.204e-4` (`t = 58.32`, `1.301×`) before falling to `6.925e-5` (`t = 120.84`) and ending at `7.123e-5` (`0.769×`); and `c = 7` peaks at **`1.070e-4`** (`t = 62.52`, `3.285×`) before falling to `4.852e-5` (`t = 120.84`) and ending at **`5.482e-5`** (`1.683×`). Meanwhile, `σ_c` drops from `+0.8921` to `+0.4641` (`c=3`) and `+0.5144` (`c=7`) with large temporal oscillations (e.g., `c=7, ppc=32`: `+0.3389` at `t=66.68` vs `+0.5824` at `t=100.00`).

---

## 4. Zero-Wave Thermal Controls (`64 × 32`, $\tau = 1$, `t = 133.32`)

Uniform thermal plasmas ($\delta\mathbf{B}=0$, $\mathbf{E}=0$, $\mathbf{v}_0=0$) at identical `dx = 0.125`, `dt = 0.04`, `B0 = 0.12`, `m_i/m_e = 25`, `tau = 1`:

| $\beta$ | `ppc` | $\Delta E_{\text{tot}}$ | $\Delta E_{k,i}$ | $\Delta E_{k,e}$ | $\Delta E_e$ | $\Delta E_b$ | $\Delta E_{\text{bulk},i}$ | $\Delta E_{\text{bulk},e}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 16 | +1.446e-05 | +6.683e-07 | +1.031e-05 | +3.050e-06 | +4.302e-07 | +7.530e-06 | +8.374e-06 |
| 0.05 | 32 | +6.794e-06 | +5.634e-07 | +4.811e-06 | +1.212e-06 | +2.074e-07 | +3.761e-06 | +4.157e-06 |
| 0.05 | 64 | +3.552e-06 | +1.722e-07 | +2.568e-06 | +7.183e-07 | +9.407e-08 | +1.826e-06 | +2.043e-06 |
| 0.05 | 128 | +1.783e-06 | +1.404e-07 | +1.245e-06 | +3.482e-07 | +4.991e-08 | +9.251e-07 | +9.443e-07 |
| 0.20 | 16 | +1.366e-05 | +1.734e-06 | +2.205e-06 | +6.750e-06 | +2.969e-06 | +2.944e-05 | +2.677e-05 |
| 0.20 | 32 | +6.774e-06 | +9.072e-07 | +6.348e-07 | +3.752e-06 | +1.480e-06 | +1.507e-05 | +1.276e-05 |
| 0.20 | 64 | +3.450e-06 | -1.654e-07 | +1.233e-06 | +1.627e-06 | +7.549e-07 | +7.205e-06 | +6.503e-06 |
| 0.20 | 128 | +1.714e-06 | +4.267e-08 | +5.727e-07 | +7.342e-07 | +3.644e-07 | +3.716e-06 | +3.329e-06 |

These controls do **not** explain every `1/ppc` artifact in the `PC-4227` archive. While they reproduce several baseline finite-size macroparticle collision effects (Okuda & Birdsall 1970) — global `dEtot`, low-$\beta$ electron-dominated self-heating share, and CIC bulk-velocity shot noise — they fail badly on the archive's ion and electron kinetic `32 − 16` shifts (and diverge in sign on several wave-coupled channels):

| $\beta$ | Quantity (`32 − 16`) | Thermal `64 × 32` | Archive `128 × 64` range (`imb ∈ [0, 0.9]`) | Match? |
|---:|---|---:|---|---|
| 0.05 | $\Delta E_{\text{tot}}$ | `-7.666e-06` | `[-7.047e-06, -6.892e-06]` | Close (`1.83–1.84×` vs `2.13×`) |
| 0.05 | $\Delta E_{k,i}$ | **`-1.049e-07`** | **`[+5.660e-06, +6.405e-06]`** | **No** (opposite sign, `54–61×` larger) |
| 0.05 | $\Delta E_{k,e}$ | **`-5.501e-06`** | **`[-1.161e-05, -1.076e-05]`** | **No** (`~2×` smaller in thermal control) |
| 0.05 | $\Delta E_e$ | `-1.838e-06` | `[-1.285e-06, -1.108e-06]` | Order-of-magnitude (`~1.5×` larger) |
| 0.05 | $\Delta E_{\text{bulk},i}$ | `-3.769e-06` | `[+8.498e-07, +1.776e-06]` | **No** (opposite sign) |
| 0.05 | $\Delta E_{\text{bulk},e}$ | `-4.216e-06` | `[-4.905e-06, -4.482e-06]` | Close |
| 0.05 | $\Delta E_{\text{rand},e}$ | `-1.285e-06` | `[-7.129e-06, -6.021e-06]` | **No** (`~5×` smaller in thermal control) |
| 0.20 | $\Delta E_{\text{tot}}$ | `-6.883e-06` | `[-7.031e-06, -6.747e-06]` | Close |
| 0.20 | $\Delta E_{k,i}$ | **`-8.264e-07`** | **`[+4.425e-06, +5.401e-06]`** | **No** (opposite sign, `5–7×` larger) |
| 0.20 | $\Delta E_{k,e}$ | **`-1.570e-06`** | **`[-9.771e-06, -9.463e-06]`** | **No** (`~6×` smaller in thermal control) |
| 0.20 | $\Delta E_e$ | `-2.998e-06` | `[-3.882e-06, -3.527e-06]` | Close (`~20%` smaller) |
| 0.20 | $\Delta E_b$ | `-1.488e-06` | `[+1.123e-06, +1.895e-06]` | **No** (opposite sign) |
| 0.20 | $\Delta E_{\text{bulk},i}$ | `-1.437e-05` | `[-1.568e-05, -1.387e-05]` | Close |
| 0.20 | $\Delta E_{\text{bulk},e}$ | `-1.401e-05` | `[-1.403e-05, -1.397e-05]` | Close (`0.3%`) |
| 0.20 | $\Delta E_{\text{rand},e}$ | `+1.244e-05` | `[+4.227e-06, +4.506e-06]` | Sign matches, `~2.8×` larger |

- **What zero-wave controls reproduce:** `dEtot` halves cleanly on every doubling of `ppc` and matches archive `dEtot` (`+1.526e-5` / `+8.320e-6` mean at `beta = 0.05`, `+1.409e-5` / `+7.198e-6` mean at `beta = 0.20`). At `beta = 0.05` (`dx/λ_De = 9.32`), `~71%` of thermal `dEtot` enters electrons (`dEke = +1.031e-5 → +4.811e-6`). At `beta = 0.20`, `dEe(16) − dEe(32) = +2.998e-6` vs archive `+3.527e-6 to +3.882e-6`, and CIC bulk-velocity shot noise follows $\langle E_{\text{bulk},s}\rangle_{\text{noise}} \approx \frac{2}{3}T_s/\mathrm{ppc}$ (since $\int_0^1 [(1-x)^2+x^2]\,dx = 2/3$ gives $\sum w^2 = (2/3)^2/\mathrm{ppc}$ in 2D): at `beta = 0.20` ($T_s = 7.2\times 10^{-4}$), $\frac{2}{3}T_s(1/16 - 1/32) = 1.500\times 10^{-5}$, matching thermal control `dBi(16)−dBi(32) = +1.437e-5`, `dBe(16)−dBe(32) = +1.401e-5`, and archive `dBe(16)−dBe(32) = +1.397e-5 to +1.403e-5` (`0.3%`). Because the drop in `dBulk_e` (`-1.40e-5`) exceeds the drop in `dEk_e` (`-9.46e-6` to `-9.77e-6`), the archive's `dRand_e(32) − dRand_e(16)` flips sign to positive (`+4.23e-6 to +4.51e-6`).
- **What zero-wave controls do NOT explain:** the archive's **positive** ion kinetic shift (`+4.425e-6` to `+6.405e-6` vs thermal `-1.049e-7` and `-8.264e-7`), its much **larger** negative electron kinetic shift (`-9.463e-6` to `-1.161e-5` vs thermal `-5.501e-6` and `-1.570e-6`), and the opposite-sign shifts in `dBulk_i` (`β = 0.05`) and `dEb` (`β = 0.20`). These gaps indicate that `1/ppc` artifacts in the wave archive involve substantial wave–particle / noise–wave coupling beyond additive zero-wave thermal self-heating (and the controls used a single realization on a smaller `64 × 32` grid).

---

## 5. Patched Solver (`solve_fixed.cpp.gz`) Verification on `PC-004227`

`data/solve_fixed.cpp.gz` initializes `J_e = curl(δB)` (`v_e = (-∂_y δB_z, +∂_x δB_z, v_z)`), electron charge weight `w_e = (1 - div E)/ppc` with filtered-`ρ` `E_L` reconstruction, Hall `E_z = +B0 ∂_x δB_z`, exact Lorentz-boosted wave velocities at particle positions `r`, and per-step Boris `work_exact` (`work_epar`, `work_eperp`).

### Early-Transient Ablation — All 8 Controls (`128 × 64`, `ppc = 32`, `rep = 1`)

Analytic step-1 `J = 0` Ampère displacement loss $-\frac{1}{2}\langle|\nabla\times\delta\mathbf{B}|^2\rangle\Delta t^2 = -1.5093\times 10^{-6}$ matches every single `orig` run (`-1.502e-6`, `0.5%`):

| `c` | $\beta$ | `imb` | $\sigma_c(0)$ orig | $\sigma_c(0)$ fixed | `dEb(0.04)` orig | `dEb(0.04)` fixed | Ratio | `dEb(0.40)` orig | `dEb(0.40)` fixed | Ratio | `dEk_e(0.40)` orig | `dEk_e(0.40)` fixed | Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.05 | 0.0 | -0.0027 | +0.0000 | -1.502e-06 | -6.144e-08 | 24.5× | -8.975e-05 | -4.459e-06 | 20.1× | +5.235e-05 | +3.363e-06 | 15.6× |
| 1 | 0.05 | 0.4 | +0.3950 | +0.3999 | -1.502e-06 | -6.163e-08 | 24.4× | -8.970e-05 | -4.486e-06 | 20.0× | +5.237e-05 | +3.364e-06 | 15.6× |
| 2 | 0.05 | 0.7 | +0.6932 | +0.6998 | -1.502e-06 | -6.185e-08 | 24.3× | -8.967e-05 | -4.548e-06 | 19.7× | +5.237e-05 | +3.337e-06 | 15.7× |
| 3 | 0.05 | 0.9 | +0.8921 | +0.8997 | -1.502e-06 | -6.205e-08 | 24.2× | -8.966e-05 | -4.616e-06 | 19.4× | +5.237e-05 | +3.305e-06 | 15.8× |
| 4 | 0.20 | 0.0 | -0.0027 | +0.0000 | -1.502e-06 | -7.895e-08 | 19.0× | -9.046e-05 | -5.637e-06 | 16.0× | +5.184e-05 | +4.701e-06 | 11.0× |
| 5 | 0.20 | 0.4 | +0.3950 | +0.3999 | -1.502e-06 | -7.912e-08 | 19.0× | -9.041e-05 | -5.661e-06 | 16.0× | +5.187e-05 | +4.707e-06 | 11.0× |
| 6 | 0.20 | 0.7 | +0.6932 | +0.6998 | -1.502e-06 | -7.933e-08 | 18.9× | -9.038e-05 | -5.720e-06 | 15.8× | +5.188e-05 | +4.685e-06 | 11.1× |
| 7 | 0.20 | 0.9 | +0.8921 | +0.8997 | -1.502e-06 | -7.953e-08 | 18.9× | -9.036e-05 | -5.785e-06 | 15.6× | +5.188e-05 | +4.658e-06 | 11.1× |

*(Note: at `t = 16.00`, `beta = 0.05` `fixed` runs have `dEk_e ≈ -0.6e-6` slightly negative while `dEk_i ≈ +7.9e-5`, so the signed ratio diverges across zero; at `beta = 0.20`, `dEk_i/dEk_e(16)` jumps from `0.460–0.531` to `4.367–4.603`.)*

### Full `t = 133.32` Single-Run Comparison — Corner Regimes (`ppc = 32, rep = 1`, `fixed` vs exact archived `orig`)

*(Single-run endpoint values at $t_f = 133.32$, not ensemble means or steady-state $Q_i/Q_e$.)*

| `c` ($\beta$, `imb`) | Run | $\Delta E_b$ | $\Delta E_e$ | $\Delta E_{\text{tot}}$ (`%`) | $\Delta E_{k,i}$ | $\Delta E_{k,e}$ | `dKi/dKe` (`t_f`) | `dRi/dRe` (`t_f`) | $\Delta E_{\text{bulk},e}$ | $E_-(t_f)/E_-(0)$ | $\sigma_c(t_f)$ | $\int J_e\!\cdot\!E\,dt$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` (0.05, 0.0) | orig | -1.999e-04 | +1.524e-05 | +8.290e-06 (4.15%) | +3.730e-05 | +1.557e-04 | 0.240 | 0.912 | +1.933e-05 | 0.53× | -0.0273 | -1.323e-03 |
| `0` (0.05, 0.0) | **fixed** | -1.784e-04 | **+7.894e-07** | +7.314e-06 (4.10%) | +6.364e-05 | +1.213e-04 | **0.525** | **1.085** | -1.912e-05 | 0.57× | -0.0262 | +7.979e-05 |
| `3` (0.05, 0.9) | orig | -2.111e-04 | +1.541e-05 | +8.767e-06 (4.15%) | +5.165e-05 | +1.528e-04 | 0.338 | 1.123 | +1.475e-05 | 2.49× | +0.4514 | -1.588e-03 |
| `3` (0.05, 0.9) | **fixed** | -1.854e-04 | **-5.053e-08** | +7.236e-06 (3.90%) | +7.092e-05 | +1.218e-04 | **0.582** | **1.252** | -2.412e-05 | **2.79×** | +0.4630 | +2.569e-05 |
| `4` (0.20, 0.0) | orig | -2.117e-04 | +1.319e-05 | +7.260e-06 (3.43%) | +5.396e-05 | +1.518e-04 | 0.355 | 1.688 | +2.252e-05 | 0.40× | -0.0087 | -1.678e-03 |
| `4` (0.20, 0.0) | **fixed** | -2.029e-04 | **+9.425e-07** | +6.865e-06 (3.38%) | +9.311e-05 | +1.157e-04 | **0.805** | **1.899** | -1.867e-05 | 0.42× | -0.0137 | -1.739e-05 |
| `7` (0.20, 0.9) | orig | -2.178e-04 | +1.357e-05 | +6.743e-06 (3.10%) | +6.210e-05 | +1.488e-04 | 0.417 | 1.849 | +2.075e-05 | 1.69× | +0.5118 | -1.212e-03 |
| `7` (0.20, 0.9) | **fixed** | -2.039e-04 | **+8.830e-07** | +6.844e-06 (3.36%) | +9.803e-05 | +1.119e-04 | **0.876** | **2.074** | -1.882e-05 | **2.00×** | +0.5007 | -4.310e-05 |

Three major conclusions follow directly from this table:
1. **Electron-channel energy match vs. unexplained ion gain in the endpoint-ratio shift:** the missing initial electron current kinetic energy required by $\mathbf{J}_e = \nabla\times\delta\mathbf{B}$ is
   $$\Delta E_{k,e}^{\text{init}} = \frac{m_e}{2}\langle|\nabla\times\delta\mathbf{B}|^2\rangle = 0.02 \times 1.8866\times 10^{-3} = 3.7733\times 10^{-5}.$$
   This energy-matching claim applies **strictly to the electron channel**, where `orig − fixed` gives $\Delta(\Delta E_{\text{bulk},e}) = +3.845\times 10^{-5}, +3.887\times 10^{-5}, +4.119\times 10^{-5}, +3.958\times 10^{-5}$ (`+1.9–9.2%` above $3.7733\times 10^{-5}$) and $\Delta(\Delta E_{k,e}) = +3.441\times 10^{-5}, +3.105\times 10^{-5}, +3.615\times 10^{-5}, +3.698\times 10^{-5}$ (**`8.8%, 17.7%, 4.2%, 2.0%` below** $3.7733\times 10^{-5}$, i.e., `2–18%` below; at $t = 0$ itself, $E_{k,e,\text{fixed}} - E_{k,e,\text{orig}} = +3.814\times 10^{-5}$ to $+3.892\times 10^{-5}$). It does **not** directly explain the full **`1.72×–2.26×`** increase in the single-run endpoint ratio $\Delta E_{k,i}/\Delta E_{k,e}(t_f)$, which factorizes exactly as
   $$\frac{(\Delta E_{k,i}/\Delta E_{k,e})_{\text{fixed}}}{(\Delta E_{k,i}/\Delta E_{k,e})_{\text{orig}}} = \underbrace{\frac{\Delta E_{k,i,\text{fixed}}}{\Delta E_{k,i,\text{orig}}}}_{\text{ion factor}} \times \underbrace{\frac{\Delta E_{k,e,\text{orig}}}{\Delta E_{k,e,\text{fixed}}}}_{\text{electron factor}}:$$

   | `c` ($\beta$, `imb`) | `dEk_i` (`fixed − orig`) | Ion factor | `dEk_e` (`orig − fixed`) | vs. $3.7733\times 10^{-5}$ | `dBulk_e` (`orig − fixed`) | Electron factor | Total ratio factor (`orig → fixed`) | Log share (i / e) |
   |---|---:|---:|---:|---:|---:|---:|---|---:|
   | `0` (0.05, 0.0) | `+2.634e-05` (+70.6%) | **1.71×** (`1.706×`) | `+3.441e-05` | `-8.81%` | `+3.845e-05` (`+1.90%`) | **1.28×** (`1.284×`) | **2.19×** (`0.240 → 0.525`) | 68.1% / 31.9% |
   | `3` (0.05, 0.9) | `+1.927e-05` (+37.3%) | **1.37×** (`1.373×`) | `+3.105e-05` | `-17.72%` | `+3.887e-05` (`+3.00%`) | **1.25×** (`1.255×`) | **1.72×** (`0.338 → 0.582`, **not** `>2×`) | 58.3% / 41.7% |
   | `4` (0.20, 0.0) | `+3.915e-05` (+72.6%) | **1.73×** (`1.726×`) | `+3.615e-05` | `-4.19%` | `+4.119e-05` (`+9.16%`) | **1.31×** (`1.313×`) | **2.26×** (`0.355 → 0.805`) | 66.7% / 33.3% |
   | `7` (0.20, 0.9) | `+3.593e-05` (+57.9%) | **1.58×** (`1.579×`) | `+3.698e-05` | `-2.00%` | `+3.958e-05` (`+4.89%`) | **1.33×** (`1.331×`) | **2.10×** (`0.417 → 0.876`) | 61.5% / 38.5% |

   The electron gain alone accounts for only **`1.28×, 1.25×, 1.31×, 1.33×`** (`31.9–41.7%` of $\ln$-ratio shift), whereas the larger **ion** gain (`+1.927e-5` to `+3.915e-5`, or `+37.3–72.6%`) contributes **`1.71×, 1.37×, 1.73×, 1.58×`** (`58.3–68.1%` of $\ln$-ratio shift — the dominant factor in all four corners). Likewise, `dRe` changes by only `+2.0–5.7%` (`+2.601e-6` to `+7.819e-6`) while `dRi` rises `+14.4–22.5%` (`+2.761e-5` to `+3.683e-5`). This larger ion kinetic-energy gain is **not yet explained**: at $t = 0$, $E_{k,i,\text{fixed}} - E_{k,i,\text{orig}}$ is only `+2.10e-7` to `+3.30e-7`, and we have not performed single-fix ablations (separating $\mathbf{J}_e = \nabla\times\delta\mathbf{B}$, charge weight / filtered $\mathbf{E}_L$, Hall $E_z$, and Lorentz-boosted wave velocities) or time-resolved ion-heating diagnostics to isolate why the patched single runs transfer more energy into ions. *(In the local time series of these single patched runs, $\Delta E_{k,i}(t)/\Delta E_{k,e}(t)$ still oscillates substantially after `t = 60`: `c = 0` spans `-0.138` to `+0.733`, `c = 3` spans `-0.114` to `+0.778`, `c = 4` spans `+0.233` to `+0.867`, and `c = 7` spans `+0.357` to `+1.027`, with negative `dEk_e` near `t = 8–16` at $\beta = 0.05$.)*
2. **Imbalance decay persists in single-run patched tests (mechanism remains a hypothesis):** in these single-run (`rep = 1, ppc = 32`) `fixed` tests, endpoint $E_-(t_f)/E_-(0)$ still reaches **`2.79×`** at `c = 3` (`3.034e-5 → 8.467e-5`) and **`2.00×`** at `c = 7` (`3.032e-5 → 6.051e-5`), driving endpoint $\sigma_c: +0.8997 \to +0.4630$ / $+0.5007$. As in the archive, this growth is **non-monotonic** in the local full-run time series: `c = 3` peaks near `1.228e-4` (`t = 62.48`) before declining to `7.627e-5` (`t = 116.64`) and ending at `8.467e-5`, and `c = 7` peaks near `1.284e-4` (`t = 58.32`) before declining to `5.628e-5` (`t = 120.84`) and ending at `6.051e-5`. Thus, removing the two tested initialization defects does not eliminate imbalance decay in these single runs. Dispersive reflection/conversion and nonlinear coupling of mildly oblique ($k_\parallel/k_\perp = 0.167–0.5$), high-frequency ($\omega_A/\Omega_{ci} = 0.382$), low-$m_i/m_e$ decaying modes are a **hypothesis** consistent with this behavior, not a demonstrated conclusion (we did not perform mode-resolved wave decomposition, mass-ratio scans, or dispersion-free controls).
3. **Diagnostic verification & caveat:** in `fixed`, `max_gauss ∈ [4.37e-19, 6.86e-19]`, `max_divB ∈ [9.22e-19, 1.48e-18]`, and `work_exact` matches `dEk_s` to **`1.36e-20–6.00e-12`** (JSON `setprecision(9)` floor), whereas legacy `int_JdotE_e` remains inaccurate (`-4.310e-5` to `+7.979e-5` vs `dEk_e ≈ +1.12e-4 to +1.22e-4`). We also disclose an implementation caveat in `data/solve_fixed.cpp.gz`: `work_epar` and `work_eperp` evaluate `vm = minus / gam(minus)` *before* the Boris magnetic rotation, causing `work_epar_e + work_eperp_e` (`+4.46e-4 to +5.84e-4`) to overestimate `work_exact_e` (`+1.12e-4 to +1.22e-4`). Only `work_exact` should be used for energy accounting.

---

## 6. Literature Comparison (Verified Primary Sources)

Every cited source below was opened via arXiv API, arXiv HTML, or Crossref/publisher record:
- **Adkins, Meyrand & Squire (2025)**, *Turbulent heating in collisionless low-beta plasmas: imbalance, Landau damping, and electron–ion energy partition*, ApJ 990, 138, `10.3847/1538-4357/ade9b0`, [arXiv:2504.16177](https://arxiv.org/abs/2504.16177). Eq. (63) (verified verbatim from HTML v3) gives the low-$\beta$ helicity-barrier heating ratio:
  $$\frac{Q_e}{Q_i} = \frac{c_{1e}c_*^2}{c_{1i}}\frac{Z^{3/2}}{\tau}\left(\frac{m_e}{\beta_e m_i}\right)^{1/2}(1-\sigma_c)^{1/2} + \frac{2}{c_{1i}}\left(\frac{k_\perp^o \rho_i}{c_*}\right)^{(5-3\alpha)/2}\frac{(1-\sigma_c)^{1-(5-3\alpha)/8}}{1+\sigma_c},$$
  which predicts decreasing $Q_e/Q_i$ (increasing $Q_i/Q_e$) with both $\beta_e$ and $\sigma_c$ in a steady-state, low-$\beta$ helicity-barrier cascade. Because our finite-time cumulative endpoint ratios $\Delta E_{k,i}/\Delta E_{k,e}(t=133.32)$ oscillate and turn negative at intermediate times in all 8 regimes — and therefore are **not** steady-state $Q_i/Q_e$ — we make **no qualitative or quantitative test or validation claim** against Eq. (63) (further precluded by `m_i/m_e = 25` vs `1836`, 2D decaying geometry `nz = 1`, lack of stationary forcing, and lack of asymptotic gyrokinetic scale separation).
- **McIntyre, Chen, Squire, Meyrand & Simon (2025)**, *Evidence for the helicity barrier from measurements of the turbulence transition range in the solar wind*, Phys. Rev. X 15, 031008, `10.1103/PhysRevX.15.031008`, [arXiv:2407.10815](https://arxiv.org/abs/2407.10815). Establishes observational PSP thresholds $\beta_i \lesssim 0.5$ and $|\sigma_c| \gtrsim 0.4$; `PC-4227` spans $\beta_i \in \{0.025, 0.100\}$ and `imb ∈ {0.0, 0.4, 0.7, 0.9}` across that threshold, yet its 2D free-decay geometry cannot form the 3D helicity barrier.
- **Bowen et al. (2024)**, *Mediation of collisionless turbulent dissipation through cyclotron resonance*, Nature Astronomy 8, 482–490, `10.1038/s41550-023-02186-4`, [arXiv:2306.04881](https://arxiv.org/abs/2306.04881), and **Squire et al. (2022)**, *High-frequency heating of the solar wind triggered by low-frequency turbulence*, Nature Astronomy 6, 715–723, `10.1038/s41550-022-01624-z`, [arXiv:2109.03255](https://arxiv.org/abs/2109.03255), tie imbalanced low-frequency Alfvénic turbulence to ion-cyclotron wave generation via the helicity barrier.
- **Meyrand, Squire, Schekochihin & Dorland (2021)**, *On the violation of the zeroth law of turbulence in space plasmas*, J. Plasma Phys. 87, 535870301, `10.1017/S0022377821000489`, [arXiv:2009.02828](https://arxiv.org/abs/2009.02828), introduces the helicity barrier in imbalanced FLR-MHD/reduced kinetic turbulence; **Sasmal & Banerjee (2026)**, [arXiv:2604.28165](https://arxiv.org/abs/2604.28165), derive exact laws for dual-cascade FLR-MHD heating rates under the barrier.
- **Kawazura, Barnes & Schekochihin (2019)**, *Thermal disequilibration of ions and electrons by collisionless plasma turbulence*, PNAS 116, 771–776, `10.1073/pnas.1812491116`, [arXiv:1807.07702](https://arxiv.org/abs/1807.07702), Eq. (2) gives $Q_i/Q_e = 0.0050$ ($\beta_i = 0.025, \tau = 1$) and $0.0347$ ($\beta_i = 0.100, \tau = 1$) for steady-state forced balanced hybrid-gyrokinetic turbulence. These literature values are recorded in `summary.json` solely as **non-comparable background context**: they cannot be compared directly to the oscillating, finite-time endpoint ratios $\Delta E_{k,i}/\Delta E_{k,e}(t = 133.32)$ in this 2D decaying `m_i/m_e = 25` PIC archive (`0.2838`, `0.4041` under fixed-endpoint `1/ppc → 0` extrapolation).
- **Howes (2010)**, *A prescription for the turbulent heating of astrophysical plasmas*, MNRAS Lett. 409, L104–L108, `10.1111/j.1745-3933.2010.00958.x`, [arXiv:1009.4212](https://arxiv.org/abs/1009.4212); **Cerri, Arzamasskiy & Kunz (2021)**, *On stochastic heating and its phase-space signatures in low-β kinetic turbulence*, ApJ 916, 120, `10.3847/1538-4357/abfbde`, [arXiv:2102.09654](https://arxiv.org/abs/2102.09654); and **Okuda & Birdsall (1970)**, *Collisions in a Plasma of Finite-Size Particles*, Phys. Fluids 13, 2123–2134, `10.1063/1.1693210`.

---

## 7. Unpatched Structural Limits and Open Status

`data/solve_fixed.cpp.gz` fixes Bugs 1–2 and adds exact per-step `work_exact`, but does **not** eliminate: (i) non-charge-conserving CIC deposition + Gauss projection (`O(1/ppc)` self-heating and `dBe` shot noise, unchanged at `dEtot/|dEb| = 3.36–4.10%`), (ii) `m_i/m_e = 25` (`v_the/v_A = 0.812` at `β = 0.05`), (iii) `dx/λ_De = 4.66–9.32`, (iv) 2D geometry (`nz = 1`), (v) decaying mildly oblique initialization without forced stationary cascade or helicity-barrier dynamics, or (vi) the pre-rotation `v_-` bias in `work_epar`/`work_eperp`. Full **`PC-004227` remains open**.

## 8. Verification

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Pure Python 3 standard library only (`verify.py`). Verifies all 7 gzipped files against `data/manifest.json` (including byte-identical `solve_fixed.cpp.gz` SHA-256), all `512` runs and `16,896` snapshots, analytic `Eb(0)`, Helmholtz-projected `Ee(0)`, `σ_c(0)` bounds, all 16 strata (using renamed `dEk_i_over_dEk_e_end` / `dRand_i_over_dRand_e_end` fields), intermediate-time negative/oscillating `dEk_i(t)/dEk_e(t)` and non-monotonic `E_-(t)` diagnostics, 8 fixed-endpoint extrapolations, thermal-control vs archive `32 − 16` shift comparisons, non-comparable `K19` Eq. (2) background reference values, all local control entries in `summary.json` (including `c = 3` patched factor `1.7233× < 2.0` and the exact electron vs. ion ratio-factor decomposition across `c = 0, 3, 4, 7`), and rejects **15/15 fail-closed tamper tests**.
