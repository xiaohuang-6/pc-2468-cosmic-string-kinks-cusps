# PC-2468: Forensic Audit of Antipodal Tangent-Polygon Smoothing and Kibble–Turok Cusp/Kink Survival under Closure-Preserving Backreaction Surrogates

This repository presents a **partial computational result** for Physics Commons problem **PC-2468** (*Surviving small-scale structure and cusp bursts on backreacting cosmic-string loops*, https://openrsi.foundation/openrsi-physics/#commons/p/PC-2468).

It comprises two parts:

1. **Forensic audit of the archived `solve.cpp` `kink()` ensemble** (`submission/data/solve.cpp.gz`, `4,266` bytes raw, `md5 = 21742fcecfbcd519dd3be0416da85f38`, `sha256 = 53a190f9b379ad6fe969bc7e9e9e4cbcb6605b81f055ee22fc410f4052fac392`; `4` shards, `16,384/16,384` realizations, `failed = 0`). The archive file is a multi-problem executable containing `kink()` for `PC-2468` and `loops()` for sibling synthetic experiments (`PC-8646`, `PC-14128`); no duplicate submissions for those problems were found at submission time.
2. **Upgraded closed-curve Kibble–Turok simulation (`submission/data/solve_kt.cpp.gz`)** eliminating the archive's antipodal symmetry constraint, closure-breaking renormalization, lattice-unit diffusion-time mismatch, and vertex-only cusp check. It introduces exact 3D Newton KKT projection onto the closed unit-tangent manifold $\mathcal{M}_N = \{|\mathbf{p}_i| = 1, \sum_{i=0}^{N-1} \mathbf{p}_i = \mathbf{0}\}$, exact geodesic-arc cusp intersections on $S^2$ with Damour–Vilenkin burst-strength diagnostics, exact piecewise-linear worldsheet continuous collision detection (CCD) for transverse self-intersections, exact piecewise-constant Weinberg/Vachaspati–Vilenkin gravitational-wave (GW) harmonic power spectra $\Gamma_n$, and a controlled comparison of local Laplacian ($s=2$) versus nonlocal fractional ($s \in \{1/3, 2/3, 1\}$) spectral smoothing surrogates matched at equal excess sphere-length $f_{\mathrm{ex}} = (\mathrm{TV} - 2\pi)/(\mathrm{TV}_0 - 2\pi)$.

> **Scope and honesty note:** This is a **kinematic/spectral partial result**, not a full linearized-gravity metric self-force evolution over the past light cone (cf. Wachter et al. 2026 [2], Gerblich et al. 2026 [4]). The fractional operators $(-\partial_\sigma^2)^{s/2}$ are phenomenological surrogates spanning local heat flow ($s=2$) to nonlocal kink damping ($s=1/3$, motivated by the $\epsilon^{-1/3}$ kink backreaction divergence of Blanco-Pillado, Olum & Wachter 2018 [5]). Cosmological dynamic ranges ($10^{10}$–$10^{20}$ scales), daughter-loop fragmentation cascades after reconnection, and full detector SNR forecasts remain open.

---

## 1. Exact Forensic Findings on the `PC-2468` Archive

Reproducing `solve.cpp`'s `kink()` branch (`n in {16, 32, 64, 128}`, `alpha in {0.018, 0.120}`, `80` rounds sampled every `4` iterations) matches all `8` archived `rep = 0` cases to **`0.000e+00`** absolute error across `roughness`, `cuspMismatch`, and `cuspFraction`.

Four structural defects prevent the archived observables from measuring physical kink survival or cusp physics:

1. **`cuspFraction` is identically pure noise (`E = 0.0025` for all $n, \alpha, t$).** Both tangent polygons $\mathbf{p}, \mathbf{q}$ are drawn independently from an $SO(3)$-invariant law, and the spherical Laplacian step is $SO(3)$-equivariant. Thus $-\mathbf{p}_i(t)\cdot\mathbf{q}_j(t) \sim \mathrm{Uniform}(-1, 1)$ at every iteration $t$, giving the exact null expectation $\mathbb{E}[\mathrm{cuspFraction}(t)] = (1 - 0.995)/2 = 0.0025$. Across all `160` `(case, t)` cells in the `16,384`-run archive: range `[0.002342, 0.002647]`, grand mean `0.002511`, $\max|z| = 2.534$, $\sum z^2 = 144.64$.
2. **`cuspMismatch(0)` is a pure vertex-sampling order statistic, and vertex thresholding misses up to `74.6%` of crossings.** Antipodal pairing yields $n^2/4$ independent unordered vector pairs with $|-\mathbf{p}_i\cdot\mathbf{q}_j| \sim \mathrm{Uniform}(0,1)$, so $\mathbb{E}[\mathrm{cuspMismatch}(0)] = 4/(n^2+4)$:
   - $n=16$: obs `1.543682e-02 ± 3.43e-04`, exact `1.538462e-02` ($z = +0.15$)
   - $n=32$: obs `4.035739e-03 ± 9.25e-05`, exact `3.891051e-03` ($z = +1.56$)
   - $n=64$: obs `9.710113e-04 ± 2.17e-05`, exact `9.756098e-04` ($z = -0.21$)
   - $n=128$: obs `2.406678e-04 ± 5.49e-06`, exact `2.440810e-04` ($z = -0.62$)
   At $n=16, \alpha=0.120$, the terminal loops are regular great-circle `16`-gons, for which `cuspMismatch[19] = 1.04462e-02 ± 1.52e-04` matches independent random regular `16`-gon great circles (`1.03565e-02 ± 1.07e-04`). Against exact geodesic-arc intersections on $S^2$, the vertex criterion $-\mathbf{p}_i\cdot\mathbf{q}_j > 0.995$ misses **`74.6%`** of the forced `2`-cusp great-circle intersections (`n=16, alpha=0.120, t=76`; `75.4%` at `alpha=0.018`).
3. **Antipodal pairing masks broken loop closure and kills all even Fourier modes.** Because `solve.cpp` sets `p[i+n/2] = -p[i]`, its odd-equivariant smoothing preserves `sum p_i = 0` only accidentally (`max_closure_err <= 1.27e-16`) while forcing every even Fourier mode ($k = 2, 4, \dots$) identically to zero (`k2_anti_max = 0`). On generic non-antipodal closed loops (`256` realizations per $(n, \alpha)$), line 57's unprojected renormalization drives severe closure drift by $t=79$: mean `0.742` (max **`0.987`**) at $n=16, \alpha=0.120$, mean `0.466` (max `0.813`) at $n=32$, mean `0.302` (max `0.546`) at $n=64$, and mean `0.216` (max `0.396`) at $n=128$. Exact 3D Newton KKT projection maintains **`<= 9.999e-15`** across all tests.
4. **Lattice-unit diffusion times differ by `64x` across $n$, collapsing to the exact great-circle floor.** Keeping $\alpha$ fixed across $n = 16 \to 128$ yields $t_{\mathrm{eff}}(76) = \alpha \cdot 76 / n^2$ spanning `5.57e-04` to `3.56e-02`. For white-noise initial polygons, `roughness(t)` is $n$-independent until hitting the regular great-circle lower bound $1 - \cos(2\pi/n)$ (unique global minimum for $n \ge 16$ by Jensen's inequality in the antipodal sector): at $\alpha = 0.018, t = 76$, `R = 0.15610, 0.15562, 0.15582, 0.15715` (spread `0.00153`); at $\alpha = 0.120, t = 76$, **`100.0%` (`2048/2048`)** of $n=16$ realizations lie within `1%` of `1 - cos(pi/8) = 0.076120`, forcing exact great-circle crossings (`N_cusp = 2.00` on `256/256` runs).

---

## 2. Analytical Benchmark Verification (`benchmarks.json.gz`)

| Loop | $N$ | Exact / Found Cusps | DV Amp $\mathcal{A}_{\mathrm{cusp}}$ (Found / Exact) | Transverse SI ($N_{\mathrm{SI}}$) | $\Gamma_{1..32}$ | GW Slope ($n=8..32$) | Fourier $k$ Slope | Max Gauge Err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Burden $(1,1)$, $\psi=\pi/2$ | 128 | 2 / 2 | `0.293684` / `0.293684` | No (line collapse, $d_{\min}=1.2\times 10^{-4}$) | 41.96 | -1.415 | — | `2.2e-15` |
| Burden $(1,3)$, $\psi=\pi/4$ | 128 | 6 / 6 | `0.203629` / `0.203629` | No ($d_{\min}=3.0\times 10^{-4}$) | 40.19 | -0.937 ($3\mid n$ only) | — | `2.2e-15` |
| GV rect, $\phi=\pi/2$ | 128 | 0 / 0 | — | No (planar collapse, $d_{\min}=3.7\times 10^{-3}$) | 41.88 | -1.778 | -1.920 | `2.9e-15` |
| GV rect, $\phi=\pi/3$ | 128 | 0 / 0 | — | No ($d_{\min}=2.6\times 10^{-3}$) | 44.90 | -1.752 | -1.920 | `2.9e-15` |
| Triangle $\times$ line (cuspless) | 120 | 0 / 0 | — | No ($d_{\min}=5.6\times 10^{-3}$) | 42.66 | -1.769 | -1.920 | `3.6e-15` |
| Kibble–Turok $\kappa=0.2, \psi=\pi/2$ | 128 | 2 / 2 | `0.501806` / — | No ($d_{\min}=1.8\times 10^{-5}$ near cusp) | 45.70 | -1.362 | — | `2.2e-15` |
| Kibble–Turok $\kappa=0.4, \psi=\pi/2$ | 128 | 6 / 6 | `0.294984` / — | **Yes** (8 crossings, $t_1=0.127$) | 47.93 | -1.249 | — | `2.4e-15` |
| Kibble–Turok $\kappa=0.6, \psi=\pi/2$ | 128 | 6 / 6 | `0.241360` / — | **Yes** (5 crossings, $t_1=0.132$) | 51.09 | -1.000 | — | `2.4e-15` |

All manifold closure errors are $\le 1.62\times 10^{-16}$ and unit-norm errors $\le 4.44\times 10^{-16}$. Burden $(1,3)$ obeys its exact harmonic selection rule ($\Gamma_n = 0$ to $\le 10^{-27}$ for $3 \nmid n$). For Kibble–Turok loops at $\psi=\pi/2$, $p_x = \cos u\,[1 - 2\kappa + 2\kappa\cos 2u]$ acquires 4 extra roots above $\kappa = 1/4$, switching exact cusp count from `2` ($\kappa=0.2$) to `6` ($\kappa=0.4, 0.6$). Both $s=1/3$ and $s=2$ smoothing preserve `n_cusp_max = 0` on the orthogonal GV 4-kink loop (`gv_symmetry_test`). Note that our CCD detects **transverse** self-intersections; collinear line collapses (Burden $(1,1)$ and planar GV rectangles at $t=L/4$) are excluded by `det < 1e-24` and flagged by $d_{\min} \to 0$.

---

## 3. Closure-Preserving Kink/Cusp Evolution (`evolution.json.gz`, `si_gw.json.gz`)

Non-antipodal piecewise-constant closed loops are initialized with $N_k$ random segments per mover (Lagrange-projected onto $\mathcal{M}_{N_k}$ and upsampled to $N$ vertices, obeying Fenchel's bound $\mathrm{TV} \ge 2\pi$ on $S^2$). Evolution uses spectral fractional damping $\hat{\mathbf{p}}_k \mapsto e^{-\Delta\tau |k|^s} \hat{\mathbf{p}}_k$ followed by exact 3D Newton KKT projection onto $\mathcal{M}_N$ (`max_closure_err <= 9.999e-15`, `max_norm_err <= 3.331e-16` across all `30` runs). Because equal segment spacing produces exact `sinc` nodes at $k \equiv 0 \pmod{N_k}$, both `spec_slope` and the $e^{-1}$ cutoff `k_cut` (defined from $P_k(t)/P_k(0) < e^{-1}$) skip $k \bmod N_k = 0$.

### 3.1 Universality vs Operator Locality at Matched Excess Sphere-Length ($N_k=16, N=256$, `64` reps)

| $f_{\mathrm{ex}}$ | $s$ | $\tau$ | `kink_surv` | `max_sharp` | $N_{\mathrm{cusp}}$ (smooth) | DV Amp $\mathcal{A}_{\mathrm{cusp}}$ | `spec_slope` | $k_{\mathrm{cut}}$ | $k=1$ | $k=2$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.75 | 1/3 | 1.041 | 0.688 | **0.521** | 23.47 (9.59) | 0.1002 | **-2.67** | 11.0 | 0.307 | 0.170 |
| 0.75 | 2/3 | 0.352 | 0.650 | 0.269 | 22.92 (14.39) | 0.1113 | -3.62 | 10.3 | 0.299 | 0.180 |
| 0.75 | 1 | 0.152 | 0.600 | 0.138 | 22.86 (18.66) | 0.1183 | -5.05 | 8.9 | 0.289 | 0.187 |
| 0.75 | 2 | 0.0159 | 0.505 | **0.069** | 22.62 (22.57) | 0.1229 | **-11.57** | 8.0 | 0.262 | 0.193 |
| 0.50 | 1/3 | 2.045 | 0.451 | 0.216 | 13.57 (10.68) | 0.1375 | -3.47 | 6.6 | 0.470 | 0.182 |
| 0.50 | 2/3 | 0.705 | 0.412 | 0.101 | 13.80 (12.75) | 0.1431 | -5.18 | 6.8 | 0.441 | 0.200 |
| 0.50 | 1 | 0.313 | 0.381 | 0.070 | 13.80 (13.53) | 0.1442 | -7.17 | 6.9 | 0.414 | 0.214 |
| 0.50 | 2 | 0.0431 | 0.353 | 0.051 | 14.08 (14.08) | 0.1493 | -13.44 | 6.5 | 0.360 | 0.235 |
| 0.25 | 1/3 | 3.528 | 0.266 | 0.086 | 6.34 (6.00) | 0.1746 | -3.82 | 5.0 | 0.661 | 0.154 |
| 0.25 | 2 | 0.129 | 0.243 | 0.039 | 6.17 (6.17) | 0.1880 | -7.69 | 4.6 | 0.551 | 0.254 |

**Key physical separation:** At matched excess sphere-length $f_{\mathrm{ex}}$, bulk geometric quantities ($k_{\mathrm{cut}}$, $N_{\mathrm{cusp}}$, transverse self-intersection fraction, and total GW power $\Gamma_{1..32}$) are nearly operator-universal across $s \in [1/3, 2]$, whereas small-scale kink survival splits sharply: at $f_{\mathrm{ex}} = 0.75$, nonlocal $s = 1/3$ preserves **`7.53x`** higher peak kink sharpness (`0.521` vs `0.069`), **`4.33x`** shallower high-$k$ spectral slope (`-2.67` vs `-11.57`), and keeps **`59.1%`** of crossings kink-mediated (`9.59/23.47` smooth vs `99.8%` smooth for $s=2$).

### 3.2 Kink-Abundance Scaling ($f_{\mathrm{ex}} = 0.50, N=256$) and Resolution Convergence

- Initial crossings scale as $N_{\mathrm{cusp}}(0) \approx N_k^2/8$ (`3.09, 9.31, 34.38, 133.75, 519.56` for $N_k = 4, 8, 16, 32, 64$), consistent with the exact random minor-arc intersection probability $2 \cdot (1/4)^2 = 1/8$.
- At matched $f_{\mathrm{ex}} = 0.50$, $k_{\mathrm{cut}}$ scales linearly with $N_k$ (`3.0, 4.0, 6.6, 11.4, 21.6` for $s=1/3$; `2.3, 4.0, 6.5, 11.4, 20.9` for $s=2$), $N_{\mathrm{cusp}}$ falls to `2.62, 5.11, 13.57, 42.51, 148.11` ($s=1/3$), and **per-cusp Damour–Vilenkin burst amplitude $\mathcal{A}_{\mathrm{cusp}} = (|\mathbf{p}'||\mathbf{q}'|)^{-1/3}$ drops steadily as $N_k$ grows** (`0.2513, 0.1958, 0.1375, 0.0919, 0.0602` for $s=1/3$, approaching the $N_k^{-2/3}$ scaling since $|\mathbf{p}'| \sim k_{\mathrm{cut}} \propto N_k$; $s=1/3$ is `7–10%` weaker per crossing than $s=2$ across all $N_k$).
- **Resolution convergence** at fixed $N_k = 8, f_{\mathrm{ex}} = 0.50$ ($N = 128, 256, 512$): for $s = 1/3$, `kink_surv = 0.519, 0.508, 0.506` (spread `0.0128`), `N_cusp = 5.25, 5.47, 5.35`, `DV = 0.1906, 0.1945, 0.1855`, `k_cut = 4.0, 4.0, 4.0`; for $s = 2$, `kink_surv = 0.415, 0.398, 0.391`, `N_cusp = 5.30, 5.21, 5.14`, `DV = 0.2018, 0.2061, 0.2016`, `k_cut = 4.0, 4.0, 4.0`.
- **Antipodal bias** ($N=256, N_k=16$): antipodal runs enforce `k2_frac = 0.000` identically and always collapse to `N_cusp = 2.00` (`k1 = 0.977–0.983`, `DV = 0.276–0.287`), whereas generic closed loops retain `k2_frac = 0.182–0.235` at $f_{\mathrm{ex}} = 0.50$ and `N_cusp = 2.41–2.62` at terminal time (`DV = 0.249–0.256`).

### 3.3 Self-Intersection Survival and GW Harmonic Spectra (`si_gw.json.gz`)

- **Self-intersection fraction** ($N=64, 32$ reps; $N=128, 16$ reps for $N_k=8$): smoothing lowers transverse self-intersection probability at $N_k=8$ from `32/32 (100%)` to `25/32 (78.1%, s=1/3)` and `23/32 (71.9%, s=2)` at $f_{\mathrm{ex}} = 0.35$ (confirmed at $N=128$: `16/16 -> 14/16 (87.5%)` for both operators). At $N_k=4$, `16/32 (50.0%) -> 18–19/32 (56.2–59.4%)`; at $N_k=16$, `32/32 (100%) -> 32/32 (s=1/3), 31/32 (s=2)`.
- **GW power evolution** ($N=128, 12$ reps, $n=1..32$, max gauge error `6.15e-15`): for $N_k=8$, $\Gamma_{1..32}$ drops from `85.58` ($f_{\mathrm{ex}}=1$) to `54.31` ($s=1/3$) / `55.61` ($s=2$) at $f_{\mathrm{ex}}=0.15$, shifting power from high harmonics ($\Gamma_{32}: 0.667 \to 0.225/0.238$) into the fundamental ($\Gamma_1: 2.79 \to 18.20/18.42$). For $N_k=16$, $\Gamma_{1..32}$ falls from `127.16` to `49.53` ($s=1/3$) / `50.08` ($s=2$) at $f_{\mathrm{ex}}=0.15$, while at $f_{\mathrm{ex}}=0.65$ nonlocal $s=1/3$ already elevates $\Gamma_1$ further (`3.67` vs `2.14`) and yields lower total $\Gamma_{1..32}$ (`72.27` vs `78.03`).

---

## 4. Verification & Reproduction

Run the pure Python 3 stdlib verification suite (requires no third-party packages; runs in < 2 s with `10/10` fail-closed tamper tests):

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

To rebuild `solve_kt` from source:

```sh
gzip -dc submission/data/solve_kt.cpp.gz > solve_kt.cpp
g++ -O3 -std=c++17 -fopenmp solve_kt.cpp -o solve_kt
OMP_NUM_THREADS=8 ./solve_kt compat compat.json
OMP_NUM_THREADS=8 ./solve_kt benchmarks benchmarks.json
OMP_NUM_THREADS=8 ./solve_kt evolution evolution.json
OMP_NUM_THREADS=8 ./solve_kt si_gw si_gw.json
```

`check_output.txt` (`SHA-256: 472587b7cb909e5dfd460a8b1d2303fff6104175bdd3ad57a24c215bbe844451`) was confirmed byte-identical across two consecutive invocations of `verify.sh`.

---

## 5. References

1. LISA Consortium Waveform Working Group (2025), *Waveform Modelling for the Laser Interferometer Space Antenna*, Living Rev. Relativ. **28**, 9, https://arxiv.org/abs/2311.01300
2. J. M. Wachter, K. D. Olum, J. J. Blanco-Pillado, V. R. Gade, and K. Sivakumar (2026), *Numerical gravitational backreaction on cosmic string loops from simulation*, Phys. Rev. D **113**, 043521, https://arxiv.org/abs/2411.10366
3. J. M. Wachter, K. D. Olum, and J. J. Blanco-Pillado (2026), *More accurate gravitational wave backgrounds from cosmic strings*, Phys. Rev. D **113**, 083533, https://arxiv.org/abs/2411.16590
4. L. Gerblich, R. A. Battye, and E. P. S. Shellard (2026), *Evolution of Cosmic String Loops under Gravitational Backreaction*, arXiv preprint, https://arxiv.org/abs/2608.31163
5. J. J. Blanco-Pillado, K. D. Olum, and J. M. Wachter (2018), *Gravitational back-reaction near cosmic string kinks and cusps*, Phys. Rev. D **98**, 123507, https://arxiv.org/abs/1808.08254
6. J. J. Blanco-Pillado, K. D. Olum, and J. M. Wachter (2019), *Gravitational backreaction simulations of simple cosmic string loops*, Phys. Rev. D **100**, 023535, https://arxiv.org/abs/1903.06079
7. D. F. Chernoff, É. É. Flanagan, and B. Wardell (2019), *Gravitational backreaction on a cosmic string: Formalism*, Phys. Rev. D **99**, 084036, https://arxiv.org/abs/1808.08631
8. J. M. Wachter and K. D. Olum (2017), *Gravitational smoothing of kinks on cosmic string loops*, Phys. Rev. Lett., https://arxiv.org/abs/1609.01153
9. T. Damour and A. Vilenkin (2000), *Gravitational wave bursts from cosmic strings*, Phys. Rev. Lett. **85**, 3761–3764, https://arxiv.org/abs/gr-qc/0004075
10. T. Damour and A. Vilenkin (2001), *Gravitational wave bursts from cusps and kinks on cosmic strings*, Phys. Rev. D **64**, 064008, https://arxiv.org/abs/gr-qc/0104026
11. T. W. B. Kibble and N. Turok (1982), *Self-intersection of cosmic strings*, Phys. Lett. B **116**, 141–143, https://doi.org/10.1016/0370-2693(82)90993-5
12. C. J. Burden (1985), *Gravitational radiation from a particular class of cosmic strings*, Phys. Lett. B **164**, 277–281
13. T. Vachaspati and A. Vilenkin (1985), *Gravitational radiation from cosmic strings*, Phys. Rev. D **31**, 3052–3058
14. D. Garfinkle and T. Vachaspati (1987), *Radiation from kinky, cuspless cosmic loops*, Phys. Rev. D **36**, 2229–2241, https://doi.org/10.1103/PhysRevD.36.2229
