# PC-2468: Forensic Audit of Antipodal Tangent-Polygon Smoothing and Kibble–Turok Cusp/Kink Survival under Closure-Preserving Backreaction Surrogates

This repository presents a **partial computational result** for Physics Commons problem **PC-2468** (*Surviving small-scale structure and cusp bursts on backreacting cosmic-string loops*, https://openrsi.foundation/openrsi-physics/#commons/p/PC-2468).

It comprises two parts:

1. **Forensic audit of the archived `solve.cpp` `kink()` ensemble** (`submission/data/solve.cpp.gz`, `4,266` bytes raw, `md5 = 21742fcecfbcd519dd3be0416da85f38`, `sha256 = 53a190f9b379ad6fe969bc7e9e9e4cbcb6605b81f055ee22fc410f4052fac392`; `4` shards, `16,384/16,384` realizations, `failed = 0`). The archive file is a multi-problem executable containing `kink()` for `PC-2468` and `loops()` for sibling synthetic experiments (`PC-8646`, `PC-14128`); no duplicate submissions for those problems were found at submission time.
2. **Upgraded closed-curve Kibble–Turok simulation (`submission/data/solve_kt.cpp.gz`)** eliminating the archive's antipodal symmetry constraint, closure-breaking renormalization, lattice-unit diffusion-time mismatch, and vertex-only cusp check. It introduces exact 3D Newton KKT projection onto the closed unit-tangent manifold $\mathcal{M}_N = \{|\mathbf{p}_i| = 1, \sum_{i=0}^{N-1} \mathbf{p}_i = \mathbf{0}\}$, exact geodesic-arc cusp intersections on $S^2$ with Damour–Vilenkin burst-strength diagnostics, exact piecewise-linear worldsheet continuous collision detection (CCD) for transverse self-intersections, exact piecewise-constant Weinberg/Vachaspati–Vilenkin gravitational-wave (GW) harmonic power spectra $\Gamma_n$, and a controlled comparison of local Laplacian ($s=2$) versus nonlocal fractional ($s \in \{1/3, 2/3, 1\}$) spectral smoothing surrogates matched at equal excess sphere-length $f_{\mathrm{ex}} = (\mathrm{TV} - 2\pi)/(\mathrm{TV}_0 - 2\pi)$.

> **Scope and honesty note (updated in Revision 2):** This is a **kinematic/spectral partial result**, not a full linearized-gravity metric self-force evolution over the past light cone (cf. Wachter et al. 2026 [2], Gerblich et al. 2026 [4]).
>
> - **Prior smoothing literature & backreaction critique:** Exponential harmonic damping of tangent vectors ($e^{-wk}$, close to our $s = 1$ case) with repeated renormalization and cusp counting was already introduced by Blanco-Pillado, Olum & Shlaer (2015, `arXiv:1508.02693` [15]), and gravitational-wave spectra $P_n$ and stochastic backgrounds $\Omega_{\mathrm{gw}}(\ln f)$ from loops smoothed this way were already computed by Blanco-Pillado & Olum (2017, `arXiv:1709.02693` [16]). Wachter & Olum (2017, `arXiv:1609.01153` [8]) explicitly called this Lorentzian-convolution toy model *"qualitatively incorrect"* and argued that gravitational backreaction opens kinks rather than rounding them off (subsequently updated by their 2018 Erratum, *Phys. Rev. Lett.* **121**, 149901, in `anc/letter-erratum.pdf` of `arXiv:1609.01153`, which shows that $\Gamma^\lambda_{\alpha\beta}$ diverges as $\epsilon^{-1/3}$ approaching a kink so weak rounding may indeed occur; see Blanco-Pillado, Olum & Wachter 2018 [5]). See **Section 3.4** for what is new relative to [15, 16] and what these surrogate results can still imply for real loops.
> - **Idealized loops (reconnection ignored):** In our random-loop data (`si_gw.json.gz`), **all `32/32` (`100%`)** initial loops self-intersect at $N_k = 8$ (`N = 64`; `16/16` at `N = 128`) and **all `32/32` (`100%`)** initial loops self-intersect at $N_k = 16$ (`N = 64`), whereas `16/32 (50.0%)` self-intersect at $N_k = 4$ (`N = 64`). Such loops would be expected to fragment via reconnection before slow gravitational smoothing could act. All evolution, kink-survival, cusp, self-intersection, and $\Gamma_n$ results at these $N_k$ therefore describe **idealized loops with reconnection ignored, not surviving loops**.
> - **Revision 1 & Revision 2 corrections:** Revision 1 withdrew the earlier lattice-spacing-dependent factors at $N_k = 16, f_{\mathrm{ex}} = 0.75$ (`7.53x` peak sharpness, `59.1%` kink-mediated crossings at `0.25 rad/vertex`, and `4.33x` spectral slope fitted up to $N/3$) and replaced them with fixed-physical-scale observables. **Revision 2** fixes two further issues: (i) replaces the single-step-per-interval Revision 1 fixed-scale values (including the `10.60x`, `13.33x`, and `4.14x` ratios and the `s = 2, 1, 2/3` slopes, $\max|\mathbf{p}'|$, and kink-mediated shares) with **smoothing-step-converged** results (`nsub = 64, 128, 128, 256` equal Lie damp-and-project substeps per output interval for $s = 1/3, 2/3, 1, 2$, with explicit `substep_conv` and `bulk_step_check` diagnostics in `submission/data/fixed_scale_conv.json.gz` and `submission/data/sigw_step_check.json.gz`); and (ii) stops calling $4/(n^2+4)$ the "exact mean" of `cuspMismatch(0)`, treating it as the **pairwise-independent approximation** and supplying the exact conditional survival formula, exact $n=4$ quadrature, leading asymptotic overlap-variance term, and high-precision Monte Carlo table (`submission/data/cm0_mc.json.gz`).
> - Cosmological dynamic ranges ($10^{10}$–$10^{20}$ scales), daughter-loop fragmentation cascades after reconnection, and full detector SNR forecasts remain open.

---

## 1. Exact Forensic Findings on the `PC-2468` Archive

Reproducing `solve.cpp`'s `kink()` branch (`n in {16, 32, 64, 128}`, `alpha in {0.018, 0.120}`, `80` rounds sampled every `4` iterations) matches all `8` archived `rep = 0` cases to **`0.000e+00`** absolute error across `roughness`, `cuspMismatch`, and `cuspFraction`.

Four structural defects prevent the archived observables from measuring physical kink survival or cusp physics:

1. **`cuspFraction` is identically pure noise (`E = 0.0025` for all $n, \alpha, t$).** Both tangent polygons $\mathbf{p}, \mathbf{q}$ are drawn independently from an $SO(3)$-invariant law, and the spherical Laplacian step is $SO(3)$-equivariant. Thus $-\mathbf{p}_i(t)\cdot\mathbf{q}_j(t) \sim \mathrm{Uniform}(-1, 1)$ at every iteration $t$, giving the exact null expectation $\mathbb{E}[\mathrm{cuspFraction}(t)] = (1 - 0.995)/2 = 0.0025$. Across all `160` `(case, t)` cells in the `16,384`-run archive: range `[0.002342, 0.002647]`, grand mean `0.002511`, $\max|z| = 2.534$, $\sum z^2 = 144.64$.
2. **`cuspMismatch(0)` is a pure vertex-sampling minimum (pairwise-independent approximation $4/(n^2+4)$), and vertex thresholding misses up to `74.6%` of crossings.** With $m = n/2$ i.i.d. uniform antipodal vector pairs $\pm\mathbf{p}_i, \pm\mathbf{q}_j \in S^2$, each variable $U_{ij} = 1 - |\mathbf{p}_i\cdot\mathbf{q}_j|$ is marginally $\mathrm{Uniform}(0,1)$ and **pairwise independent**, so treating all $m^2 = n^2/4$ pairs as mutually independent yields the **approximation** $4/(n^2+4) = 1/(m^2+1)$ (NOT the exact mean, because pairs sharing $\mathbf{p}_i$ or $\mathbf{q}_j$ are dependent). Conditioning on $\mathbf{p}_0,\dots,\mathbf{p}_{m-1}$ makes $\mathbf{q}_0,\dots,\mathbf{q}_{m-1}$ mutually independent and gives the exact survival function
   $$\mathbb{P}(M_0 > t) = \mathbb{E}_{\mathbf{p}}\!\left[\left(1 - \frac{\mathrm{Area}\!\left(\bigcup_{i=0}^{m-1}\{\mathbf{u}\in S^2 : |\mathbf{p}_i\cdot\mathbf{u}| > 1-t\}\right)}{4\pi}\right)^m\right], \qquad \mathbb{E}[M_0] = \int_0^1 \mathbb{P}(M_0 > t)\,dt.$$
   At $m = 2$ ($n = 4$), antipodal cap pairs are mutually disjoint for $t < 1$, so inclusion–exclusion over spherical lenses is exact and 2D quadrature gives $\mathbb{E}[M_0] = 0.2028085$ (`+1.404%` above `0.200000`). Asymptotically for large $m$ (with $t = s/m^2$), the $O(1/m)$ terms in $m\ln(1 - A)$ cancel and the variance of pairwise spherical-cap overlaps gives the leading positive shift $\mathbb{E}[M_0] = \frac{1}{m^2+1}\!\left[1 + \left(\frac{3}{2} - \frac{8}{\pi^2}\right)m^{-2} + O(m^{-3})\right]$ (`3/2 - 8/pi^2 ≈ 0.6894`). Direct Monte Carlo (`submission/data/cm0_mc.json.gz`) confirms the true mean is **`+2.34%`** higher at $n=8$ and **`+1.00%`** higher at $n=16$ than $4/(n^2+4)$, while remaining well within the archive's `2.2–2.3%` standard errors at $n=16\text{–}128$ ($\max|z| = 1.40$):

   | $n$ | $m=n/2$ | MC Samples | Direct MC Mean | Approx $4/(n^2+4)$ | Excess vs Approx | Leading Asymp. | Archive Observed (`z` vs MC) |
   |---:|---:|---:|---:|---:|---:|---:|---:|
   | 4 | 2 | 2,000,000 | `2.025668e-01 ± 1.2e-04` | `2.000000e-01` | `+1.28%` | `+17.24%` | — |
   | 6 | 3 | 2,000,000 | `1.026532e-01 ± 6.8e-05` | `1.000000e-01` | `+2.65%` | `+7.66%` | — |
   | 8 | 4 | 2,000,000 | `6.019730e-02 ± 4.2e-05` | `5.882353e-02` | `+2.34%` | `+4.31%` | — |
   | 12 | 6 | 1,000,000 | `2.743309e-02 ± 2.8e-05` | `2.702703e-02` | `+1.50%` | `+1.92%` | — |
   | 16 | 8 | 2,000,000 | `1.553797e-02 ± 1.1e-05` | `1.538462e-02` | `+1.00%` | `+1.08%` | `1.543682e-02 ± 3.43e-04` ($z = -0.30$) |
   | 24 | 12 | 500,000 | `6.927217e-03 ± 9.8e-06` | `6.896552e-03` | `+0.44%` | `+0.48%` | — |
   | 32 | 16 | 500,000 | `3.906454e-03 ± 5.5e-06` | `3.891051e-03` | `+0.40%` | `+0.27%` | `4.035739e-03 ± 9.25e-05` ($z = +1.40$) |
   | 64 | 32 | 200,000 | `9.772224e-04 ± 2.2e-06` | `9.756098e-04` | `+0.17%` | `+0.07%` | `9.710113e-04 ± 2.17e-05` ($z = -0.29$) |
   | 128 | 64 | 100,000 | `2.451459e-04 ± 7.8e-07` | `2.440810e-04` | `+0.44%` | `+0.02%` | `2.406678e-04 ± 5.49e-06` ($z = -0.82$) |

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

## 3. Closure-Preserving Kink/Cusp Evolution on Idealized Loops (`evolution.json.gz`, `fixed_scale_conv.json.gz`, `si_gw.json.gz`)

Non-antipodal piecewise-constant closed loops are initialized with $N_k$ random segments per mover (Lagrange-projected onto $\mathcal{M}_{N_k}$ and upsampled to $N$ vertices, obeying Fenchel's bound $\mathrm{TV} \ge 2\pi$ on $S^2$). Because **all `32/32` initial loops self-intersect at both $N_k = 8$ and $N_k = 16$** (and `16/16` at $N_k = 8, N = 128$; `16/32` at $N_k = 4, N = 64$), real loops drawn from these initial conditions would be expected to fragment long before slow gravitational smoothing could act; **all evolution, kink-survival, cusp, burst-amplitude, self-intersection, and $\Gamma_n$ results in Section 3 therefore describe idealized loops with reconnection ignored, not surviving loops.**

Evolution uses spectral fractional damping $\hat{\mathbf{p}}_k \mapsto e^{-\delta\tau |k|^s} \hat{\mathbf{p}}_k$ followed by exact 3D Newton KKT projection onto $\mathcal{M}_N$ (`max_closure_err <= 9.999e-15` across all `30` legacy runs and `<= 1.000e-14` across all `100` Revision 2 fixed-physical-scale, substep-convergence, and bulk-check runs; `max_norm_err <= 3.331e-16` throughout). Because equal segment spacing produces exact `sinc` nodes at $k \equiv 0 \pmod{N_k}$, spectral slope fits and the $e^{-1}$ cutoff $k_{\mathrm{cut}}$ (defined from $P_k(t)/P_k(0) < e^{-1}$) skip $k \bmod N_k = 0$.

### 3.1 Fixed-Physical-Scale Observables, $N$-Convergence, and Smoothing-Step Convergence (Revision 2)

**Withdrawals & replacements:**
- **Revision 1** withdrew the initial lattice-spacing-dependent headline factors at $N_k = 16, N = 256, f_{\mathrm{ex}} = 0.75$ (`max_sharp` turn per vertex, `0.25 rad/vertex` crossing split falling `61.4% -> 37.7% -> 20.6%` across $N = 128, 256, 512$ in legacy $N_k = 8, s = 1/3$ runs, and `spec_slope` fitted up to $k_{\mathrm{hi}} = N/3$): the **`7.53x`**, **`59.1%`**, and **`4.33x`** factors remain **withdrawn**.
- **Revision 2** addresses Lie-splitting error in the nonlinearly projected flow: Revision 1 took a single damp-and-project step per output interval $[\tau_{t-1}, \tau_t]$, allowing the projection step to re-inject high-$k$ harmonics without subsequent damping (strongly affecting $s = 2$, and moderately affecting $s = 1, 2/3$). Subdividing each output interval into `nsub` equal substeps $\delta\tau = (\tau_t - \tau_{t-1})/\mathrm{nsub}$ yields clean $O(1/\mathrm{nsub})$ convergence to the continuous-time projected flow. Accordingly, the Revision 1 single-step `s = 2, 1, 2/3` values and the **`10.60x`**, **`13.33x`**, and **`4.14x`** ratios are **replaced** below by step-converged values (`nsub = 64` for $s=1/3$, `128` for $s=2/3, 1$, and `256` for $s=2$; `submission/data/fixed_scale_conv.json.gz`: `28` main rows + `64` `substep_conv` rows + `8` `bulk_step_check` rows, `64` paired realizations per row on the $N$-independent $\tau$ grid, $L = 1$).

**Fixed-physical-scale definitions ($L = 1$):**
1. Peak physical tangent derivative $\max|\mathbf{p}'| = N \max_i \Delta\theta_i$ (in $\mathrm{rad}/L$).
2. Kink-mediated crossing fraction using fixed physical thresholds $\max(|\mathbf{p}'|, |\mathbf{q}'|) \ge P_0$ (in $\mathrm{rad}/L$, independent of $N$).
3. Log-log spectral slope fitted over a **fixed** wavenumber window (`k in [4, 24]` for $N_k = 8$; `k in [8, 48]` for $N_k = 16$; skipping $k \bmod N_k = 0$). Because $P_k \sim k^{-2} e^{-2\tau k^s}$ is not a pure power law, this effective slope depends on the chosen wavenumber range and is reported directly with its range rather than as a window-free ratio.
4. `kink_surv`, measured within the discrete half-window $[-W, +W]$ with $W = N/(4N_k)$ (physical half-width $1/(4N_k) + 1/(2N)$, yielding a small $O(1/N)$ downward approach to the continuum limit).

**Substep convergence at $N = 1024, f_{\mathrm{ex}} = 0.75$ (paired seeds, `64` reps; entries are `(slope, max|p'|)`):**

| $(N_k, s)$ | `nsub=1` (Rev 1) | `nsub=2` | `nsub=4` | `nsub=8` | `nsub=16` | `nsub=32` | `nsub=64` | `nsub=128` | `nsub=256` | Last-step $\Delta$ (`sl`, `mp`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `(8, 2)` | `(-7.45, 26.17)` | `(-9.07, 24.05)` | `(-10.28, 23.23)` | `(-11.06, 22.87)` | `(-11.51, 22.71)` | `(-11.75, 22.64)` | `(-11.87, 22.60)` | `(-11.94, 22.58)` | **`(-11.97, 22.57)`** | `0.27%`, `0.04%` |
| `(16, 2)` | `(-8.64, 50.12)` | `(-10.49, 46.15)` | `(-11.87, 44.64)` | `(-12.79, 44.00)` | `(-13.34, 43.71)` | `(-13.65, 43.57)` | `(-13.81, 43.50)` | `(-13.89, 43.47)` | **`(-13.93, 43.45)`** | `0.30%`, `0.04%` |
| `(16, 1)` | `(-4.85, 91.06)` | `(-5.09, 86.09)` | `(-5.20, 84.02)` | `(-5.25, 83.07)` | `(-5.28, 82.61)` | `(-5.29, 82.39)` | `(-5.30, 82.28)` | **`(-5.30, 82.22)`** | — | `0.06%`, `0.07%` |
| `(16, 2/3)` | `(-3.49, 170.64)` | `(-3.53, 162.35)` | `(-3.55, 159.28)` | `(-3.56, 157.90)` | `(-3.56, 157.25)` | `(-3.57, 156.92)` | `(-3.57, 156.76)` | **`(-3.57, 156.69)`** | — | `0.02%`, `0.05%` |
| `(8, 1/3)` | `(-2.80, 273.42)` | — | `(-2.80, 278.73)` | — | `(-2.80, 280.06)` | — | **`(-2.80, 280.39)`** | — | — | `0.00%`, `0.12%` |
| `(16, 1/3)` | `(-2.76, 619.87)` | — | `(-2.76, 638.05)` | — | `(-2.76, 642.57)` | — | **`(-2.76, 643.69)`** | — | — | `0.01%`, `0.17%` |

Every operator exhibits clean $O(1/\mathrm{nsub})$ halving of Lie-splitting error; at $f_{\mathrm{ex}} = 0.50$, the final step-doubling delta is `<= 0.65%` in slope (`-17.33` for `Nk=8, s=2` and `-22.33` for `Nk=16, s=2`, up from `-8.64` and `-10.12` at `nsub = 1`) and `<= 0.23%` in $\max|\mathbf{p}'|$ across all six pairs.

**Step-converged resolution convergence at $N_k = 8, f_{\mathrm{ex}} = 0.75$ (paired seeds, `64` reps):**

| $s$ | $N$ | `nsub` | $\tau$ | `kink_surv` | $\max|\mathbf{p}'|$ ($\mathrm{rad}/L$) | Slope `[4,24]` | Legacy `0.25/vtx` | Fixed `P>=32` | Fixed `P>=24` | Fixed `P>=16` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1/3 | 128 | 64 | 1.3991 | 0.7274 | 157.79 | -2.72 | **62.8%** | **62.8%** | 72.4% | 81.9% |
| 1/3 | 256 | 64 | 1.3971 | 0.7131 | 211.06 | -2.77 | **35.2%** | **62.4%** | 71.2% | 81.7% |
| 1/3 | 512 | 64 | 1.3965 | 0.7055 | 254.48 | -2.79 | **14.5%** | **61.6%** | 70.9% | 82.2% |
| 1/3 | 1024 | 64 | 1.3963 | 0.7017 | 280.39 | -2.80 | — | — | — | — |
| 1/3 | 2048 | 64 | 1.3962 | 0.6997 | **287.58** | **-2.80** | — | — | — | — |
| 2 | 128 | 256 | 0.0547 | 0.5343 | 22.64 | -11.91 | 0.0% | 0.0% | 5.8% | 58.9% |
| 2 | 256 | 256 | 0.0545 | 0.5073 | 22.59 | -11.96 | 0.0% | 0.0% | 5.3% | 58.8% |
| 2 | 512 | 256 | 0.0544 | 0.4937 | 22.57 | -11.97 | 0.0% | 0.0% | 5.6% | 58.8% |
| 2 | 1024 | 256 | 0.0544 | 0.4869 | 22.57 | -11.97 | — | — | — | — |
| 2 | 2048 | 256 | 0.0544 | 0.4835 | **22.57** | **-11.97** | — | — | — | — |

At $N_k = 8, f_{\mathrm{ex}} = 0.75$: for $s = 1/3$, the fixed `P >= 32 rad/L` kink-mediated share holds at **`62.8%, 62.4%, 61.6%`** (spread `1.2 pp`, vs legacy `0.25 rad/vertex` collapsing `62.8% -> 35.2% -> 14.5%`; vs **`0.0%, 0.0%, 0.0%`** for $s = 2$, and `P >= 24`: `5.8%, 5.3%, 5.6%` vs `15.3–16.8%` in Rev 1), `sl(4..24)` converges to **`-2.80`** (vs **`-11.97`** for $s = 2$, identical at $N = 512, 1024, 2048$), and $\max|\mathbf{p}'|$ reaches **`287.58`** at $N = 2048$ (`+2.6%` from `280.39` at $N = 1024$) vs **`22.57`** for $s = 2$ (ratio **`12.74x`** at $N = 2048$, replacing Rev 1's `10.60x`). At $N_k = 8, f_{\mathrm{ex}} = 0.50$: $\max|\mathbf{p}'|$ is `64.75, 67.60, 66.60, 64.03, 62.73` (`s = 1/3`, `-2.0%` from $N=1024$ to `2048`; `sl(4..24) = -3.64`; `P >= 32`: `24.1%, 24.6%, 23.5%`) vs `17.19, 17.19, 17.19, 17.19, 17.19` (`s = 2`; `sl(4..24) = -17.33`; `P >= 32`: `0.0%`; ratio **`3.65x`** at $N = 2048$).

**Step-converged operator scan and $N$-convergence at $N_k = 16, f_{\mathrm{ex}} = 0.75$ (paired seeds, `64` reps):**

| $s$ | $N$ | `nsub` | $\tau$ | `kink_surv` | $\max|\mathbf{p}'|$ ($\mathrm{rad}/L$) | Slope `[8,48]` | Legacy `0.25/vtx` | Fixed `P>=64` | Fixed `P>=48` | Fixed `P>=32` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1/3 | 128 | 64 | 1.0456 | 0.7101 | 242.29 | -2.46 | 79.5% | 58.6% | 64.5% | 79.5% |
| 1/3 | 256 | 64 | 1.0410 | 0.6873 | 379.33 | -2.69 | 58.4% | 58.4% | 68.9% | 79.3% |
| 1/3 | 512 | 64 | 1.0389 | 0.6745 | 527.47 | -2.74 | 33.6% | 56.7% | 67.2% | 79.5% |
| 1/3 | 1024 | 64 | 1.0380 | 0.6677 | 643.69 | -2.76 | — | — | — | — |
| 1/3 | 2048 | 64 | 1.0377 | 0.6643 | **703.07** | **-2.77** | — | — | — | — |
| 2/3 | 128 | 128 | 0.3538 | 0.6809 | 179.35 | -3.02 | 74.7% | 33.1% | 52.7% | 74.7% |
| 2/3 | 256 | 128 | 0.3505 | 0.6477 | 188.18 | -3.38 | 35.4% | 35.4% | 53.7% | 73.4% |
| 2/3 | 512 | 128 | 0.3491 | 0.6293 | 172.97 | -3.51 | 7.3% | 35.6% | 52.2% | 72.3% |
| 2/3 | 1024 | 128 | 0.3485 | 0.6196 | **156.69** | **-3.57** | — | — | — | — |
| 1 | 128 | 128 | 0.1524 | 0.6421 | 109.23 | -4.14 | 64.7% | 17.7% | 38.6% | 64.7% |
| 1 | 256 | 128 | 0.1503 | 0.5979 | 90.13 | -4.89 | 17.8% | 17.8% | 35.8% | 65.6% |
| 1 | 512 | 128 | 0.1495 | 0.5742 | 84.05 | -5.19 | 0.3% | 16.5% | 35.5% | 65.8% |
| 1 | 1024 | 128 | 0.1491 | 0.5621 | **82.22** | **-5.30** | — | — | — | — |
| 2 | 128 | 256 | 0.0157 | 0.5462 | 44.25 | -13.45 | 49.2% | 0.0% | 2.6% | 49.2% |
| 2 | 256 | 256 | 0.0155 | 0.4963 | 43.61 | -13.84 | 0.0% | 0.0% | 1.7% | 49.0% |
| 2 | 512 | 256 | 0.0155 | 0.4711 | 43.48 | -13.91 | 0.0% | 0.0% | 1.4% | 48.7% |
| 2 | 1024 | 256 | 0.0155 | 0.4584 | 43.45 | -13.93 | — | — | — | — |
| 2 | 2048 | 256 | 0.0154 | 0.4520 | **43.44** | **-13.93** | — | — | — | — |

Key takeaway at $N_k = 16, f_{\mathrm{ex}} = 0.75$: the fixed-threshold kink-mediated shares (`P >= 64`: `58.6%, 58.4%, 56.7%` for $s = 1/3$, `33.1%, 35.4%, 35.6%` for $s = 2/3$, `17.7%, 17.8%, 16.5%` for $s = 1$, and **`0.0%, 0.0%, 0.0%`** for $s = 2$; `P >= 48`: `2.6%, 1.7%, 1.4%` for $s = 2$) and fixed-window slopes (`sl(8..48)`: **`-2.77`** for $s = 1/3$, **`-3.57`** for $s = 2/3$, **`-5.30`** for $s = 1$, and **`-13.93`** for $s = 2$) separate even more sharply once step-converged (whereas legacy `0.25/vtx` plunged `79.5% -> 58.4% -> 33.6%` for $s = 1/3$). For $s = 1/3$ at $N_k = 16, f_{\mathrm{ex}} = 0.75$, $\max|\mathbf{p}'|$ is **still rising `+9.2%` from $N = 1024$ (`643.69`) to $N = 2048$ (`703.07`)** because the Gevrey-3 core ($e^{-\tau k^{1/3}}$ with $\tau = 1.0377$) is not yet fully resolved in $N$, while $s = 2$ has converged to **`43.44`** (`43.45` at $N=1024$; ratio **`16.18x` at $N = 2048$, still growing**, replacing Rev 1's `13.33x`). At $f_{\mathrm{ex}} = 0.50$, $\max|\mathbf{p}'|$ is `133.22, 152.82, 154.33, 148.75, 143.75` for $s = 1/3$ (`-3.4%` from $N=1024$ to `2048`; `sl(8..48) = -3.58`) vs `31.63, 31.59, 31.58, 31.58, 31.58` for $s = 2$ (`sl(8..48) = -22.33`; ratio **`4.55x`** at $N = 2048$, replacing Rev 1's `4.14x`), with `s = 2/3` (`63.49`, `-5.32`) and `s = 1` (`44.18`, `-8.74`) at $N = 1024$.

**Legacy `evolution.json.gz` bulk table (retained for archival audit; $N_k = 16, N = 256$, `64` reps, `nsub = 1`, idealized loops with reconnection ignored):**

| $f_{\mathrm{ex}}$ | $s$ | $\tau$ | `kink_surv` | $N_{\mathrm{cusp}}$ | DV Amp $\mathcal{A}_{\mathrm{cusp}}$ | $k_{\mathrm{cut}}$ | $k=1$ | $k=2$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.75 | 1/3 | 1.041 | 0.688 | 23.47 | 0.1002 | 11.0 | 0.307 | 0.170 |
| 0.75 | 2/3 | 0.352 | 0.650 | 22.92 | 0.1113 | 10.3 | 0.299 | 0.180 |
| 0.75 | 1 | 0.152 | 0.600 | 22.86 | 0.1183 | 8.9 | 0.289 | 0.187 |
| 0.75 | 2 | 0.0159 | 0.505 | 22.62 | 0.1229 | 8.0 | 0.262 | 0.193 |
| 0.50 | 1/3 | 2.045 | 0.451 | 13.57 | 0.1375 | 6.6 | 0.470 | 0.182 |
| 0.50 | 2/3 | 0.705 | 0.412 | 13.80 | 0.1431 | 6.8 | 0.441 | 0.200 |
| 0.50 | 1 | 0.313 | 0.381 | 13.80 | 0.1442 | 6.9 | 0.414 | 0.214 |
| 0.50 | 2 | 0.0431 | 0.353 | 14.08 | 0.1493 | 6.5 | 0.360 | 0.235 |
| 0.25 | 1/3 | 3.528 | 0.266 | 6.34 | 0.1746 | 5.0 | 0.661 | 0.154 |
| 0.25 | 2 | 0.129 | 0.243 | 6.17 | 0.1880 | 4.6 | 0.551 | 0.254 |

*Step-size sensitivity of bulk observables (`bulk_step_check` in `fixed_scale_conv.json.gz`, comparing `nsub = 1` vs `nsub = 64, 128, 128, 256` at $N_k = 16, N = 256$, $f_{\mathrm{ex}} \in \{0.75, 0.50, 0.25\}$):* unlike small-scale `max|p'|` and fixed-window slope, every bulk observable is stable — max shifts are `0.0135` in `kink_surv`, `0.18` in $N_{\mathrm{cusp}}$ at $f_{\mathrm{ex}} \in \{0.50, 0.75\}$ (`0.43` at $f_{\mathrm{ex}} = 0.25$), `0.0060` in $\mathcal{A}_{\mathrm{cusp}}$, `0.17` in $k_{\mathrm{cut}}$, and `0.010` in $k=1, 2$ power fractions (step-converged $f_{\mathrm{ex}} = 0.50$: $N_{\mathrm{cusp}} = 13.47\text{–}13.95$, $k_{\mathrm{cut}} = 6.5\text{–}7.0$).

**Key separation (within this surrogate family on idealized loops):** At matched excess sphere-length $f_{\mathrm{ex}}$, bulk geometric quantities ($k_{\mathrm{cut}}$, $N_{\mathrm{cusp}}$, transverse self-intersection fraction, and low-$n$ $\Gamma_{1..32}$) are nearly insensitive to $s \in [1/3, 2]$, whereas step- and $N$-checked fixed-scale small-scale kink observables ($\max|\mathbf{p}'|$, fixed-threshold kink-mediated crossing fraction, and fixed-window spectral slope) depend strongly on $s$.

### 3.2 Kink-Abundance Scaling ($f_{\mathrm{ex}} = 0.50, N=256$) and Resolution Convergence

(All quantities below describe **idealized loops with reconnection ignored**, not surviving network loops.)

- Initial crossings scale as $N_{\mathrm{cusp}}(0) \approx N_k^2/8$ (`3.09, 9.31, 34.38, 133.75, 519.56` for $N_k = 4, 8, 16, 32, 64$), consistent with the exact random minor-arc intersection probability $2 \cdot (1/4)^2 = 1/8$.
- At matched $f_{\mathrm{ex}} = 0.50$, $k_{\mathrm{cut}}$ scales linearly with $N_k$ (`3.0, 4.0, 6.6, 11.4, 21.6` for $s=1/3$; `2.3, 4.0, 6.5, 11.4, 20.9` for $s=2$), $N_{\mathrm{cusp}}$ falls to `2.62, 5.11, 13.57, 42.51, 148.11` ($s=1/3$), and per-cusp Damour–Vilenkin burst amplitude $\mathcal{A}_{\mathrm{cusp}} = (|\mathbf{p}'||\mathbf{q}'|)^{-1/3}$ drops steadily as $N_k$ grows (`0.2513, 0.1958, 0.1375, 0.0919, 0.0602` for $s=1/3$, approaching $N_k^{-2/3}$ since $|\mathbf{p}'| \sim k_{\mathrm{cut}} \propto N_k$; $s=1/3$ is `7–10%` weaker per crossing than $s=2$ across all $N_k$).
- **Resolution convergence** at fixed $N_k = 8, f_{\mathrm{ex}} = 0.50$ ($N = 128, 256, 512$, legacy `evolution.json.gz`): for $s = 1/3$, `kink_surv = 0.519, 0.508, 0.506` (spread `0.0128`), `N_cusp = 5.25, 5.47, 5.35`, `DV = 0.1906, 0.1945, 0.1855`, `k_cut = 4.0, 4.0, 4.0`; for $s = 2$, `kink_surv = 0.415, 0.398, 0.391`, `N_cusp = 5.30, 5.21, 5.14`, `DV = 0.2018, 0.2061, 0.2016`, `k_cut = 4.0, 4.0, 4.0`.
- **Antipodal bias** ($N=256, N_k=16$): antipodal runs enforce `k2_frac = 0.000` identically and always collapse to `N_cusp = 2.00` (`k1 = 0.977–0.983`, `DV = 0.276–0.287`), whereas generic closed loops retain `k2_frac = 0.182–0.235` at $f_{\mathrm{ex}} = 0.50$ and `N_cusp = 2.41–2.62` at terminal time (`DV = 0.249–0.256`).

### 3.3 Self-Intersection Counts and GW Harmonic Spectra on Idealized Loops (`si_gw.json.gz`)

> **Important limitation:** In `si_gw.json.gz`, **`32/32` (`100%`)** of initial random loops self-intersect at $N_k = 8$ (`N = 64`; and **`16/16`** at `N = 128`) and **`32/32` (`100%`)** self-intersect at $N_k = 16$ (`N = 64`), while **`16/32` (`50.0%`)** self-intersect at $N_k = 4$ (`N = 64`). Such self-intersecting loops would be expected to reconnect and fragment on their first oscillation ($\sim L/2$), long before slow gravitational smoothing could act. Therefore, **all evolution and $\Gamma_n$ results at these $N_k$ describe idealized loops with reconnection ignored, not surviving loops** (contrast Refs. [15, 16], which evolve non-self-intersecting network-simulation loops and include fragmentation between smoothing steps).

- **Transverse self-intersection fraction (reconnection ignored)** ($N=64, 32$ reps; $N=128, 16$ reps for $N_k=8$): in this idealized ensemble, smoothing lowers the fraction of trajectories that would cross themselves at $N_k=8$ from `32/32 (100%)` to `25/32 (78.1%, s=1/3)` and `23/32 (71.9%, s=2)` at $f_{\mathrm{ex}} = 0.35$ (confirmed at $N=128$: `16/16 -> 14/16 (87.5%)` for both operators). At $N_k=4$ (pooled over `16` initially self-intersecting and `16` initially non-self-intersecting trajectories), the fraction moves slightly upward from `16/32 (50.0%)` to `18/32 (56.2%, s=1/3)` and `19/32 (59.4%, s=2)` at $f_{\mathrm{ex}} = 0.35$; at $N_k=16$, `32/32 (100%) -> 32/32 (s=1/3), 31/32 (s=2)`.
- **GW power evolution (reconnection ignored, $n=1..32$ only)** ($N=128, 12$ reps, max gauge error `6.15e-15`): for idealized $N_k=8$ loops, $\Gamma_{1..32}$ drops from `85.58` ($f_{\mathrm{ex}}=1$) to `54.31` ($s=1/3$) / `55.61` ($s=2$) at $f_{\mathrm{ex}}=0.15$, shifting power from $\Gamma_{32}$ (`0.667 -> 0.225/0.238`) into $\Gamma_1$ (`2.79 -> 18.20/18.42`). For idealized $N_k=16$ loops, $\Gamma_{1..32}$ falls from `127.16` to `49.53` ($s=1/3$) / `50.08` ($s=2$) at $f_{\mathrm{ex}}=0.15$, while at $f_{\mathrm{ex}}=0.65$ nonlocal $s=1/3$ already elevates $\Gamma_1$ further (`3.67` vs `2.14`) and yields lower total $\Gamma_{1..32}$ (`72.27` vs `78.03`). Quartering the adaptive smoothing step (`sigw_step_check.json.gz`, `mult = 1` vs `4`, `24` rows, max gauge error `1.10e-14`, max closure error `1.00e-14`) confirms $\Gamma_{1..32}$ shifts by at most `1.61%` (mostly from tighter stopping against `target_ex_tv`).

### 3.4 Relation to Prior Smoothing Literature (`arXiv:1508.02693`, `arXiv:1709.02693`, `arXiv:1609.01153`)

- **What prior work already did:**
  - **Blanco-Pillado, Olum & Shlaer (2015, `arXiv:1508.02693` [15])** take non-self-intersecting loops from expanding-universe network simulations and smooth their tangent vectors $\mathbf{a}', \mathbf{b}'$ by damping harmonics by $e^{-wk}$ (Lorentzian convolution, closely analogous to our $s = 1$ case), applied repeatedly with narrow width (`1/20` of point spacing) and pointwise renormalization $\mathbf{a}' \to \mathbf{a}'/|\mathbf{a}'|$ after each step (noting single-step renormalization undoes much of the damping; Gaussian smoothing gave qualitatively similar results). They track fragmentation between steps (`90%` survive to $f=1/2$ losing $\le 10\%$ energy: `92%` radiation, `87%` matter) and count resulting cusps (nearly all smoothed loops settle to 2 cusps per oscillation with $\sqrt{\alpha_{\mathrm{cusp}}\beta_{\mathrm{cusp}}}$ spanning most of the loop), plus angular momentum $\mathcal{J}$ and planarity $\mathcal{P}$.
  - **Blanco-Pillado & Olum (2017, `arXiv:1709.02693` [16])** compute GW harmonic power spectra $P_n$ from loops smoothed this way (represented in Fourier space up to $N_f = 4096$ to avoid fictitious piecewise-linear kinks, using NUFFT in generic directions and analytic Bessel $K_{1/3}, K_{2/3}$ cusp asymptotics up to $n = 10^7$), obtaining $\bar{\Gamma}_r = 51.43$ (`1060` radiation loops) and $\bar{\Gamma}_m = 53.55$ (`812` matter loops), and propagate $P_n$ through $\Lambda$CDM cosmology to compute $\Omega_{\mathrm{gw}}(\ln f)$.
- **What is new in this submission relative to [15, 16]:**
  - We do **not** claim to introduce exponential harmonic damping with iterated renormalization or GW spectra of smoothed loops. Our narrow additions are: (i) the **exact forensic audit** of the archived `PC-2468` `solve.cpp` `kink()` code (Section 1); (ii) **exact 3D Newton KKT projection** onto $\mathcal{M}_N = \{|\mathbf{p}_i| = 1, \sum \mathbf{p}_i = \mathbf{0}\}$ (`<= 9.999e-15`), validated on `8` exact analytical loops (Section 2), enforcing exact loop closure at every step rather than only pointwise normalization; and (iii) a **controlled fractional-exponent scan** $s \in \{1/3, 2/3, 1, 2\}$ matched at equal excess sphere-length $f_{\mathrm{ex}}$ (spanning beyond $s = 1$ Lorentzian convolution to $s = 2$ local heat flow and $s = 1/3$ Gevrey-3 damping), with $N$-convergence tested at fixed physical scales (Section 3.1), plus exact piecewise-constant $\Gamma_{1..32}$ diagnostics (low harmonics only, not replacing the analytic cusp extrapolation of [16]).
- **Critique from `arXiv:1609.01153` [8] (and its 2018 Erratum):**
  - Directly addressing the Lorentzian convolution toy model of [15], Wachter & Olum (2017, `arXiv:1609.01153` [8]) write verbatim: *"However, radiation is not a linear process, and this model is qualitatively incorrect, as we will describe below."* They argued in the 2017 Letter that the Christoffel symbols remain bounded near a kink, so gravitational backreaction opens kink angles rather than rounding them off (delaying cusps, with small kinks possibly persisting late, and symmetric loops such as the orthogonal GV loop remaining unchanged).
  - In their **2018 Erratum** (*Phys. Rev. Lett.* **121**, 149901, `anc/letter-erratum.pdf` in `arXiv:1609.01153`), Wachter & Olum retracted the boundedness claim, showing that at distance $\epsilon$ from a kink the source-observation distance scales as $\delta \sim \epsilon^{1/3}$ and the Green's function $1/\delta$ gives $\Gamma^\lambda_{\alpha\beta} \sim \epsilon^{-1/3}$, so *"kinks may indeed be rounded off by back-reaction, though the weakness of the $-1/3$ power divergence puts some limits on the range over which this rounding occurs"* (referring to Blanco-Pillado, Olum & Wachter 2018 [5]).
- **What our results can still imply for real loops:**
  - Because isotropic spectral smoothing (even closure-projected) is not causal past-light-cone metric self-force evolution, and our $N_k \ge 8$ initial loops self-intersect before smoothing could act, our results **cannot** predict actual kink profiles, cusp probabilities, fragmentation histories, or $\Omega_{\mathrm{gw}}(\ln f)$ for real cosmic string loops.
  - What they **can** imply is strictly diagnostic/methodological: (i) even within the restricted class of isotropic spectral smoothing surrogates, bulk observables ($k_{\mathrm{cut}}$, $N_{\mathrm{cusp}}$, low-$n$ $\Gamma_{1..32}$ at fixed $f_{\mathrm{ex}}$) are insensitive to the kernel exponent $s \in [1/3, 2]$, whereas small-scale kink metrics ($\max|\mathbf{p}'|$, fixed-threshold kink-mediated fraction, fixed-window spectral slope) vary strongly with $s$ — showing that toy smoothing models (including $s = 1$ Lorentzian convolution) cannot yield robust predictions of real-loop kink survival without causal self-force dynamics; (ii) antipodal pairing, unprojected renormalization, vertex-only cusp checks, and lattice-unit diffusion times produce large spurious artifacts; and (iii) kink-survival proxies defined per lattice vertex fail to converge in $N$ and must be defined at fixed physical scales.

---

## 4. Verification & Reproduction

Run the pure Python 3 stdlib verification suite (requires no third-party packages; runs with `16/16` fail-closed tamper tests):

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
OMP_NUM_THREADS=64 ./solve_kt cm0_mc cm0_mc.json
OMP_NUM_THREADS=64 ./solve_kt fixed_scale fixed_scale_conv.json
OMP_NUM_THREADS=64 ./solve_kt sigw_check sigw_step_check.json
```

`check_output.txt` (`SHA-256: f30770077614adf51eb043f9d63e90a3974e4f590c6b17411e9ffcfb9d838220`) was confirmed byte-identical across two consecutive invocations of `verify.sh`.

---

## 5. References

1. LISA Consortium Waveform Working Group (2025), *Waveform Modelling for the Laser Interferometer Space Antenna*, Living Rev. Relativ. **28**, 9, https://arxiv.org/abs/2311.01300
2. J. M. Wachter, K. D. Olum, J. J. Blanco-Pillado, V. R. Gade, and K. Sivakumar (2026), *Numerical gravitational backreaction on cosmic string loops from simulation*, Phys. Rev. D **113**, 043521, https://arxiv.org/abs/2411.10366
3. J. M. Wachter, K. D. Olum, and J. J. Blanco-Pillado (2026), *More accurate gravitational wave backgrounds from cosmic strings*, Phys. Rev. D **113**, 083533, https://arxiv.org/abs/2411.16590
4. L. Gerblich, R. A. Battye, and E. P. S. Shellard (2026), *Evolution of Cosmic String Loops under Gravitational Backreaction*, arXiv preprint, https://arxiv.org/abs/2608.31163
5. J. J. Blanco-Pillado, K. D. Olum, and J. M. Wachter (2018), *Gravitational back-reaction near cosmic string kinks and cusps*, Phys. Rev. D **98**, 123507, https://arxiv.org/abs/1808.08254
6. J. J. Blanco-Pillado, K. D. Olum, and J. M. Wachter (2019), *Gravitational backreaction simulations of simple cosmic string loops*, Phys. Rev. D **100**, 023535, https://arxiv.org/abs/1903.06079
7. D. F. Chernoff, É. É. Flanagan, and B. Wardell (2019), *Gravitational backreaction on a cosmic string: Formalism*, Phys. Rev. D **99**, 084036, https://arxiv.org/abs/1808.08631
8. J. M. Wachter and K. D. Olum (2017), *Gravitational smoothing of kinks on cosmic string loops*, Phys. Rev. Lett. **118**, 051301 (Erratum: Phys. Rev. Lett. **121**, 149901 (2018), https://doi.org/10.1103/PhysRevLett.121.149901; `anc/letter-erratum.pdf`), https://arxiv.org/abs/1609.01153
9. T. Damour and A. Vilenkin (2000), *Gravitational wave bursts from cosmic strings*, Phys. Rev. Lett. **85**, 3761–3764, https://arxiv.org/abs/gr-qc/0004075
10. T. Damour and A. Vilenkin (2001), *Gravitational wave bursts from cusps and kinks on cosmic strings*, Phys. Rev. D **64**, 064008, https://arxiv.org/abs/gr-qc/0104026
11. T. W. B. Kibble and N. Turok (1982), *Self-intersection of cosmic strings*, Phys. Lett. B **116**, 141–143, https://doi.org/10.1016/0370-2693(82)90993-5
12. C. J. Burden (1985), *Gravitational radiation from a particular class of cosmic strings*, Phys. Lett. B **164**, 277–281
13. T. Vachaspati and A. Vilenkin (1985), *Gravitational radiation from cosmic strings*, Phys. Rev. D **31**, 3052–3058
14. D. Garfinkle and T. Vachaspati (1987), *Radiation from kinky, cuspless cosmic loops*, Phys. Rev. D **36**, 2229–2241, https://doi.org/10.1103/PhysRevD.36.2229
15. J. J. Blanco-Pillado, K. D. Olum, and B. Shlaer (2015), *Cosmic string loop shapes*, Phys. Rev. D **92**, 063528, https://arxiv.org/abs/1508.02693
16. J. J. Blanco-Pillado and K. D. Olum (2017), *Stochastic gravitational wave background from smoothed cosmic string loops*, Phys. Rev. D **96**, 104046, https://arxiv.org/abs/1709.02693
