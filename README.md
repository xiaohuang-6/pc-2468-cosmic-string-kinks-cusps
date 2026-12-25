# PC-2468: Forensic Audit of Antipodal Tangent-Polygon Smoothing and Kibble–Turok Cusp/Kink Survival under Closure-Preserving Backreaction Surrogates

This repository presents a **partial computational result** for Physics Commons problem **PC-2468** (*Surviving small-scale structure and cusp bursts on backreacting cosmic-string loops*, https://openrsi.foundation/openrsi-physics/#commons/p/PC-2468).

It comprises two parts:

1. **Forensic audit of the archived `solve.cpp` `kink()` ensemble** (`submission/data/solve.cpp.gz`, `4,266` bytes raw, `md5 = 21742fcecfbcd519dd3be0416da85f38`, `sha256 = 53a190f9b379ad6fe969bc7e9e9e4cbcb6605b81f055ee22fc410f4052fac392`; `4` shards, `16,384/16,384` realizations, `failed = 0`). The archive file is a multi-problem executable containing `kink()` for `PC-2468` and `loops()` for sibling synthetic experiments (`PC-8646`, `PC-14128`); no duplicate submissions for those problems were found at submission time.
2. **Upgraded closed-curve Kibble–Turok simulation (`submission/data/solve_kt.cpp.gz`)** eliminating the archive's antipodal symmetry constraint, closure-breaking renormalization, lattice-unit diffusion-time mismatch, and vertex-only cusp check. It introduces exact 3D Newton KKT projection onto the closed unit-tangent manifold $\mathcal{M}_N = \{|\mathbf{p}_i| = 1, \sum_{i=0}^{N-1} \mathbf{p}_i = \mathbf{0}\}$, exact geodesic-arc cusp intersections on $S^2$ with Damour–Vilenkin burst-strength diagnostics, exact piecewise-linear worldsheet continuous collision detection (CCD) for transverse self-intersections, exact piecewise-constant Weinberg/Vachaspati–Vilenkin gravitational-wave (GW) harmonic power spectra $\Gamma_n$, and a controlled comparison of local Laplacian ($s=2$) versus nonlocal fractional ($s \in \{1/3, 2/3, 1\}$) spectral smoothing surrogates matched at equal excess sphere-length $f_{\mathrm{ex}} = (\mathrm{TV} - 2\pi)/(\mathrm{TV}_0 - 2\pi)$.

> **Scope and honesty note (updated in Revision 1):** This is a **kinematic/spectral partial result**, not a full linearized-gravity metric self-force evolution over the past light cone (cf. Wachter et al. 2026 [2], Gerblich et al. 2026 [4]).
>
> - **Prior smoothing literature & backreaction critique:** Exponential harmonic damping of tangent vectors ($e^{-wk}$, close to our $s = 1$ case) with repeated renormalization and cusp counting was already introduced by Blanco-Pillado, Olum & Shlaer (2015, `arXiv:1508.02693` [15]), and gravitational-wave spectra $P_n$ and stochastic backgrounds $\Omega_{\mathrm{gw}}(\ln f)$ from loops smoothed this way were already computed by Blanco-Pillado & Olum (2017, `arXiv:1709.02693` [16]). Wachter & Olum (2017, `arXiv:1609.01153` [8]) explicitly called this Lorentzian-convolution toy model *"qualitatively incorrect"* and argued that gravitational backreaction opens kinks rather than rounding them off (subsequently updated by their 2018 Erratum, *Phys. Rev. Lett.* **121**, 149901, in `anc/letter-erratum.pdf` of `arXiv:1609.01153`, which shows that $\Gamma^\lambda_{\alpha\beta}$ diverges as $\epsilon^{-1/3}$ approaching a kink so weak rounding may indeed occur; see Blanco-Pillado, Olum & Wachter 2018 [5]). See **Section 3.4** for what is new relative to [15, 16] and what these surrogate results can still imply for real loops.
> - **Idealized loops (reconnection ignored):** In our random-loop data (`si_gw.json.gz`), **all `32/32` (`100%`)** initial loops self-intersect at $N_k = 8$ (`N = 64`; `16/16` at `N = 128`) and **all `32/32` (`100%`)** initial loops self-intersect at $N_k = 16$ (`N = 64`), whereas `16/32 (50.0%)` self-intersect at $N_k = 4$ (`N = 64`). Such loops would be expected to fragment via reconnection before slow gravitational smoothing could act. All evolution, kink-survival, cusp, self-intersection, and $\Gamma_n$ results at these $N_k$ therefore describe **idealized loops with reconnection ignored, not surviving loops**.
> - **Revision 1 withdrawal of lattice-spacing-dependent factors:** The earlier headline factors at $N_k = 16, f_{\mathrm{ex}} = 0.75$ (`7.53x` peak sharpness, `59.1%` kink-mediated crossings at `0.25 rad/vertex`, and `4.33x` spectral slope fitted up to $N/3$) depended on lattice spacing $1/N$ and are **withdrawn**. They are replaced in **Section 3.1** by fixed-physical-scale observables and explicit $N$-convergence tables (`submission/data/fixed_scale_conv.json.gz`).
> - Cosmological dynamic ranges ($10^{10}$–$10^{20}$ scales), daughter-loop fragmentation cascades after reconnection, and full detector SNR forecasts remain open.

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

## 3. Closure-Preserving Kink/Cusp Evolution on Idealized Loops (`evolution.json.gz`, `fixed_scale_conv.json.gz`, `si_gw.json.gz`)

Non-antipodal piecewise-constant closed loops are initialized with $N_k$ random segments per mover (Lagrange-projected onto $\mathcal{M}_{N_k}$ and upsampled to $N$ vertices, obeying Fenchel's bound $\mathrm{TV} \ge 2\pi$ on $S^2$). Because **all `32/32` initial loops self-intersect at both $N_k = 8$ and $N_k = 16$** (and `16/16` at $N_k = 8, N = 128$; `16/32` at $N_k = 4, N = 64$), real loops drawn from these initial conditions would be expected to fragment long before slow gravitational smoothing could act; **all evolution, kink-survival, cusp, burst-amplitude, self-intersection, and $\Gamma_n$ results in Section 3 therefore describe idealized loops with reconnection ignored, not surviving loops.**

Evolution uses spectral fractional damping $\hat{\mathbf{p}}_k \mapsto e^{-\Delta\tau |k|^s} \hat{\mathbf{p}}_k$ followed by exact 3D Newton KKT projection onto $\mathcal{M}_N$ (`max_closure_err <= 9.999e-15`, `max_norm_err <= 3.331e-16` across all `30` legacy runs and `24` fixed-physical-scale convergence runs). Because equal segment spacing produces exact `sinc` nodes at $k \equiv 0 \pmod{N_k}$, spectral slope fits and the $e^{-1}$ cutoff $k_{\mathrm{cut}}$ (defined from $P_k(t)/P_k(0) < e^{-1}$) skip $k \bmod N_k = 0$.

### 3.1 Fixed-Physical-Scale Observables and $N$-Convergence (Revision 1; Legacy Factors Withdrawn)

**Withdrawal of legacy lattice-spacing-dependent numbers:** In the initial submission (`evolution.json.gz`), three headline numbers reported at $N_k = 16, N = 256, f_{\mathrm{ex}} = 0.75$ depended on lattice spacing $1/N$:
- `max_sharp` (`max_turn_angle / max_turn_angle_0`) measures the turn **per vertex** ($\approx |\mathbf{p}'|/N$), which vanishes as $O(1/N)$ for any smooth curve and had not converged at $N = 256$ for $s = 1/3$ at $f_{\mathrm{ex}} = 0.75$;
- the `smooth` vs `kink-mediated` crossing split used a threshold of `0.25 rad` **per vertex** ($|\mathbf{p}'| = 0.25 N$), so in the legacy $N_k = 8, f_{\mathrm{ex}} = 0.75, s = 1/3$ runs the kink-mediated share fell from **`61.4%` (`N=128`) $\to$ `37.7%` (`N=256`) $\to$ `20.6%` (`N=512`)**;
- `spec_slope` fitted up to $k_{\mathrm{hi}} = N/3$, plunging deeper into the Gaussian tail as $N$ grew for $s = 2$ (e.g., `-10.51` $\to$ `-16.66` $\to$ `-20.01` for $N_k = 8, f_{\mathrm{ex}} = 0.75, N = 128, 256, 512$).

Accordingly, the earlier **`7.53x` peak sharpness ratio**, **`59.1%` kink-mediated crossing share (at `0.25 rad/vertex`)**, and **`4.33x` spectral slope ratio (fitted to $N/3$)** are **withdrawn**.

**Fixed-physical-scale replacement (`fixed_scale_conv.json.gz`, `24` rows, `64` paired realizations per row on an $N$-independent $\tau$ grid, $L = 1$):**
1. Peak physical tangent derivative $\max|\mathbf{p}'| = N \max_i \Delta\theta_i$ (in $\mathrm{rad}/L$).
2. Kink-mediated crossing fraction using fixed physical thresholds $\max(|\mathbf{p}'|, |\mathbf{q}'|) \ge P_0$ (in $\mathrm{rad}/L$, independent of $N$).
3. Log-log spectral slope fitted over a **fixed** wavenumber window (`k in [4, 24]` for $N_k = 8$; `k in [8, 48]` for $N_k = 16$; skipping $k \bmod N_k = 0$). Because $P_k \sim k^{-2} e^{-2\tau k^s}$ is not a pure power law, this effective slope depends on the chosen wavenumber range and is reported directly with its range rather than as a window-free ratio.
4. `kink_surv`, measured within the discrete half-window $[-W, +W]$ with $W = N/(4N_k)$ (physical half-width $1/(4N_k) + 1/(2N)$, yielding a small $O(1/N)$ downward approach to the continuum limit).

**Resolution convergence at $N_k = 8, f_{\mathrm{ex}} = 0.75$ (paired seeds, `64` reps):**

| $s$ | $N$ | $\tau$ | `kink_surv` | $\max|\mathbf{p}'|$ ($\mathrm{rad}/L$) | Slope `[4,24]` | Legacy `0.25/vtx` | Fixed `P>=32` | Fixed `P>=24` | Fixed `P>=16` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1/3 | 128 | 1.4010 | 0.7282 | 156.16 | -2.72 | **62.7%** | **62.7%** | 72.1% | 81.7% |
| 1/3 | 256 | 1.3988 | 0.7140 | 207.38 | -2.77 | **35.0%** | **62.3%** | 70.7% | 81.7% |
| 1/3 | 512 | 1.3984 | 0.7065 | 248.71 | -2.79 | **14.8%** | **61.1%** | 70.8% | 81.8% |
| 1/3 | 1024 | 1.3985 | 0.7027 | 273.42 | -2.80 | — | — | — | — |
| 1/3 | 2048 | 1.3985 | 0.7008 | **277.42** | **-2.80** | — | — | — | — |
| 2 | 128 | 0.0572 | 0.5526 | 26.77 | -6.96 | 2.7% | 2.7% | 16.8% | 59.9% |
| 2 | 256 | 0.0569 | 0.5253 | 26.31 | -7.35 | 0.0% | 2.1% | 15.7% | 59.5% |
| 2 | 512 | 0.0568 | 0.5117 | 26.20 | -7.44 | 0.0% | 2.0% | 15.3% | 59.2% |
| 2 | 1024 | 0.0568 | 0.5049 | **26.17** | **-7.45** | — | — | — | — |

At $N_k = 8, f_{\mathrm{ex}} = 0.75$, fixed-scale observables converge cleanly: for $s = 1/3$, the kink-mediated share at `P >= 32 rad/L` holds at **`62.7%, 62.3%, 61.1%`** (spread `1.6 pp`, vs legacy `0.25 rad/vertex` collapsing `62.7% -> 35.0% -> 14.8%`), `sl(4..24)` converges to **`-2.80`** (vs **`-7.45`** for $s = 2$), and $\max|\mathbf{p}'|$ plateaus near **`277.42`** at $N = 2048$ (`+1.5%` from $N = 1024$, vs **`26.17`** for $s = 2$, ratio `10.60x` at $N_k = 8$). At $N_k = 8, f_{\mathrm{ex}} = 0.50$, $\max|\mathbf{p}'|$ converges even earlier (`64.90, 67.40, 68.40, 66.39, 65.39` for $s = 1/3$ vs `19.89, 19.79, 19.77, 19.77` for $s = 2$; `P >= 32`: `25.6%, 25.0%, 24.6%` vs `0.0%`).

**Operator scan and $N$-convergence at $N_k = 16, f_{\mathrm{ex}} = 0.75$ (paired seeds, `64` reps):**

| $s$ | $N$ | $\tau$ | `kink_surv` | $\max|\mathbf{p}'|$ ($\mathrm{rad}/L$) | Slope `[8,48]` | Legacy `0.25/vtx` | Fixed `P>=64` | Fixed `P>=48` | Fixed `P>=32` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1/3 | 128 | 1.0455 | 0.7107 | 241.02 | -2.47 | 80.5% | 58.0% | 63.9% | 80.5% |
| 1/3 | 256 | 1.0414 | 0.6880 | 374.69 | -2.70 | 59.0% | 59.0% | 69.0% | 79.7% |
| 1/3 | 512 | 1.0396 | 0.6753 | 515.42 | -2.75 | 33.0% | 55.8% | 66.7% | 79.5% |
| 1/3 | 1024 | 1.0388 | 0.6686 | 619.87 | -2.76 | — | — | — | — |
| 1/3 | 2048 | 1.0385 | 0.6652 | **668.09** | **-2.77** | — | — | — | — |
| 2/3 | 256 | 0.3523 | 0.6495 | 193.30 | -3.33 | 35.6% | 35.6% | 54.2% | 73.0% |
| 2/3 | 512 | 0.3509 | 0.6313 | 181.30 | -3.44 | 8.8% | 36.2% | 53.1% | 73.1% |
| 1 | 256 | 0.1520 | 0.6024 | 102.55 | -4.47 | 20.2% | 20.2% | 37.5% | 66.1% |
| 1 | 512 | 0.1512 | 0.5791 | 94.10 | -4.73 | 0.8% | 18.6% | 37.1% | 66.5% |
| 2 | 128 | 0.0166 | 0.5603 | 54.95 | -6.57 | 50.7% | 1.8% | 10.3% | 50.7% |
| 2 | 256 | 0.0163 | 0.5098 | 51.17 | -8.20 | 0.4% | 0.4% | 7.9% | 50.7% |
| 2 | 512 | 0.0162 | 0.4844 | 50.34 | -8.56 | 0.0% | 0.2% | 6.9% | 50.8% |
| 2 | 1024 | 0.0161 | 0.4717 | **50.12** | **-8.64** | — | — | — | — |

Key takeaway at $N_k = 16, f_{\mathrm{ex}} = 0.75$: the fixed-threshold kink-mediated shares (`P >= 64`: `58.0%, 59.0%, 55.8%` for $s = 1/3$ vs `1.8%, 0.4%, 0.2%` for $s = 2$) and fixed-window slopes (`sl(8..48)`: `-2.70, -2.75, -2.76, -2.77` for $s = 1/3$ vs `-8.20, -8.56, -8.64` for $s = 2$) converge cleanly (whereas legacy `0.25/vtx` plunged `80.5% -> 59.0% -> 33.0%`). By contrast, for $s = 1/3$ at $N_k = 16, f_{\mathrm{ex}} = 0.75$, $\max|\mathbf{p}'|$ is **still rising `+7.8%` from $N = 1024$ (`619.87`) to $N = 2048$ (`668.09`)** because the Gevrey-3 core ($e^{-\tau k^{1/3}}$ with $\tau = 1.0385$) is not yet fully resolved, confirming that the withdrawn `7.53x` factor at $N = 256$ was under-resolved (`668.09/50.12 = 13.33x` already at $N = 2048$, and still growing). At $f_{\mathrm{ex}} = 0.50$, $\max|\mathbf{p}'|$ does stabilize by $N = 512\text{–}2048$ (`133.78, 154.38, 159.90, 156.15, 152.34` for $s = 1/3$ vs `37.68, 37.03, 36.86, 36.81` for $s = 2$; ratio `4.14x`).

**Legacy `evolution.json.gz` bulk table (retained for archival audit; $N_k = 16, N = 256$, `64` reps, idealized loops with reconnection ignored):**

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

**Key separation (within this surrogate family on idealized loops):** At matched excess sphere-length $f_{\mathrm{ex}}$, bulk geometric quantities ($k_{\mathrm{cut}}$, $N_{\mathrm{cusp}}$, transverse self-intersection fraction, and low-$n$ $\Gamma_{1..32}$) are nearly insensitive to $s \in [1/3, 2]$, whereas fixed-scale small-scale kink observables ($\max|\mathbf{p}'|$, fixed-threshold kink-mediated crossing fraction, and fixed-window spectral slope) depend strongly on $s$.

### 3.2 Kink-Abundance Scaling ($f_{\mathrm{ex}} = 0.50, N=256$) and Resolution Convergence

(All quantities below describe **idealized loops with reconnection ignored**, not surviving network loops.)

- Initial crossings scale as $N_{\mathrm{cusp}}(0) \approx N_k^2/8$ (`3.09, 9.31, 34.38, 133.75, 519.56` for $N_k = 4, 8, 16, 32, 64$), consistent with the exact random minor-arc intersection probability $2 \cdot (1/4)^2 = 1/8$.
- At matched $f_{\mathrm{ex}} = 0.50$, $k_{\mathrm{cut}}$ scales linearly with $N_k$ (`3.0, 4.0, 6.6, 11.4, 21.6` for $s=1/3$; `2.3, 4.0, 6.5, 11.4, 20.9` for $s=2$), $N_{\mathrm{cusp}}$ falls to `2.62, 5.11, 13.57, 42.51, 148.11` ($s=1/3$), and per-cusp Damour–Vilenkin burst amplitude $\mathcal{A}_{\mathrm{cusp}} = (|\mathbf{p}'||\mathbf{q}'|)^{-1/3}$ drops steadily as $N_k$ grows (`0.2513, 0.1958, 0.1375, 0.0919, 0.0602` for $s=1/3$, approaching $N_k^{-2/3}$ since $|\mathbf{p}'| \sim k_{\mathrm{cut}} \propto N_k$; $s=1/3$ is `7–10%` weaker per crossing than $s=2$ across all $N_k$).
- **Resolution convergence** at fixed $N_k = 8, f_{\mathrm{ex}} = 0.50$ ($N = 128, 256, 512$, legacy `evolution.json.gz`): for $s = 1/3$, `kink_surv = 0.519, 0.508, 0.506` (spread `0.0128`), `N_cusp = 5.25, 5.47, 5.35`, `DV = 0.1906, 0.1945, 0.1855`, `k_cut = 4.0, 4.0, 4.0`; for $s = 2$, `kink_surv = 0.415, 0.398, 0.391`, `N_cusp = 5.30, 5.21, 5.14`, `DV = 0.2018, 0.2061, 0.2016`, `k_cut = 4.0, 4.0, 4.0`.
- **Antipodal bias** ($N=256, N_k=16$): antipodal runs enforce `k2_frac = 0.000` identically and always collapse to `N_cusp = 2.00` (`k1 = 0.977–0.983`, `DV = 0.276–0.287`), whereas generic closed loops retain `k2_frac = 0.182–0.235` at $f_{\mathrm{ex}} = 0.50$ and `N_cusp = 2.41–2.62` at terminal time (`DV = 0.249–0.256`).

### 3.3 Self-Intersection Counts and GW Harmonic Spectra on Idealized Loops (`si_gw.json.gz`)

> **Important limitation:** In `si_gw.json.gz`, **`32/32` (`100%`)** of initial random loops self-intersect at $N_k = 8$ (`N = 64`; and **`16/16`** at `N = 128`) and **`32/32` (`100%`)** self-intersect at $N_k = 16$ (`N = 64`), while **`16/32` (`50.0%`)** self-intersect at $N_k = 4$ (`N = 64`). Such self-intersecting loops would be expected to reconnect and fragment on their first oscillation ($\sim L/2$), long before slow gravitational smoothing could act. Therefore, **all evolution and $\Gamma_n$ results at these $N_k$ describe idealized loops with reconnection ignored, not surviving loops** (contrast Refs. [15, 16], which evolve non-self-intersecting network-simulation loops and include fragmentation between smoothing steps).

- **Transverse self-intersection fraction (reconnection ignored)** ($N=64, 32$ reps; $N=128, 16$ reps for $N_k=8$): in this idealized ensemble, smoothing lowers the fraction of trajectories that would cross themselves at $N_k=8$ from `32/32 (100%)` to `25/32 (78.1%, s=1/3)` and `23/32 (71.9%, s=2)` at $f_{\mathrm{ex}} = 0.35$ (confirmed at $N=128$: `16/16 -> 14/16 (87.5%)` for both operators). At $N_k=4$ (pooled over `16` initially self-intersecting and `16` initially non-self-intersecting trajectories), the fraction moves slightly upward from `16/32 (50.0%)` to `18/32 (56.2%, s=1/3)` and `19/32 (59.4%, s=2)` at $f_{\mathrm{ex}} = 0.35$; at $N_k=16$, `32/32 (100%) -> 32/32 (s=1/3), 31/32 (s=2)`.
- **GW power evolution (reconnection ignored, $n=1..32$ only)** ($N=128, 12$ reps, max gauge error `6.15e-15`): for idealized $N_k=8$ loops, $\Gamma_{1..32}$ drops from `85.58` ($f_{\mathrm{ex}}=1$) to `54.31` ($s=1/3$) / `55.61` ($s=2$) at $f_{\mathrm{ex}}=0.15$, shifting power from $\Gamma_{32}$ (`0.667 -> 0.225/0.238`) into $\Gamma_1$ (`2.79 -> 18.20/18.42`). For idealized $N_k=16$ loops, $\Gamma_{1..32}$ falls from `127.16` to `49.53` ($s=1/3$) / `50.08` ($s=2$) at $f_{\mathrm{ex}}=0.15$, while at $f_{\mathrm{ex}}=0.65$ nonlocal $s=1/3$ already elevates $\Gamma_1$ further (`3.67` vs `2.14`) and yields lower total $\Gamma_{1..32}$ (`72.27` vs `78.03`).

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

Run the pure Python 3 stdlib verification suite (requires no third-party packages; runs with `12/12` fail-closed tamper tests):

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
OMP_NUM_THREADS=32 ./solve_kt fixed_scale fixed_scale_conv.json
```

`check_output.txt` (`SHA-256: 27687e2eb3029992d3f6228a9536f7aa2c60da2b67559ada4c02f6809660be0d`) was confirmed byte-identical across two consecutive invocations of `verify.sh`.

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
