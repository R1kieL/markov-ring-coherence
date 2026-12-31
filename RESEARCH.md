# The cost of a Markov ring

[The main bound · 18 pages](output/pdf/coherence.pdf) · [The exact finite-size curve · 24 pages](output/pdf/finite.pdf) · [Weak oscillations and the full envelope · 29 pages](output/pdf/low.pdf)

[First manuscript source](paper/coherence.tex) · [Second manuscript source](paper/finite.tex) · [Third manuscript source](paper/low.tex) · [Examples](witnesses.py) · [Finite-size certificates](finite_check.py) · [Review map](REVIEW.md)

**How many states does a molecular clock need?** Suppose the slowest nonstationary mode decays at rate $1$ and oscillates with angular frequency $2$. Its spectral angle requires at least seven states. If the entropy production rate must also stay below $5$, the clock needs **at least eleven**. A uniform eleven-state ring attains the budget. [See the cost curves](paper/figures/finite-cost.pdf).

## The exact finite-size cost

Take a continuous-time nearest-neighbor Markov ring on $N\ge3$ states with positive rates in both directions, without chords or attached states. Let $-\gamma\pm i\omega$ be the pair closest to the imaginary axis among **all nonzero eigenvalues**, with $\gamma,\omega>0$. Entropy production $\sigma$ is in units of Boltzmann's constant per unit time.

For $q=\omega/\gamma\ge1$, put $\kappa=\pi/N$. The pair is feasible precisely when $q\tan\kappa<1$. In this region the answer is

$$
\sigma_{\min}(N,\gamma,\omega)
=\frac{\omega}{\sin(2\kappa)}\log\left(\frac{1+q\tan\kappa}{1-q\tan\kappa}\right).
$$

Equality requires all forward rates to be equal and all reverse rates to be equal. Once the positive direction is chosen they are uniquely determined by $u+w=\gamma/(1-\cos(2\kappa))$ and $u-w=\omega/\sin(2\kappa)$. The finite-size manuscript proves a stronger result at given affinity $A>0$. With $X=A/(2N)$,

$$
\frac{\omega^2}{\gamma\sigma}
\le \cos^2\kappa\,\frac{\tanh X}{X}.
$$

At $\gamma=1,\omega=2$ the minimum is about $5.2742$ for ten states and $4.9827$ for eleven. The cost decreases strictly as $N$ increases.

## What changes beyond this setting?

- **Any finite size.** When $q\ge1$, the sharp infimum is $\omega^2/\gamma$. Every finite ring lies strictly above it. Homogeneous rings approach it at the prescribed pair.
- **Continuous clocks.** Smooth elliptic overdamped circle diffusions satisfy the non-strict bound. Equality characterizes constant drift and diffusivity after a smooth change of coordinate.
- **Lower frequency.** For every prescribed $0<q<1$ there are both finite rings and circle diffusions below $\omega^2/\gamma$. Section 9 of the finite-size manuscript locates a [threshold for local optimality](paper/figures/finite-onset.pdf) of uniform rates. The [weak-oscillation paper](output/pdf/low.pdf) gives the global cost as a one-variable minimization.
- **Faster modes.** A faster oscillatory pair can have exactly prescribed decay and frequency while stationary cost tends to zero. An observable may suppress the slowest mode. On one [32-state ring](paper/figures/spectrum.pdf), the first and fourth pairs both oscillate faster than they decay, yet their values of $\omega^2/\gamma$ are about 34% and 193% of the actual cost.

Oberreiter, Seifert and Barato derived the homogeneous cost in [Eq. (10) of their preprint](https://arxiv.org/pdf/2112.01607) and reported finite-size numerical optimization. The contribution here is the proof over arbitrary positive rate profiles, including the equality conditions. The [original conjecture](https://doi.org/10.1103/PhysRevE.106.014106) also concerned general networks. Multicycle counterexamples include [Jason's 12-state example](https://doi.org/10.5281/zenodo.21461547) and [Shiraishi's asymptotic family](https://arxiv.org/abs/2609.34352). The ring version is discussed in [Ito's September 2026 talk, slide 11](https://sosuke110.com/Dynamicalsystems2026.pdf#page=11).

## When the frequency is low

Write $p=\gamma/\omega$, the reciprocal of $q$ above. The infimum of $\sigma/\gamma$ over rings of arbitrary finite size stays positive for each fixed $p$. At large $p$ it becomes exponentially small.

$$
D_\infty(p)\sim \pi^2p^2\exp(-\pi p).
$$

To approach that equivalent, the number of states must grow faster than $p^2$. Adjusting the two outgoing rates at just **one slow site** in a homogeneous ring is sufficient. At $N$ proportional to $p^2$ the [finite-size multiplier](paper/figures/low-size.pdf) is strictly above one.

The third paper derives an exact scalar optimization for every prescribed leading pair. At fixed size the optimizer is a positive ring. The infimum over sizes is attained in the larger class of smooth elliptic circle diffusions. The construction uses a positive Bloch solution of a periodic Schrödinger equation. At decay one and angular frequency one quarter, a numerical example gives a cost near 0.000594, against 0.0625 for homogeneous diffusion. [See the two cost curves](paper/figures/low-cost.pdf).

## Reading paths

The first two proofs can be read separately. The first takes an increasing-degree limit and establishes the bound needed for circle diffusions. The second keeps the period finite and rederives its shared steps, including the semicircle sign in Appendix C. Earlier uses of the critical-value variation in passage-time problems appear in [Sharp bounds on entropy first-passage fluctuations](https://github.com/R1kieL/ring-passage-cumulants/blob/v0.1/output/pdf/ring_passage.pdf) and [Yioráen II, pp. 7–9](https://doi.org/10.5281/zenodo.25540628).

| Question | Manuscript and pages | What to check |
| --- | --- | --- |
| How can all rate profiles be compared? | All sizes, 3–6 and fixed size, 3–5 | A gap of the periodic discriminant is varied while the angle of the complex root stays fixed |
| Where does the sharp infimum come from? | All sizes, 7–12 | A slit in an infinite quadrant, positive mixtures of semicircles, five polynomial checks |
| Which measurements are safe? | All sizes, 13–17 | Diffusion rigidity, the speed perturbation, a one-site bottleneck and two exact examples |
| What changes at fixed size? | Fixed size, 5–14 | Periodic reflections of the slit yield a Gaussian mixture. Planar disks acquire a Bessel weight |
| Why does equality force uniform rates? | Fixed size, 15–16 | Strict kernel comparisons, a closed-gap discriminant and two arithmetic–geometric mean equalities |
| When can modulation lower cost? | Fixed size, 17–19 | A local derivative and a perturbation that splits a single band edge to first order |
| How are the hard signs verified? | Fixed size, 20–23 | An angle table, interval bounds after removing a vanishing factor, and the ordinary semicircle sign |
| What replaces the quadratic cost at low frequency? | Weak oscillations, 4–11 | Curvature of a Pick function and a family with one slow site |
| Does a physical ring realize the optimum? | Weak oscillations, 12–15 | Critical values, angle ordering and the Jacobi inverse |
| Where does a quantum potential enter? | Weak oscillations, 20–27 | The one-gap Lamé potential gives a diffusion attaining the limiting value and the next two asymptotic terms |

## Reproduction

Run these checks at the project root with Python 3.12. They use only the standard library and need no network access.

~~~text
python verify.py
python witnesses.py
python finite_check.py
python finite_interval.py
~~~

[verify.py](verify.py) checks 225 polynomial coefficients, 25 boundary coefficients and three large-affinity ranges. [witnesses.py](witnesses.py) uses Rouché disks and a Ky Fan inequality. For $F=\omega^2/(\gamma\sigma)$ it gives

| Ring | Pair | Certified interval for $F$ |
| --- | --- | --- |
| 32 states, one slow site | First | (0.33518, 0.33520) |
| Same 32 states | Fourth | (1.92819, 1.92820) |
| 128 states, varied speed | First, below threshold | (1.000646, 1.000647) |

[finite_check.py](finite_check.py) certifies all 36 phase comparisons, the small periods, the state budget and both finite kernel signs on 23,404 cells including internal nodes. [finite_interval.py](finite_interval.py) independently rechecks the kernel with a decimal integer lattice, monotonicity of the series and a different subdivision into 13,482 cells. Both programs decide signs with exact arithmetic.

The remaining checks and the vector figures use the [pinned packages](requirements.txt). Install them in a fresh Python environment, then run

~~~text
python -m pip install -r requirements.txt
python algebra.py
python examples.py
python finite_replay.py
python figures.py
python finite_figures.py
python bottleneck.py
python finite_correction.py
python realize.py
python low.py
python low_check.py
python low_figures.py
python -c "from pathlib import Path; Path('output/pdf').mkdir(parents=True, exist_ok=True)"
tectonic --outdir output/pdf paper/coherence.tex
tectonic --outdir output/pdf paper/finite.tex
tectonic --outdir output/pdf paper/low.tex
~~~

The reference PDFs were built with Tectonic 0.17.0 and `SOURCE_DATE_EPOCH=1798675200`. A Tectonic installation without a populated bundle cache needs access to its TeX resources on the first run.

- [algebra.py](algebra.py) rederives rational identities in SymPy and verifies the semicircle sign on 148 rectangular cells by Bernstein subdivision.
- [examples.py](examples.py) compares direct generator spectra and stationary currents with transfer matrices, uniform-ring formulas, the perturbation coefficient and single-site determinants.
- [finite_replay.py](finite_replay.py) rederives the periodic shifts, the regularized kernel identities and the semicircle signs. It also tests explicit generators with stationary currents and both sides of the local instability.
- [bottleneck.py](bottleneck.py) and [finite_correction.py](finite_correction.py) test the slow-site construction, moment identities and corrections. The very large rings use a transfer matrix power.
- [realize.py](realize.py) reconstructs positive finite rates. For example, run `python -B realize.py 4 3 1.45` to specify four states, $p=3$, half-affinity 1.45 and decay one. It checks the full spectrum and stationary current.
- [low.py](low.py) computes numerical trial values on the one-gap family. [low_check.py](low_check.py) tests the symbolic identities and checks the original spectral integrals and Fourier projection independently.
- [figures.py](figures.py), [finite_figures.py](finite_figures.py) and [low_figures.py](low_figures.py) regenerate ten vector figures using ReportLab.

Direct matrix calculations are floating-point diagnostics. The conformal mapping, compactness and integral equation arguments require mathematical review. The package contains no formal proof assistant verification. OpenAI Codex participated in derivation, writing, implementation and checking. These unsigned working manuscripts have not had independent human peer review. No claim of literature priority is made.
