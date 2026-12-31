# How many states does a clock need?

A molecular clock has a slowest nonstationary mode with decay rate 1 and angular frequency 2. You can spend 5 units of entropy per unit time. **Could ten states be enough?**

<p align="center"><a href="reading/output/pdf/guide.pdf"><img src="reading/frontispiece.svg" width="495" alt="Eleven stations around a clock face. The eleven-state ring meets the budget by less than 0.018." /></a></p>

**[Run the clock calculator online](https://r1kiel.github.io/markov-ring-coherence/)** · [Download offline HTML](https://github.com/R1kieL/markov-ring-coherence/releases/download/v0.1/experiment.html) · [Check the numbers](reading/reproduce.md)

[11-page illustrated guide](reading/output/pdf/guide.pdf) · [Guide PDF](https://github.com/R1kieL/markov-ring-coherence/releases/download/v0.1/guide.pdf) · [Full project ZIP](https://github.com/R1kieL/markov-ring-coherence/releases/download/v0.1/markov-ring-coherence-v0.1.zip) · [Release v0.1](https://github.com/R1kieL/markov-ring-coherence/releases/tag/v0.1)

The angle alone allows seven states. Entropy production rules out seven through ten. The ten-state minimum is **5.2742** and the eleven-state minimum is **4.9827**. Repeating the same forward and reverse rates on every edge is optimal here.

## Tighten the budget

[Set the budget to 4.01](https://r1kiel.github.io/markov-ring-coherence/#tight). The smallest affordable ring grows to **97** states. At 4, no finite ring suffices. The experiment runs offline.

For an exact check of the original comparison, use Python 3.12 from this directory. Only the standard library is needed.

```sh
python -I -S -B reading/demo.py
```

## Which conclusion survives a change of assumptions?

| Question | Start with the figure | Follow the proof |
| --- | --- | --- |
| Can uneven rates save entropy at fixed size? | [The two rates](reading/output/pdf/guide.pdf#page=5) | [Fixed size, pp. 1–2 and 15–16](output/pdf/finite.pdf#page=1) |
| What if the visible pair decays faster than another mode? | [Two pairs on one ring](reading/output/pdf/guide.pdf#page=8) | [Heterogeneous rings, pp. 16–17](output/pdf/coherence.pdf#page=16) |
| How little can a weak oscillation cost? | [The slow site](reading/output/pdf/guide.pdf#page=10) | [Weak oscillations, pp. 2–11](output/pdf/low.pdf#page=2) |

The example assumes a continuous-time nearest-neighbor Markov ring with positive rates in both directions, no branches or chords, and entropy in Boltzmann units. The pair must lead **all** nonzero modes. The homogeneous optimum for the example belongs to the regime $\omega\ge\gamma>0$. [Oberreiter, Seifert and Barato](https://arxiv.org/pdf/2112.01607#page=3) obtained the homogeneous formula. The proof here allows arbitrary positive rate profiles on a single ring.

## Working papers

- [The dissipation–coherence bound for heterogeneous Markov rings](output/pdf/coherence.pdf) · 18 pages · [LaTeX](paper/coherence.tex)
- [The least dissipative Markov ring at a fixed number of states](output/pdf/finite.pdf) · 24 pages · [LaTeX](paper/finite.tex)
- [Optimal dissipation for weakly coherent Markov rings: An exponential law, a state-count threshold and a one-gap diffusion](output/pdf/low.pdf) · 29 pages · [LaTeX](paper/low.tex)

[Full results and reproduction](RESEARCH.md) · [Review map](REVIEW.md) · [Manuscript sources](paper/) · [Guide sources and build](reading/BUILD.md) · [File checksums](SHA256SUMS)

Three unsigned working papers developed with OpenAI Codex. Independent human peer review is pending.

## Citation and reuse

[Paper citations](CITATION.bib) · [Software citation](CITATION.cff) · [License](LICENSE) · [Research portfolio](https://github.com/R1kieL) · [![Reproduction checks](https://github.com/R1kieL/markov-ring-coherence/actions/workflows/reproduce.yml/badge.svg?branch=main)](https://github.com/R1kieL/markov-ring-coherence/actions/workflows/reproduce.yml?query=branch%3Amain)

Cite the manuscripts by title. The original papers, guide and figures use CC BY 4.0 with attribution to R1kieL. The code uses MIT. The bundled typefaces retain their [own terms](reading/BUILD.md#type).

The [download checksums](https://github.com/R1kieL/markov-ring-coherence/releases/download/v0.1/SHA256SUMS) cover the release assets. The [repository manifest](SHA256SUMS) covers the current checkout. The complete ZIP carries its own manifest. To reproduce those downloads, check out `v0.1` and run `python -I -S -B release.py`. The experiment in the project uses relative links. The single-file download links to the same documents at v0.1 on GitHub. Both run offline.
