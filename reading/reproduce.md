# Check the eleven-state result

Run these commands from the project root with Python 3.12. All three scripts use the standard library.

~~~sh
python -I -S -B reading/demo.py
python -I -S -B finite_check.py
python -I -S -B finite_interval.py
~~~

## The two comparisons

The slowest nonzero pair is $-1\pm2i$ and the entropy budget is 5 per unit time. Write $\kappa=\pi/N$. The strict angle condition $2\tan\kappa<1$ first holds at seven states. For each feasible size, [Theorem 1 of the fixed-size paper](../output/pdf/finite.pdf#page=1) gives the least possible entropy production as $2\log((1+t)/(1-t))/\sin(2\kappa)$, where $t=2\tan\kappa$.

| States | Rational bounds for the minimum | Budget |
| ---: | --- | --- |
| 10 | $5.2741755<\sigma_{\min}<5.2741756$ | Exceeded |
| 11 | $4.9826991<\sigma_{\min}<4.9826992$ | Met |

[demo.py](demo.py) bounds $\pi$ by Machin's formula, encloses the trigonometric factors with alternating series and adds a geometric tail to the positive series for the inverse hyperbolic tangent. The comparison uses fractions throughout. Strict decrease with size makes eleven minimal. A final floating-point check recovers the pair from the uniform rates and computes the stationary cost independently as $J N\log(u/w)$.

## What to try

Open the [interactive study](https://r1kiel.github.io/markov-ring-coherence/) or its [offline copy](experiment.html). Change the budget from 5 to 4.01, then to 4. The first affordable size rises to 97 and then disappears. Every finite ring costs strictly more than the limit $\omega^2/\gamma$. Select a plotted point to inspect the rates at that size. The browser uses ordinary floating-point arithmetic.

[finite_check.py](../finite_check.py) and [finite_interval.py](../finite_interval.py) check the difficult signs in [Appendices A and B](../output/pdf/finite.pdf#page=20) with separate integer interval implementations for the kernel. The analytic reduction requires mathematical review. The calculator assumes $\omega\ge\gamma$, a simple bidirectional ring and a leading pair. The [low-frequency paper](../output/pdf/low.pdf) treats smaller frequency ratios. [Full reproduction instructions](../RESEARCH.md) cover all three papers.
