# An outer-window estimate for restricted difference bases

Ronak Patel (Avon Labs) · December 13, 2026

[Read the paper (PDF)](paper/restricted-difference-basis-lower-bound.pdf) · [LaTeX source](paper/restricted-difference-basis-lower-bound.tex) · [Verification receipt](RUN_RECEIPT.md)

For a positive integer $n$, a restricted difference basis is a set $A \subseteq \lbrace 0,\ldots,n\rbrace$ whose differences include every integer from $1$ through $n$. At a maximizing parabolic window, the unused portion of a local Fourier bound controls the contribution of the excess autocorrelation outside the window. Six trigonometric majorants and a polynomial inequality in two variables complete the estimate.

**Theorem.** Every such basis satisfies

$$100000|A|^2 > 243471 n.$$

Consequently the limiting squared minimum size divided by $n$ satisfies $c_{\mathrm{rest}} \ge 2.43471$.

## Reproduce the finite checks

Run both commands from the repository root with Python 3.10 or later and assertions enabled. Both use only the standard library and the shared [integer certificate](certificates/witness.json).

```sh
python3 -B verify_primary.py
python3 -B verify_independent.py
```

The primary program uses rotations and Bernstein coefficients. The independent program uses direct cosine evaluation and rational interval subdivision. Expect exit code 0 from each and 15 and 18 deliberate rejections, respectively. The checks cover finite inequalities and difference sets. The analytic argument is in the paper.

## Scope and attribution

The increase of $10^{-5}$ over [Uyar’s restricted bound of 2.43470](https://aliuyar.dev/math/difference-bases-autocorrelation-constant/) uses Uyar’s parabolic maximum and Fourier majorants. The paper makes no global priority claim, leaves the disputed Yang–Liao argument unresolved and gives no improvement for unrestricted bases. The unrestricted upper bound $360^2/49109$ reproduces the [AlphaEvolve witness score](https://arxiv.org/pdf/2511.02864).

AI tools assisted development and writing. An independent AI reviewer examined the argument and both verifiers in two rounds. This review provides no human peer-review endorsement or formal verification of the proof.

The [license](LICENSE) covers the code and certificate under MIT and the manuscript under CC BY 4.0.
