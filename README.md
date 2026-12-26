# How Much Entropy Can a Noisy Clock Save with Equilibrium Exchange?

**Banseok Woo** · Preprint, 26 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Programs](code/paper/README.md) · [Citation](CITATION.cff)

A clock that is subject to noise keeps its rhythm for a finite number $N$ of periods. Oberreiter, Seifert and Barato conjectured in 2022 that it produces an entropy of at least $4\pi^2N$ per period, in units of $k_B$, if $N\ge1/(2\pi)$. Here $N$ is read off from the leading eigenvalue of the Markov generator. The conjecture is false in general. This paper determines by how much it can fail for clocks that consist of several rings of states, called layers, if the exchange between the layers is in detailed balance.

## Main results

- **The violation is bounded.** If the rates do not depend on the phase, the entropy production per period satisfies $`\Delta S>4\pi^2N-C_*`$ for any number of layers, where $`C_*=\frac{\pi}{4}B(\frac34,\frac12)^2=4.50988\ldots`$ and $B$ is the beta function (Theorem 1.2).
- **The constant is optimal.** Clocks with many layers and large $N$ come arbitrarily close to it (Theorem 1.2).
- **The assumption on the phase is needed.** If the exchange rates may depend on the phase, no such constant exists, even if the exchange is still in detailed balance (Theorem 1.3).

## Relation to earlier work

The paper does not claim the refutation of the conjecture. Counterexamples are due to Jason, Shiraishi and Newton, and Newton showed that two layers with equilibrium exchange can already violate it. Section 1 of the paper describes what is new and what is not, with references.

## Scope and limitations

$N$ is a property of the spectrum. In the clocks that approach the constant, the oscillating mode sits in a layer whose probability tends to zero. The result is therefore not a bound for the cost of an observed signal. The exact minimum for a given finite $N$ remains open.

## Programs

The programs need Python 3 and numpy. They reproduce the numerical examples and are not used in the proofs. See [code/paper/README.md](code/paper/README.md) for the commands.

## AI disclosure

This paper grew out of my interest in the thermodynamic limits of small systems. I supervised an automated research workflow. AI agents proposed the specific problem, developed the mathematical proofs, wrote the programs, and drafted and revised the manuscript. Separate automated reviewers examined the proofs, the references, and the numerical values. Appendix B of the paper names the models.

I reviewed the hypotheses and conclusions of Theorems 1.2 and 1.3 and the main ideas of their proofs. I have not independently verified every step of the proofs in this paper. I take responsibility for the contents of this paper and welcome corrections.

This preprint has not undergone external human peer review.

## Licensing

The [MIT License for code](LICENSE-CODE.md) covers the Python programs in `code/paper`. The paper (PDF and LaTeX) and other documents carry no separate license. Please use the [citation information](CITATION.cff) when citing the result.
