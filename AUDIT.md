# Audit and revision history

This source-level review concerns the [original snapshot](https://github.com/Aky-lab/abc-papers-hub/tree/c538fbf5e6ece1dc50afbeb31adf084d5f46ce9c/drafts/effective-shimura-divisor-abc). The main mathematical claims remain open for independent review.

## Release v1.0.1 helper audit

The example in Python suite 4 previously sampled five odd primes for a statement about every odd prime. The revised check computes the gcd of the component orders exactly. Suite 3 checks the new exponent 3175 and certifies integer logarithms by consecutive powers. Optimized Python now exits before running the assertion-based suites. A source review of the seven Lean statements found no correction necessary to the identities. Their scope is local algebra.

## December 2 revision

Lemma 4.1(2) now supplies a numerical bound for the optimal quotient. The proof treats squarefree conductors and small conductors supported on 2 and 3 first. It then adds a generator at a prime already dividing the odd level. It estimates the spread of normalized vertical orders of a differential using the special-fibre intersection numbers and the genus formula. Both estimates carry the same tame level index, giving an exponent of 1584 independent of that level. The forgetful cover has cyclic diamond group, so the induced rational isogeny has cyclic kernel and its degree contributes at most 7 to the 2-adic valuation. Pasten's newform-case inequality then gives 3175. These geometric steps are mathematical arguments in the revised manuscript. The supplied Lean and Python files cover the original helper results.

The revision also clarifies the role of the minimum in Remark 1.6 and handles bounded conductors and large epsilon explicitly in Theorem 1.3. The findings below refer to the December 1 version. The revised argument awaits independent review.

## The effective constant in Theorem 1.3

Lemma 4.1(2) needs an effectively obtainable uniform upper bound for the Manin constant. The argument bounds a congruence exponent by 10, but it also invokes the integral-model comparison in Pasten's Theorem 10.4. That theorem states uniform boundedness as the auxiliary level varies. Restricting the other parameters to seven tuples permits a finite maximum once their bounds are known. The manuscript supplies neither an algorithm to bound each tuple nor a reference stating effective bounds for them. The comparison input must be traced independently of the congruence argument. This leaves the claimed effectivity of Theorem 1.3 and the specialized threshold in Corollary 1.5 unresolved in this review. [Pasten, Sections 10.2–10.4](https://arxiv.org/pdf/1705.09251#page=44)

The same paragraph begins with the assumption that the conductor exponent at 2 lies between 2 and 8. The manuscript's own triple (3,32,35) gives an integral model with odd c4 and discriminant of valuation 2, hence multiplicative reduction and conductor exponent 1. State the semistable cases separately using the known Manin-constant result cited in Pasten's Section 10.2.

## The integrality and transfer arguments

In Section 2, the arithmetic inequality uses complete orbits with equal multiplicity on each orbit, consistent with the sum over embeddings in Pasten's Proposition 14.2. Dividing the local count by the surviving orbit size produces the exponent 5/12 after Jensen's inequality, subject to the geometric and arithmetic inputs. In Section 3, substituting the proposed shell count gives the three displayed powers of N, each smaller than the power in the lower bound for the orbit size. The arguments still require specialist verification of the optimal-embedding counts and the identification of their weights with the analytic CM points. [Pasten, Proposition 14.2](https://arxiv.org/pdf/1705.09251#page=58)

Section 5 balances the two exponent contributions at beta = sqrt(theta/2), giving sqrt(2 theta). The substitution theta = 5/3 inherits the arithmetic theorem's dependencies. In Remark 1.6 one can omit the minimum and retain a true, weaker upper bound. The example explains the loss of sharpness.

## Reproducibility

All four Python suites passed with assertions enabled, including 109,375 integer commutator checks. The reported 497,204 root-count cases count combinations of residue data and scalar valuation parameters. Lean 4.36.0 accepted all seven helper lemmas. Its first lemma proves a polynomial cross-product identity, with the identification of matrix brackets supplied in the prose proof. The helpers cover local identities, finite examples and exponent calculations. The global inequalities require the paper's mathematical arguments.

Tectonic compiled the standalone source. It reported an overfull box of 2.87 pt at line 173 and an underfull box at line 604. The repository includes the author's original PDF.
