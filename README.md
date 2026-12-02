# Draft Paper 1: Effective Shimura-Curve Integrality Bounds and an Effective $R^{5/3+\varepsilon}$ Divisor-Product Estimate for $abc$-Triples

**December 2 revision.** Lemma 4.1(2) now derives the uniform bound $|c_f|\le 2^{3175}$ for the optimal quotient in the Frey isogeny class. See the [audit and revision history](AUDIT.md).

**Status:** Candidate research manuscript subjected to multiple rounds of adversarial AI-assisted mathematical and computational review. The principal theorems remain unverified by independent human referees. Prepared for public release for mathematical scrutiny and reproducibility.  
**Project direction & correspondence:** Akram Younso · [AkramYounso@protonmail.com](mailto:AkramYounso@protonmail.com)

## Core Claims (Strictly Scoped)
1. **Theorem 1.1 (`5/12` Integrality Bound via Complete-Orbit CM Averaging):** Halves Pasten (*JNT* 2024)'s $\frac{5}{6}+\varepsilon$ Shimura-curve integrality exponent to $\frac{5}{12}+\varepsilon$ directly via a self-contained Complete-Orbit CM Averaging theorem (Proposition 2.3) and rank-$3$ trace-zero Eichler lattice geometry ($\lambda_1\lambda_2 \ge \sqrt{N}$).
2. **Theorem 1.2 (`1/3` Integrality Bound via Thin-Locus Excision):** Sharpens to $\min(\frac{1}{3}\log N + \frac{1}{4}\log M_{\mathrm{sq}}, \frac{5}{12}\log N) + \frac{1}{2}\log M + \varepsilon\log N$ via a uniform weighted orbital count (all overorders $\mathcal{O}_f$, both orientations, consistent right-coset lifting $S_1 \backslash \Gamma_1 / \Gamma_M$, and uniform-$R$ splitting at $R = N^{2/3}$ with $\alpha = 6e/7$) and an independent parameter $\varepsilon_{\mathrm{geom}} = \eta/4$.
3. **Theorem 1.3 (Effective $d(abc) \le K_{\mathrm{eff}}(\varepsilon)\, R^{5/3+\varepsilon}$):** Eliminates Faltings's theorem and Siegel's theorem for Frey–Hellegouarch curves using RZB (2015) at $\ell=2$, a 2-case Brauer–Nesbitt + RSZB (2022, Cor. 1.3.1) proof at $\ell=3$, Mazur–Kenku at $\ell \ge 5$, elementary Fermat descent on $x^4+y^4=2^k z^4$ and $z^4-y^4=2^k x^4$ (with per-$\ell$ quantifier $\forall\ell\,\exists r_\ell$), and an explicit effective $K_{\mathrm{FH}}$ dependency chain through Pasten's switching lemmas into $\operatorname{denom}(\gamma_{D,M,E})$. *(Bounds $d(abc)$, not $c$ itself.)*
4. **Corollary 1.5 (Optimized Effective Divisor-to-Height Transfer):** Yields explicit constant $\sqrt{10/3} + \varepsilon$ (vs. $4/\sqrt{3} + \varepsilon$ at $\theta = 8/3$) with effective threshold $R_0(\varepsilon)$, taken honestly in $\min$ with Stewart–Yu's $\kappa_{\mathrm{SY}} R^{1/3}(\log R)^3$.

## Files
- [`paper.pdf`](paper.pdf) — Compiled `amsart` PDF.
- [`paper.tex`](paper.tex) — Full LaTeX source.
- [`lean/AlgebraicHelpers.lean`](lean/AlgebraicHelpers.lean) — 7 standalone algebraic/modular helper lemmas (Lean 4.36.0, `0` warnings, `0` errors, `0` `sorry`). *Explicitly scoped as algebraic helpers only.*
- [`verify/verify_helpers.py`](verify/verify_helpers.py) — 4 computational helper suites (pure Python stdlib).

## Verify Locally
```bash
lean lean/AlgebraicHelpers.lean
python verify/verify_helpers.py
```

## Invitation to researchers

I invite researchers interested in AI-assisted mathematical discovery to start with Theorem 1.3. For coprime positive integers $a+b=c$, it bounds the number of divisors of $abc$ in terms of the product of its distinct prime factors. To see where the exponent $5/3$ comes from, follow the Shimura-curve estimates in Theorems 1.1 and 1.2 into the proof of Theorem 1.3. The [manuscript and source archive](https://github.com/Aky-lab/effective-shimura-divisor-abc/releases/tag/v1.0.1) give a fixed version to cite or review.

I am seeking frontier-model access and compute credits to continue this independent programme. One concrete use would be to build on the seven [Lean helper lemmas](lean/AlgebraicHelpers.lean) by formalizing the exponent calculations that turn the Shimura-curve estimates into the divisor bound. This would let readers check that deduction in Lean and see exactly which geometric estimates it assumes.

Akram Younso · [Project contact](mailto:AkramYounso@protonmail.com)
