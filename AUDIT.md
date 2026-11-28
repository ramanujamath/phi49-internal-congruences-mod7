# Audit notes

This compares the revised manuscript with the draft `phi49_submission_ready.pdf` (19 pages).

## Verdict

**I found no mathematical error, and every finite certificate in the paper reproduces exactly.** I wrote an independent implementation (`verification/`) and used it to recompute:

- Prop. 2.1, identity (1), 1+8y = (φ(−q⁷)/φ(−q))⁴, and the Amdeberhan–Merca formula. Each was checked well beyond the coefficient count that the divisor bound requires.
- The cusp-order tables and the cusp values at C = [1/7].
- Lemma 4.2's exception lists, on the paper's reduction rectangle and on a rectangle 7× larger. These use the π^(1) formulas as quoted from Banerjee–Smoot.
- Lemma 5.1, including its eight printed coefficients.
- Lemma 5.3: the exact decomposition of E₁ with both valuation vectors, the mod-49 certificate, and E₁(C) = 0.
- Lemmas 8.1 and 8.2, and H₀ with its valuation vectors and its reduction mod 7.
- **Lemma 8.3:** all 195 coefficients of K, solved exactly over Q. The full Table 1 matches entry by entry, and so does the mod-343 cross-check (196, 196, 49).
- Section 6: the four matrix factorizations; the eta phases −49/12, −2, −1/12, 1/4 and −49/12, −2, −1/3, −1/4 (exact Dedekind sums); the commutation matrices γ_j, including the printed closed form. The identities (3)–(5) were also checked numerically, with relative error about 10⁻¹².
- Section 7: congruences (6) and (7), and the form 𝓗 ≡ h (mod 7). The twist congruence holds through the Sturm bound 336, which equals (24/12)·[SL₂(Z):Γ₀(98)] = 2·168.

**Direct test of the theorems.** I computed p̄₄₉(n) and the Ψ₄₉ coefficients mod 7⁸ for n ≤ 7⁶ = 117649. Every statement holds for r = 1, 2, 3, 4:

- Theorem 1.1 and Theorem 1.2.
- Theorem 1.3, checked coefficient by coefficient.
- Corollary 1.4, the extra power of 7.
- Corollary 1.5, the exact valuation r.

## Points corrected or clarified in the revision

1. **Theorem 1.3 is a congruence of q-series, not of polynomials in x, y.** For example, E₁'s polynomial reduces mod 7 to 6x² + 6x³ + 2y + 2xy, which is not h = x + 2x² + y. The two agree only after using r_L ∈ Z[[q]]; the draft's Section 7 does this, but the theorem statement does not say so. The revision says "coefficient by coefficient", and Section 7 notes that the polynomial forms differ.
2. **The form H in (8) was hard to read.** The intended form is 2(Δ − Δ₂²/Δ)² + E₆²(Δ − Δ₂²/Δ + Δ²/Δ₂) − E₆⁴. The other natural reading has terms of weight 12 and 24, so it is not a modular form. The revision displays the formula unambiguously, calls it 𝓗, and checks its weight.
3. **Notation clashes.**
   - φ (the theta function) and ϕ₄₉(n) (its coefficients) looked alike. The counts are now p̄₄₉(n); the coefficients of ψ₄₉ are now t₄₉(n).
   - T meant both 1+8y and the operator U₇/7. These are now w and 𝒯.
   - X meant both 1+8x and X₀(14); 1+8x is now u.
   - H meant both the Section 7 form and H₀, H₁; the form is now 𝓗.
   - A, B meant both eta quotients and polynomial parts; the eta quotients are now 𝒜, ℬ.
4. **Lemma 3.1.** The revision adds why f(τ) → f(C) when τ approaches the cusp vertically.
5. **Section 4.** The draft says "We use the published formulas". The revision states that the π^(1) functions are quoted from Banerjee–Smoot, and explains in words what the clipped weights and the lattices W measure.
6. **Definitions.** Cusps, modular functions, L(d[0]), dim L(d[0]) = d, U_m, R = Z₍₇₎, Z₇, internal congruences, quadratic twists and the Sturm bound are now defined before they are used. The divisor-degree "identity certificate" is stated once, in Section 2.
7. **Appendix A.** It referred to an ancillary script, `phi49_certificate.py`, and a JSON file that were not provided. The revision describes the algorithm and points to this repository, whose programs recompute every certificate.
8. **Small corrections.** The author's address was added at the top ("Phase II"). A short AI-assistance statement was added alongside the original author-contributions statement.

## Not checked

- The general expansion theorem of Banerjee–Smoot [Theorem 3.1] behind Lemma 4.3, and the exact form of their π^(1) functions. These are used as quoted.
- The infinite families themselves cannot be checked exhaustively. The direct checks for r ≤ 4 are consistent with them.
