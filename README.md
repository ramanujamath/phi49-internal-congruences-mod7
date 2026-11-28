# Genus-one internal congruences for Ramanujan theta quotients at the prime 7


Let p̄₄₉(n) be the number of 49-regular overpartitions of n. Their generating function is Φ₄₉(q) = φ(−q⁴⁹)/φ(−q). The paper proves:

* **Theorem 1.1:** p̄₄₉(7^{r+1} n) ≡ p̄₄₉(7^r n) (mod 7^r) for all r ≥ 1.
* **Theorem 1.2:** the shifted companion family for Ψ₄₉(q) = ψ(q⁴⁹)/ψ(q), obtained through an Atkin–Lehner involution.
* **Theorem 1.3:** the normalized differences (p̄₄₉(7^{r+1} n) − p̄₄₉(7^r n))/7^r are ≡ 5^{r−1}·[qⁿ]h (mod 7), where h = x + 2x² + y.
* **Corollaries:** an extra power of 7 when n ≡ 0, 3, 5, 6 (mod 7), and the modulus 7^r is sharp.

The method works on the genus-one curve X₀(14). It uses the Banerjee–Smoot coordinates and localization lattices, together with the cusp [1/7], which U₇ fixes.

## Contents

| Path | What it is |
|---|---|
| `manuscript/phi49_internal_congruences.tex` / `.pdf` | Revised paper (12 pages) |
| `verification/` | Python checks: exact integer and rational arithmetic, plus numpy for the modular-arithmetic congruence checks |
| `verification/run_all_output.txt` | Output of the latest full run |
| `AUDIT.md` | Audit notes |

## Verification

```bash
cd verification
python3 run_all.py        # about 2.5 minutes
```

| Script | What it checks |
|---|---|
| `check_weights.py` | Clipped weights and Lemma 4.1. Lemma 4.2: the exact exception lists, each with defect 1, on the paper's finite rectangle and on m, r ≤ 200 |
| `check_cusps.py` | Ligozat orders of z, y₀ on X₀(14) and of F on X₀(98). The cusp values z(C) = 1/8 and (1+8y)(C) = 0, computed numerically. Lemma 3.1 |
| `check_identities.py` | Prop. 2.1; identity (2.3); 1+8y = (φ(−q⁷)/φ(−q))⁴; the Amdeberhan–Merca formula; Lemma 5.1. Lemma 5.3: E₁ as an exact polynomial, its valuation vectors, the mod-49 certificate, and E₁(C) = 0. Lemmas 8.1–8.2. H₀ and (8.6) |
| `check_parity_defect.py` | **Lemma 8.3.** Solves for all 195 coefficients of K in L(196[0]) exactly. Checks the ω^(1) bounds, K(C) = 0 and the mod-343 cross-check, and that **Table 1 matches exactly** |
| `check_atkin_lehner.py` | Section 6: the matrix factorizations; the eta phases from exact Dedekind sums; the commutation matrices γ_j. (6.1) and (6.2) checked numerically |
| `check_congruences.py` | **Theorems 1.1–1.3 and Corollaries 1.4–1.5 checked directly** for r ≤ 4, from the coefficients of Φ₄₉ and Ψ₄₉ up to q^117649 (= 7⁶). Section 7: the twist congruence through the Sturm bound q³³⁶ |

## Building the PDF

```bash
cd manuscript && latexmk -pdf phi49_internal_congruences.tex
```
