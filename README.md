# Mock theta functions and the Erdős multiplication table

Paper by Sarvananda (sarvananda.badrika@proton.me).

- [Paper (PDF)](paper/mock-theta-lacunarity.pdf)
- [LaTeX source](paper/mock-theta-lacunarity.tex)

## Results

Let f, φ, ψ, ω, ν, ρ be the third order mock theta functions, and multiply each by its natural infinite product, for example (q;q)_∞ ν(q) or (q⁴;q⁴)_∞ ψ(q).

1. **Exact formulas.** The coefficients are built from sums of a real character over the divisors d of an integer D with d² below a multiple of D.
2. **Lacunarity.** For each of the six series, the number of nonzero coefficients up to x has exact order x / ((log x)^δ (log log x)^(3/2)), where δ = 1 − (1 + log log 2)/log 2 = 0.0860….
3. **Characters.** The same order holds for the number of D ≤ x with Σ χ(d) ≠ 0, summed over d | D with d² < κD, for any nonprincipal real character χ and fixed 0 < κ < 1.
4. **Values.** The coefficients of (q;q)_∞ ν(q) vanish for almost all n, and they take every integer value infinitely often.

## Verification (optional)

The proofs do not depend on computation. The script compares the formulas in Section 2, and the half Lerch formula in Section 6, with the defining q-series in exact integer arithmetic. It needs only Python 3.

```
python3 verification/verify_formulas.py 1500
```

Output:

```
nu           n <= 1500: OK
psi          n <= 1500: OK
omega        n <= 1500: OK
rho          n <= 1500: OK
f            n <= 1500: OK
phi          n <= 1500: OK
half Lerch   n <= 1500: OK
```
