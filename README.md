# Proof & Verification of OpenProblems `problem:441423193109`

Complete proof and machine-checked finite-case verification of **Conjecture 1** from:

- H. Ly and E. Soljanin, *"On the Redundancy of Function-Correcting Codes over Finite Fields"*, [arXiv:2504.14410v4](https://arxiv.org/abs/2504.14410) (July 2025) / ISTC 2025.

## Summary of Result

Let $B(k, t) := \dfrac{t \log_2(2k)}{1 - \frac{t}{k}\log_2 e}$.

1. **Missing domain condition ($k < t \log_2 e$)**: Strictly as written without $k > t \log_2 e$, both Theorem 1 ($q=2$) and Conjecture 1 fail whenever $k < t \log_2 e$ (e.g., $q=3, k=2, t=2$: $q < k+2t$, while $B(2,2) \approx -9.035 < 0 < 4 \le r_f(2,2)$).
2. **Complete proof in the intended regime ($k > t \log_2 e$)**: For **every** prime power $q \ge 2$, **every** $t \ge 1$, **every** $k > t \log_2 e$, and **every** function $f : \mathbb{F}_q^k \to \operatorname{Im}(f)$ with $|\operatorname{Im}(f)| \ge 2$,
   $$2t \le r_f(k, t) < \frac{t \log_2(2k)}{1 - \frac{t}{k}\log_2 e}.$$
   See [PROOF.md](PROOF.md) for the complete self-contained proof (Master BCH Reduction + Hamming codes for $t=1$ + exact Varshamov bound on 19 ternary pairs), which also repairs the binary BCH shortening step in Theorem 1.

## Independent Verification Scripts

Both `verify_441423193109.cpp` (C++17, `__int128` exact Varshamov checks) and `verify_441423193109.py` (Python 3, 50-digit `Decimal` arithmetic + exact arbitrary-precision integer Varshamov checks) verify:

- Explicit domain counterexample $(q=3, k=2, t=2)$ when $k < t \log_2 e$.
- All analytical constants and threshold inequalities in Cases 1–6 of `PROOF.md`.
- Exhaustive verification of all **23,780** finite pairs at $(q=5, t \ge 2, m \in \{3, 4\})$ via shortened $5$-ary BCH.
- Exhaustive verification of all **26,868** finite pairs at $(q=3, t \ge 2, m \in \{2, 3, 4, 5, 6\})$ via shortened $3$-ary BCH (26,849 pairs) plus exact integer Varshamov bound (19 pairs).
- Direct verification of the $q$-cyclotomic coset bound $|T| \le c_q(t) m$ across small prime powers.

## Run Locally

```bash
g++ -O3 -std=c++17 -Wall -Wextra -Werror verify_441423193109.cpp -o verify && ./verify
python3 verify_441423193109.py
```
