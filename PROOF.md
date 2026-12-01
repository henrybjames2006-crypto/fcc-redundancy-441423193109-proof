# Complete Proof of Conjecture 1 of Ly & Soljanin (arXiv:2504.14410)

**Target problem**: `openproblems.space` [`problem:441423193109`](https://openproblems.space/problem/441423193109)  
**Source paper**: H. Ly and E. Soljanin, *"On the Redundancy of Function-Correcting Codes over Finite Fields"*, arXiv:2504.14410v4 (July 2025) / ISTC 2025.

## Statement of Conjecture 1

Let $q \ge 2$ be a prime power, $k, t \ge 1$ be integers, and $f : \mathbb{F}_q^k \to \operatorname{Im}(f)$ be any function with $|\operatorname{Im}(f)| \ge 2$. Let $r_f(k, t)$ be the smallest redundancy $r$ such that a systematic $(f, t)$-FCC $c : \mathbb{F}_q^k \to \mathbb{F}_q^{k+r}$ exists, and define
$$B(k, t) := \frac{t \log_2(2k)}{1 - \frac{t}{k}\log_2 e}.$$
Conjecture 1 of Ly & Soljanin (p. 5) states that for all $q < k + 2t$ (and hence all finite fields $\mathbb{F}_q$),
$$r_f(k, t) < B(k, t).$$

---

## Theorem (Complete Resolution)

1. **Domain Condition ($k < t \log_2 e$)**: Strictly as written without the hypothesis $k > t \log_2 e$, both Theorem 1 ($q = 2$) and Conjecture 1 fail whenever $k < t \log_2 e$ (including valid parameter tuples with $k \ge 2$ and $q < k + 2t$, e.g. $q = 3, k = 2, t = 2$, where $1 - \frac{t}{k}\log_2 e = 1 - \log_2 e < 0$, so $B(2,2) \approx -9.035 < 0 < 4 \le r_f(2,2)$). This reflects a missing positivity assumption when dividing by $1 - \frac{t}{k}\log_2 e$ on p. 4 of `arXiv:2504.14410v4`. (Since $\log_2 e$ is irrational, $k = t \log_2 e$ never occurs for positive integers.)
2. **Main Theorem ($k > t \log_2 e$)**: For **every** prime power $q \ge 2$, **every** integer $t \ge 1$, **every** integer $k > t \log_2 e$ (automatically $k \ge 2$), and **every** function $f : \mathbb{F}_q^k \to \operatorname{Im}(f)$ with $|\operatorname{Im}(f)| \ge 2$, there exists a systematic linear $[k + r, k, \ge 2t + 1]_q$ error-correcting code with $r < B(k, t)$, and therefore
   $$2t \le r_f(k, t) \le r < \frac{t \log_2(2k)}{1 - \frac{t}{k}\log_2 e}.$$
   In particular, Conjecture 1 is **TRUE** across all finite fields in its intended positive-denominator domain $k > t \log_2 e$, and the proof below also repairs the binary BCH shortening gap in Theorem 1 of `arXiv:2504.14410v4`.

---

## Proof

### Preliminaries

1. **Systematic linear ECCs bound $r_f(k, t)$**: Every linear $[n, k, d]_q$ code is permutation-equivalent to a systematic linear $[n, k, d]_q$ code (select $k$ linearly independent columns of a generator matrix, permute them to the first $k$ positions, and row-reduce to $[I_k \mid P]$; coordinate permutation preserves Hamming distance). By Remark 1 of `arXiv:2504.14410v4`, any systematic $[k+r, k, \ge 2t+1]_q$ code serves as an $(f, t)$-FCC for every $f$, giving $r_f(k, t) \le r$.
2. **Shortened primitive narrow-sense $q$-ary BCH codes**: Let $c_q(t) := 2t - \lfloor 2t/q \rfloor$. For any $m \ge 1$ with $N := q^m - 1 \ge 2t + 1$, let $T = \bigcup_{a=1}^{2t} C_a \pmod N$ be the union of $q$-cyclotomic cosets modulo $N$ intersecting $\{1, \dots, 2t\}$. Every multiple of $q$ in $\{1, \dots, 2t\}$ satisfies $a = qb$ with $b \in \{1, \dots, 2t\}$, so $C_a = C_b$. Thus $T$ is the union of at most $c_q(t)$ cosets, each of size at most $m$ (since $a q^m \equiv a \pmod{q^m - 1}$), giving $|T| \le c_q(t) m$. By the BCH bound, the corresponding primitive narrow-sense $q$-ary BCH code has length $N$, minimum distance $\ge 2t + 1$, and dimension $N - |T| \ge N - c_q(t) m$. Whenever $q^m - 1 \ge k + c_q(t) m$, shortening by $N - |T| - k \ge 0$ coordinates produces a systematic linear $[k + |T|, k, \ge 2t + 1]_q$ code, so $r_f(k, t) \le |T| \le c_q(t) m$.
3. **Varshamov's Bound (1957)**: For integers $q \ge 2, k \ge 1, t \ge 1, r \ge 2t$, if
   $$\sum_{j=0}^{2t-1} \binom{k + r - 1}{j} (q - 1)^j < q^r,$$
   then greedily choosing $n = k + r$ columns in $\mathbb{F}_q^r$ so each new column avoids all $\mathbb{F}_q$-linear combinations of at most $2t - 1$ earlier columns yields an $r \times n$ parity-check matrix $H$ whose every $2t$ columns are linearly independent. Its nullspace has minimum distance $\ge 2t + 1$ and dimension $\ge k$; taking a $k$-dimensional subspace and putting it in systematic form yields $r_f(k, t) \le r$.

### Lemma (Master BCH Reduction)

Fix a prime power $q \ge 2$, $t \ge 1$, and $k > t \log_2 e$ (so $k \ge 2$ and $1 - \frac{t}{k}\log_2 e > 0$). Let $m \ge 1$ be the smallest integer such that $q^m - 1 \ge k + c_q(t) m$.

- If $m = 1$, then $q - 1 \ge k + c_q(t) > t \log_2 e + 2t - \frac{2t}{q} > 2t$, so $q > 2t$, hence $c_q(t) = 2t$ and $q \ge k + 2t + 1$. By Theorem 2 (systematic MDS code), $r_f(k, t) = 2t < B(k, t)$ since $\log_2(2k) \ge 2$ and $0 < 1 - \frac{t}{k}\log_2 e < 1$.
- If $m \ge 2$, then $q^m - 1 \ge k + c_q(t) m \ge 2 + 2t > 2t + 1$, so shortened primitive BCH gives $r_f(k, t) \le c_q(t) m$. By minimality of $m$, $q^{m-1} - 1 < k + c_q(t)(m - 1)$, i.e. $q^{m-1} - k \le c_q(t)(m - 1)$. Applying $\log_2 x \le (x - 1)\log_2 e$ to $x = q^{m-1}/k > 0$:
  $$(m - 1)\log_2 q - \log_2 k = \log_2\!\left(\frac{q^{m-1}}{k}\right) \le \frac{q^{m-1} - k}{k}\log_2 e \le \frac{c_q(t)(m - 1)\log_2 e}{k} < \frac{c_q(t) m \log_2 e}{k}.$$
  Adding $1$ to both sides gives
  $$(m - 1)\log_2 q + 1 < \log_2(2k) + \frac{c_q(t) m}{t} \cdot \frac{t \log_2 e}{k}.$$
  Therefore, **whenever the elementary condition**
  $$(\star) \qquad \frac{c_q(t)}{t}\, m \le (m - 1)\log_2 q + 1$$
  **holds**, substituting $(\star)$ into the left-hand side and dividing by $1 - \frac{t}{k}\log_2 e > 0$ yields
  $$r_f(k, t) \le c_q(t) m < \frac{t \log_2(2k)}{1 - \frac{t}{k}\log_2 e} = B(k, t). \qquad \square$$

### Exhaustive Case Analysis

**Case 1: $q = 2$, all $t \ge 1$.**  
Here $c_2(t) = t$ and $\log_2 2 = 1$, so $(\star)$ is $m \le (m - 1) + 1 = m$, which holds identically for all $m \ge 2$.

**Case 2: $t = 1$, all $q \ge 3$.**  
Let $r \ge 2$ be the smallest integer satisfying $\frac{q^r - 1}{q - 1} \ge k + r$ (equivalently $q^r \ge 1 + (q-1)(k+r)$). Shortening the $q$-ary Hamming code of redundancy $r$ gives $r_f(k, 1) \le r$.
- For all $k \ge 2$, $B(k, 1) > 4.66$: direct evaluation verifies $B(k, 1) > 4.669$ for $2 \le k \le 12$, while for $k \ge 13$ we have $B(k, 1) > \log_2(2k) \ge \log_2(26) > 4.70$. Thus if $r \le 4$, then $r < B(k, 1)$.
- If $r \ge 5$, minimality gives $q^{r-1} \le (q-1)(k + r - 1)$, hence $k > \frac{q^4 - 1}{q - 1} - 4 \ge 36$, so $k \ge 37$, and $q^{r-2} < k + r - 1$. Taking $\log_2$:
  $$(r - 2)\log_2 3 \le (r - 2)\log_2 q < \log_2 k + \log_2\!\left(1 + \frac{r - 1}{k}\right) \le \log_2 k + \frac{r - 1}{37}\log_2 e.$$
  If $r \ge 1 + \log_2 k$, then $(r - 2)\log_2 3 < (r - 1)\left(1 + \frac{\log_2 e}{37}\right)$. This is impossible: at $r = 5$ the left side is $3\log_2 3 > 4.754$ while the right side is $4(1 + \frac{\log_2 e}{37}) < 4.156$, and the slope in $r$ satisfies $\log_2 3 > 1.584 > 1.039 > 1 + \frac{\log_2 e}{37}$. Therefore $r < 1 + \log_2 k = \log_2(2k) < B(k, 1)$.

**Case 3: $t \ge 2$, $m = 2$, all $q \ge 3$.**  
Here $r_f(k, t) \le 2c_q(t) \le 4t$. It suffices to show $4\left(1 - \frac{t}{k}\log_2 e\right) < \log_2(2k)$:
- If $k \ge 8$: $\log_2(2k) \ge \log_2(16) = 4 > 4\left(1 - \frac{t}{k}\log_2 e\right)$.
- If $k \le 7$: since $t \ge 2$ and $k > 2\log_2 e > 2.885$, we have $k \in \{3, 4, 5, 6, 7\}$ and $\frac{t}{k} \ge \frac{2}{7}$. Hence $4\left(1 - \frac{t}{k}\log_2 e\right) \le 4\left(1 - \frac{2}{7}\log_2 e\right) < 2.352 < 2.584 < \log_2 6 \le \log_2(2k)$.

**Case 4: $t \ge 2$, $m \ge 3$, and $q \ge 7$ or $q = 4$.**  
- For $q \ge 7$: $c_q(t)/t \le 2$ and $\log_2 q \ge \log_2 7 > 2.807$, so $(m - 1)\log_2 q + 1 - 2m \ge (\log_2 7 - 2)m - (\log_2 7 - 1) > 0.807 m - 1.808 > 0$ for all $m \ge 3$. Thus $(\star)$ holds.
- For $q = 4$ ($t \ge 2$): $c_4(t) = 2t - \lfloor t/2 \rfloor \le \frac{5}{3} t$ (checked for $t = 2$: $3 \le \frac{10}{3}$; for $t \ge 3$: $\lfloor t/2 \rfloor \ge \frac{t-1}{2} \implies 2t - \lfloor t/2 \rfloor \le \frac{3t+1}{2} \le \frac{5}{3}t$). Since $\log_2 4 = 2$, $(\star)$ becomes $\frac{5}{3} m \le 2(m - 1) + 1 \iff m \ge 3$, which holds for all $m \ge 3$.

**Case 5: $q = 5$, $t \ge 2$, $m \ge 3$.**  
- For $m \ge 5$: $c_5(t)/t \le 2$, and $(\log_2 5 - 2)m - (\log_2 5 - 1) > 0.3219 m - 1.3220 > 0$ for all $m \ge 5$, so $(\star)$ holds.
- For $m \in \{3, 4\}$: necessarily $k + c_5(t) m \le 5^4 - 1 = 624$ (and since $c_5(t) \ge \frac{8}{5}t$, $m \ge 3$, $k > t\log_2 e$, this forces $t \le 99$ and $k \le 624$). Exhaustive machine verification of all **23,780** valid pairs $(k, t)$ confirms $c_5(t) m < B(k, t)$ in every case (minimum margin $B(k, t) - c_5(t) m > 0.0501$).

**Case 6: $q = 3$, $t \ge 2$, $m \ge 3$.**  
- Note $c_3(t) = 2t - \lfloor 2t/3 \rfloor \le \frac{3}{2} t$ for all $t \ge 2$: writing $t = 3a + s$ ($s \in \{0, 1, 2\}$), $c_3(3a) = 4a \le \frac{9}{2}a$; $c_3(3a+1) = 4a + 2 \le \frac{9}{2}a + \frac{3}{2}$ for $a \ge 1$; $c_3(3a+2) = 4a + 3 \le \frac{9}{2}a + 3$ for $a \ge 0$.
- For $m \ge 7$: $(\log_2 3 - \frac{3}{2})m - (\log_2 3 - 1) > 0.08496 m - 0.58497 > 0$ for all $m \ge 7$, so $(\star)$ holds.
- For $m \in \{3, 4, 5, 6\}$: necessarily $k + c_3(t) m \le 3^6 - 1 = 728$ (forcing $t \le 134$ and $k \le 728$). Exhaustive machine verification of all valid pairs $(k, t)$ with $m \in \{2, 3, 4, 5, 6\}$ (**26,868** pairs total) confirms:
  - **26,849 pairs** satisfy $c_3(t) m < B(k, t)$ directly via shortened ternary BCH (minimum margin $> 0.00366$).
  - The remaining **19 pairs** satisfy the exact integer Varshamov bound $\sum_{j=0}^{2t-1} \binom{k+r-1}{j} 2^j < 3^r$ with $r < B(k, t)$ (minimum margin $> 1.837$):
    - $(k, t) \in \{69, 70, 71, 72, 73\} \times \{2\}$: $r = 13 < 14.837 < B(k, 2)$;
    - $(k, t) \in \{228, \dots, 237\} \times \{2\}$: $r = 16 < 17.892 < B(k, 2)$;
    - $(k, t) \in \{213, 214, 215, 216\} \times \{4\}$: $r = 32 < 35.911 < B(k, 4)$.

Since Cases 1–6 cover every prime power $q \ge 2$, every $t \ge 1$, and every $k > t \log_2 e$, the theorem is completely proved. $\blacksquare$
