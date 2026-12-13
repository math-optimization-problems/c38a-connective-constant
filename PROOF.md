# Certified Lower Bound for the Square-Lattice SAW Connective Constant ($C_{38a} \ge 262937/100000 = 2.62937^*$)

## 1. Statement of Result

Let $\mu_{\mathbb{Z}^2} = C_{38a} := \lim_{n \to \infty} c_n^{1/n}$ denote the connective constant of self-avoiding walks (SAWs) on the square lattice $\mathbb{Z}^2$ (`[MS1996]`, `[FV2017]`). Using an infinite-height 2-star vertical transfer matrix through horizontal span $s = 1, \dots, 20$ combined with Kesten's irreducible-bridge renewal identity, we obtain the computer-assisted lower bound

$$
\mu_{\mathbb{Z}^2} \ge \frac{262937}{100000} = 2.62937^*.
$$

### Comparison with Prior Lower Bounds and Verification Standards

In the classical refereed literature, Conway and Guttmann (`[CG1993]`) proved $\mu_{\mathbb{Z}^2} \ge 2.62002$ and Iwan Jensen (`[Jen2004-lb]`, span 15) proved $\mu_{\mathbb{Z}^2} \ge 2.625622$. Recent computer-assisted certificates extended Kesten's bridge renewal method further:

- `[Num2026]` (Numaro, 2026, Zenodo `10.5281/zenodo.21546041`) proved $\mu_{\mathbb{Z}^2} \ge 2.6273856$ at span $L = 17$ (series length $N = 260$) via an exact cell-by-cell CRT big-integer transfer matrix and standalone big-integer checker (not a proof-assistant formalization).
- `[C38Span18]` (R. Pinho, 4 Nov 2026, `github.com/rpinho/math-certificates` commit `0739e69`) obtained the unrefereed candidate bound $2.6275696^* = 8388608/3192535$ using span-18 strips and a span 19–30 supplement.
- `[Feng2026d]` (Kairui Feng, 7 Dec 2026, `github.com/kelvinfkr/tao-38a-certificate-20261207` commit `a29b014`) obtained the unrefereed candidate bound $> 2.62756972757857^* = 2684354560/1021611161$ via exact rational replay on `[C38Span18]`'s bridge families with Hölder rescaling.

Our bound $2.62937^*$ improves upon `[Feng2026d]` by $+0.00180027$ and upon `[Num2026]` by $+0.0019844$. Like `[C38Span18]` and `[Feng2026d]`, this deliverable is a computer-assisted certificate (`*`, not formally checked in a proof assistant).

---

## 2. Kesten Irreducible-Bridge Renewal Method

Following the standard Kesten–Hammersley–Welsh bridge convention (`[MS1996]` §1.2, `[Jen2004-lb]`), a **self-avoiding bridge** of horizontal span $s \ge 1$ on $\mathbb{Z}^2$ is an $L$-step SAW $(v_0, v_1, \dots, v_L)$ with $v_i = (x_i, y_i) \in \mathbb{Z}^2$ starting at $v_0 = (0, 0)$ such that

$$
0 = x_0 < x_i \le x_L = s \qquad \text{for all } 1 \le i \le L.
$$

In particular, the walk starts with a forced rightward step $(0, 0) \to (1, 0)$ (strict minimum $x$-coordinate at $v_0$) and attains its maximum $x$-coordinate $s$ at the endpoint $v_L$ weakly (so vertical steps along the rightmost column $x = s$ are permitted). For $s = 1$, a bridge consists of the step $(0, 0) \to (1, 0)$ followed by $k \ge 0$ steps up or $k \ge 1$ steps down along $x = 1$, giving the exact closed form

$$
B_1(x) = I_1(x) = x\left(1 + 2\sum_{k=1}^{\infty} x^k\right) = \frac{x(1 + x)}{1 - x}.
$$

At $x = 100000/262937$, $B_1(x) = 36293700000 / 42842165969 \approx 0.847149045318148$, which lies strictly inside the span-1 enclosure $[3815220124822062, 3815220124822095] / 2^{52} \approx [0.847149045318143, 0.847149045318151]$ in `cert_c38a_span20.json` (verified automatically by `verify_c38a.py`).

Because any two bridges translated end-to-end concatenate without self-intersection (the strict minimum at the start of the second bridge keeps it strictly to the right of the first bridge's maximal column), every bridge uniquely factors into a sequence of **irreducible bridges** (bridges that cannot be split into two shorter bridges). Thus the bridge generating function $B_s(x) = \sum_{\omega \in \mathcal{B}_s} x^{|\omega|}$ and irreducible-bridge generating function $I_s(x)$ satisfy the exact renewal recurrence

$$
I_s(x) = B_s(x) - \sum_{j=1}^{s-1} I_j(x) B_{s-j}(x), \qquad s = 1, 2, \dots, S_{\max}.
$$

Whenever $0 < x < x_c = 1/\mu_{\mathbb{Z}^2}$, the total bridge sum $\sum_{s=1}^\infty B_s(x) = \frac{\sum_{s=1}^\infty I_s(x)}{1 - \sum_{s=1}^\infty I_s(x)}$ converges, forcing $\sum_{s=1}^{S_{\max}} I_s(x) \le \sum_{s=1}^\infty I_s(x) < 1$ for every finite $S_{\max}$. Contrapositively, exhibiting rigorous two-sided intervals $[B_s^{\mathrm{lo}}, B_s^{\mathrm{hi}}]$ for $s = 1, \dots, 20$ at exact rational $x = P/Q = 100000/262937$ such that $I_s^{\mathrm{lo}} > 0$ for all $s$ and $\sum_{s=1}^{20} I_s^{\mathrm{lo}} > 1$ proves $x \ge x_c$, hence $\mu_{\mathbb{Z}^2} \ge Q/P = 262937/100000$.

---

## 3. Infinite-Height 2-Star Vertical Transfer Matrix and Overflow Safety

Rather than truncating vertical walk height (which omits bridges of large vertical excursion), we sweep horizontally across each strip $x \in \{1, \dots, s\}$ row by row from bottom to top, encoding the vertical cut across the $s$ vertical edges between row $y$ and row $y+1$ in base 4 (`0` empty, `1` opening pairing bracket, `2` closing pairing bracket, `3` free path endpoint mark):

### Exact 3-Stage Bridge Bijection

1. **Forced first step ($x = 0 \to x = 1$)**: By the Kesten bridge constraint $0 = x_0 < x_i \le x_L = s$, every bridge of span $s$ consists uniquely of the single forced horizontal edge $(0, 0) \to (1, 0)$ (contributing weight $x = P/Q$) concatenated with a self-avoiding path strictly inside the strip $\{1, \dots, s\} \times \mathbb{Z}$ from start vertex $(1, 0)$ to end vertex $(s, y_{\text{end}})$. The transfer matrix enumerates all such paths in $\{1, \dots, s\} \times \mathbb{Z}$ (starting from degree-1 vertex $(1, y_{\text{start}})$ on column $1$ and terminating at degree-1 vertex $(s, y_{\text{end}})$ on column $s$) and multiplies the final total by $x = P/Q$ at the end of `compute_Bs_cpu`.
2. **Vertical reflection symmetry ($y_{\text{end}} \gtrless y_{\text{start}}$)**: By translation invariance in $y$, we fix the lower of the two endpoint rows and partition bridges into three vertical stages:
   - **Stage 1 (`0`-star bottom cap `v0`)**: All self-avoiding arch configurations strictly below the start row (`mode = 0`, balanced Motzkin pairings of `{1, 2}` with zero `3`-marks), summed over all heights $h \ge 0$ (`v0[0]` initialized to $1$, with empty state reset to $0$ after each step to prevent disconnected bottom caps).
   - **Stage 2 (`1`-star active path `acc` and same-row branch)**: A start vertex on column $1$ is inserted (`mode 0 -> 1`, creating one `3`-mark). Intermediate rows propagate in `mode = 1` (balanced Motzkin pairing plus exactly one `3`-mark) over all separations $\Delta y = y_{\text{end}} - y_{\text{start}} \ge 1$, then insert the end vertex on column $s$ (`mode 1 -> 2`). By vertical reflection $y \mapsto -y$ of the strip $\{1, \dots, s\} \times \mathbb{Z}$, bridges with $y_{\text{end}} < y_{\text{start}}$ are in exact weight-preserving bijection with bridges having $y_{\text{end}} > y_{\text{start}}$; hence the `y_end != y_start` branch enters Stage 3 with exact multiplicity `2` (`vec_axpy(..., 2ULL, 1ULL)`), added to the `y_end == y_start` same-row branch (`mode 0 -> 2`, or `mode 0 -> 0` for $s = 1$ where $(1,0) = (s,0)$ is a single vertex with multiplicity `1`).
   - **Stage 3 (`2`-star top cap to empty frontier) and reachability of `rk2`**: Above the upper endpoint row, the frontier carries either zero `3`-marks (`mode 0`, already joined into one component) or two `3`-marks (`mode 2`, two open degree-1 path endpoints awaiting connection above the cut). At **every** straight horizontal row cut (length $s$) and at **every** intermediate kinked cut $C_j$ during a column-by-column row sweep (length $s + 1$, traversing processed columns, the single horizontal kink edge, and unprocessed columns), the cut $C$ is a simple monotone lattice-dual arc crossing the vertical strip $S = [1, s] \times \mathbb{R}$ from its left boundary wall $W_L = \{1\} \times \mathbb{R}$ to its right boundary wall $W_R = \{s\} \times \mathbb{R}$. The processed half-strip $D \subset S$ below $C$ is a topological disk whose compactified boundary circle $\partial D$ traverses the cut positions in order $0 \prec 1 \prec \dots \prec L - 1$, descends $W_R$ to $-\infty$, and ascends $W_L$ back to $C$. Because the second endpoint is inserted on its exterior boundary wall at the final column of the end row ($j = 0$ on $W_L$ in RTL, $j = s - 1$ on $W_R$ in LTR), at every straight or kinked cut $C$ carrying two `3`-marks, **both** degree-1 bridge endpoints $u_L \in W_L$ and $u_R \in W_R$ already lie strictly inside $D$ on the opposite side walls outside $C$. Each `3`-mark at cut index $m$ is connected inside $D$ by a self-avoiding path $\gamma \subset D$ to either $u_L$ or $u_R$. If any processed pairing arc $\alpha \subset D$ between cut indices $a < b$ (`cfg[a] = 1, cfg[b] = 2`) enclosed a `3`-mark ($a < m < b$), then the endpoints of $\alpha$ and $\gamma$ would strictly interleave along $\partial D$ ($u_L \prec a \prec m \prec b$ or $a \prec m \prec b \prec u_R$), forcing $\alpha$ and $\gamma$ to intersect inside $D$ by the Jordan Curve Theorem and contradicting self-avoidance. Consequently, on every reachable `2`-star frontier at both straight row cuts and intermediate kinked cuts, **no** pairing arc can enclose either `3`-mark; in particular, abstract frontiers with a pairing arc separating the two `3`-marks (such as `[3, 1, 3, 2]`, rejected by `rk2` via `c == 2 && in == 0` or `c == 3 && in != 0`) are topologically unreachable in the bridge sweep. Because `rk2` accepts a strict superset of all reachable `2`-star frontiers (`o >= 0, in == 0`), it discards zero valid bridges and preserves exactness for both $B_s^{\mathrm{lo}}$ and $B_s^{\mathrm{hi}}$. Every surviving path terminating at the empty frontier `cur[0]` is a single connected self-avoiding bridge counted exactly once.

### Outward-Rounded Fixed-Point Arithmetic and Overflow Safety

All transfer operations use pure integer fixed-point arithmetic (`uint64_t` / `unsigned __int128`, scale $S = 2^{52}$) with exact floor (`dir < 0`, lower bound) and exact ceil (`dir > 0`, upper bound) division by $x = P/Q$ and $x^2 = P^2/Q^2$:

- **Lower bound $B_s^{\mathrm{lo}}$**: Every finite number of vertical row steps yields a valid lower bound because all bridge weights are nonnegative and floor division rounds strictly downward.
- **Upper bound $B_s^{\mathrm{hi}}$ (infinite-height Perron–Frobenius tail)**: Once a nonnegative row transfer operator satisfies componentwise contraction $q_i \cdot 10^9 \le p_i \cdot L_{\mathrm{num}}$ with $L = L_{\mathrm{num}}/10^9 < 1$ (checked via exact `__int128` upward ratios saturated at `L_DEN + 1` before narrowing to `uint64_t`, preventing 128-to-64 wraparound), the infinite geometric tail is enclosed strictly upward:
  - In Stages 1 and 2 (where the empty bottom-cap coordinate is cleared after each step in Stage 1 and every state is active in Stage 2), the componentwise contraction $T_s p \le L p$ implies $\sum_{m=1}^\infty T_s^m p \le \frac{L}{1 - L} p$.
  - In Stage 3, completed bridges reaching the empty frontier coordinate $0$ are saved into `ans` and coordinate $0$ is cleared (`cur[0] = 0`, `nxt[0] = 0`) before testing contraction, defining the restricted transfer $\widetilde{T}_3$ on **unfinished** frontier states ($i \ge 1$) together with the linear nonnegative one-row completion functional $c(v) := (T_3 v)_0$. At tail certification, `c38a_transfer_cpu.c` temporarily rescales the unfinished vector $p$ by $2^{\mathrm{sh}}$ (`vec_shl`), performs one upward-rounded step giving one-row completion weight $e_0 = (T_3(2^{\mathrm{sh}} p))_0$ and unfinished remainder $q = \widetilde{T}_3(2^{\mathrm{sh}} p)$ ($q_0 = 0$), and certifies $q_i \le L (2^{\mathrm{sh}} p)_i$ on all unfinished coordinates. By monotonicity and linearity, $\widetilde{T}_3^m(2^{\mathrm{sh}} p) \le L^m(2^{\mathrm{sh}} p)$ for all $m \ge 0$, so the entire remaining completion tail satisfies $\sum_{m=0}^{\infty} c(\widetilde{T}_3^m p) = 2^{-\mathrm{sh}} \sum_{m=0}^{\infty} c(\widetilde{T}_3^m(2^{\mathrm{sh}} p)) \le \frac{e_0}{2^{\mathrm{sh}}(1 - L)} = \frac{e_0 \cdot 10^9}{2^{\mathrm{sh}}(10^9 - L_{\mathrm{num}})}$, which is added to `ans` after undoing the $2^{\mathrm{sh}}$ rescaling and rounding strictly upward in exact 128-bit integer arithmetic (`tail_e0`).
- **Runtime overflow protection**: At scale $2^{52}$, `uint64_t` represents frontier weights up to $2^{12} - 2^{-52} \approx 4096$ without overflow; because every finite strip $s \le 20$ is strictly subcritical at $x = 100000/262937$ ($L_{\mathrm{cert}} < 1$) and total bridge weights satisfy $B_s(x) < 1$, frontier entries stay $O(1) \ll 4096$. Furthermore, `c38a_transfer_cpu.c` enforces runtime wraparound detection on **every** atomic transition addition (`__atomic_fetch_add` checked via `old > UINT64_MAX - val`), rational scaling (`mul_rat`), bit shift (`vec_shl`), vector accumulation (`vec_axpy`), and final scaling, immediately aborting with nonzero exit code on any overflow, and validates every `pthread_create` / `pthread_join` return code.

At $s = 20$ and $x = 100000/262937$, the stored scale-$2^{52}$ integer intervals in `cert_c38a_span20.json` certify (with exact integer and `Fraction` comparisons; displayed decimals strictly outward-rounded)

$$
\sum_{s=1}^{20} I_s(x) \in [1.000019572553226,\; 1.000021500024732]
$$

(`exact_sumI_lo_int = 4503687774227419 > 2^{52}`), strictly above $1$. Dropping span $20$ reduces the upper endpoint to $\sum_{s=1}^{19} I_s^{\mathrm{hi}}(x) \le 0.998415570607851 < 1$, confirming span 20 is decisive. For reference, an uncertified numerical saturation probe at $\mu = 2.62938 = 131469/50000$ ($x = 50000/131469$) gave $\sum_{s=1}^{20} I_s \approx 0.99999172 < 1$, suggesting the span-20 renewal root lies near $2.6293771$.

---

## 4. Verification Architecture and Scope

- **C11 + POSIX Threads CPU Transfer-Matrix Program (`c38a_transfer_cpu.c`)**: Multi-threaded integer-arithmetic `uint64_t` / `unsigned __int128` transfer matrix (requires GCC/Clang with POSIX `pthreads`, `__int128`, and `__atomic_fetch_add`) supporting both right-to-left (`--dir rl`) and left-to-right (`--dir lr`) traversal, exact DP ranking/unranking, checked runtime overflow guards on every transfer and vector operation, 128-bit saturated contraction ratio checks, checked thread lifecycle, exact integer Perron–Frobenius tail certification, and six built-in perturbation and saturation checks (`--nc`, testing large finite ratio saturation and zero-denominator saturation separately).
- **Separately Written Pure-Stdlib Exact Kesten Renewal Verifier (`verify_c38a.py`)**: Runs with zero third-party dependencies using exact Python `fractions.Fraction` and exact scale-$2^{52}$ integer arithmetic (with optional 80-digit `mpmath.iv` cross-check when installed and strictly outward-rounded decimal display), enforcing all checks via runtime `ValueError` exceptions (never `assert`, so `python3 -O` cannot bypass any check). It verifies the analytic span-1 identity $B_1(x) = x(1+x)/(1-x)$, certifies $\sum_{s=1}^{20} I_s > 1$ **conditional on the stored $s = 2 \dots 20$ enclosures** in `cert_c38a_span20.json`, confirms dropping $s = 20$ yields $\sum_{s=1}^{19} I_s^{\mathrm{hi}} < 1$, and validates CPU transfer-matrix logs (header direction, exact rational weight $P/Q$, scale $2^{52}$, contiguous unique spans, non-inverted intervals, and overlap/exact-match counts).
- **Recomputation Boundary & Provenance**: The stored `s = 1..20` integer intervals in `cert_c38a_span20.json` were originally generated by a GPU/CPU infinite-height implementation of the identical scale-$2^{52}$ 2-star vertical transfer matrix. In fast CPU verification (~2 min on 32 threads), `c38a_transfer_cpu` independently recomputes spans $s = 1, \dots, 14$ end-to-end (both RTL and LTR) matching `cert_c38a_span20.json` identically across all 14/14 intervals; `--dry-steps 1` at $s = 20$ exercises full span-20 allocation (`24.82 GiB`) and one full checked transfer sweep (explicitly skipping the upper-tail enclosure). Full CPU recomputation of the decisive stored intervals for $s = 15, \dots, 20$ uses the exact same `c38a_transfer_cpu` binary with `--dry-steps 0` (`max_iter = 900`, several hours on 32 threads); accordingly, quick standalone verification of `2.62937*` via `verify_c38a.py` is conditional on those stored $s = 15 \dots 20$ enclosures until replayed on CPU.

---

## 5. References

- **[CG1993]** A. R. Conway, A. J. Guttmann. *Lower bound on the connective constant for square lattice self-avoiding walks*. J. Phys. A: Math. Gen. 26 (1993), 3719–3724.
- **[MS1996]** N. Madras, G. Slade. *The Self-Avoiding Walk*. Birkhäuser (1996).
- **[Jen2004-lb]** I. Jensen. *Improved lower bounds on the connective constants for two-dimensional self-avoiding walks*. J. Phys. A: Math. Gen. 37(48) (2004), 11521–11529.
- **[FV2017]** S. Friedli, Y. Velenik. *Statistical Mechanics of Lattice Systems: A Concrete Mathematical Introduction*. Cambridge University Press (2017), DOI: `10.1017/9781316882603`.
- **[Num2026]** Numaro (`numaro.tech`). *An improved rigorous lower bound for the square-lattice SAW connective constant* (span $L=17$, $N=260$, $\mu_{\mathbb{Z}^2} \ge 2.6273856$, exact CRT big-integer certificate). Zenodo DOI: `10.5281/zenodo.21546041` (2026).
- **[C38Span18]** R. Pinho. *Span-18 irreducible-bridge candidate lower bound* ($2.6275696^* = 8388608/3192535$, unrefereed). `github.com/rpinho/math-certificates` commit `0739e69` (4 Nov 2026).
- **[Feng2026d]** Kairui Feng (SII & Tongji). *A span-by-span lower bound for the square-lattice connective constant* ($> 2.62756972757857^* = 2684354560/1021611161$, unrefereed exact rational replay). `github.com/kelvinfkr/tao-38a-certificate-20261207` commit `a29b014` (7 Dec 2026).
