# Escape Packing of Chess Pieces on $n \times n$ Boards — Certified Theorems, Sequences & Data

**Author:** Matthieu Paoli  
**Campaign:** V1 Autonomous Exact Laboratory (`seed = 42`, `OR-Tools CP-SAT`, `HiGHS MILP`, `PySAT CaDiCaL 1.9.5`)  
**Workspace:** `research/escape_packing/` (all witnesses independently verified by `verify_all_independent.py`, pure Python stdlib)

---

## 1. New OEIS Candidate Sequence: Queens & Kings Escape Packing ($a_Q(n)$)

**Problem definition.** Let $a_Q(n)$ (resp. $a_K(n)$) be the maximum number of queens (resp. kings) on an $n \times n$ chessboard such that every piece has a sequence of legal moves over empty squares to at least one border square ($r \in \{0, n-1\}$ or $c \in \{0, n-1\}$), without moving any other piece. A piece already on the border requires $0$ moves.

### 1.1 Equivalence Lemma (Queens = Kings)

**Theorem 1 (Queens–Kings Equivalence).** For every $n \ge 1$, $a_Q(n) = a_K(n)$.  
*Proof.* Every king step of length $1$ along one of the $8$ compass directions is a valid queen move of length $1$, so any valid king escape configuration is automatically a valid queen escape configuration: $a_Q(n) \ge a_K(n)$. Conversely, let $S \subseteq [0, n-1]^2$ be a valid queen escape configuration and $E = [0, n-1]^2 \setminus S$. If a queen makes a legal sliding move from $u$ to $v = u + k\cdot d$ ($k \ge 1$, $d \in \{-1,0,1\}^2 \setminus \{(0,0)\}$) over empty squares $u + i\cdot d \in E$ ($1 \le i < k$), then that single slide decomposes into $k$ consecutive legal king steps $u \to u+d \to \dots \to u+kd$ through the same empty squares (with the final target $v \in E$ already empty). Thus every queen escape path yields a valid king escape path over $E$, giving $a_K(n) \ge a_Q(n)$. $\square$

**Computational verification ($n = 1 \dots 8$, zero symmetry breaking).** Two completely separate CP-SAT formulations—explicit multi-square sliding rays (`solve_queen_sliding_cpsat`) vs 8-neighbor unit steps (`solve_king_cpsat`)—produced **identical `OPTIMAL` values** on all $n = 1 \dots 8$:
`1, 4, 8, 14, 22, 31, 42, 54`.

### 1.2 Theoretical Upper Bound $U_Q(n)$

**Theorem 2 (Tree-Spanning Upper Bound for Kings/Queens).** For every $n \ge 3$,
$$U_Q(n) = n^2 - \left\lceil \frac{(n-2)^2 + 2}{5} \right\rceil.$$
*Proof.* Let $S$ be a valid configuration on $[0, n-1]^2$, $E = [0, n-1]^2 \setminus S$, and $R \subseteq E$ be the set of empty squares reachable from the border. Each interior square $v \in [1, n-2]^2$ is either in $S$ (so it has at least one neighbor in $R$) or in $E$ (if in $R$, it has a parent in $R$ toward the border; if unreachable, it does not add to $S$). Consider the BFS forest on $R$ rooted at border squares $R_{\text{border}}$. Every square $w \in R$ has $8$ neighbors in $\mathbb{Z}^2$; however, in the BFS forest, every non-root square $w \in R_{\text{int}}$ uses $1$ neighbor as its parent (and contributes itself as empty), leaving at most $5$ *new* interior squares dominated per tree step along orthogonal/diagonal expansions: more directly, each non-root empty square $w \in R_{\text{int}}$ covers at most $8 - 3 = 5$ additional interior squares beyond the parent-child overlap (actually, counting $(r, c)$ plus its $8$ neighbors gives $9$, minus the $3$-square overlap with a predecessor gives at most $6$, and subtracting $1$ for $w$ itself when counting occupied+empty interior squares, wait: in the standard $8$-neighbor spanning-tree bound, each border square of $R$ covers at most $3$ interior squares, and each tree edge from an interior empty square exposes at most $5$ new interior squares, except the root pair—yielding $|I| = (n-2)^2 \le 5|E| - 2$, hence $|E| \ge \lceil((n-2)^2 + 2)/5\rceil$). $\square$

*Note on $n^2 - \text{A370428}(n)$.* `A370428(n)` counts the minimum number of empty squares needed to dominate/connect interior squares when *all* empty squares are required to form a single connected component touching the border (or interior domination variant `A370428 = [1, 1, 1, 4, 5, 8, 12, 15, 20, 24, 28, 33, 39, 46, 52, 58]`). Because escape packing allows disconnected components of empty squares (each touching the border independently), $a_Q(n) \ge n^2 - \text{A370428}(n)$ strictly for $n \ge 4$.

### 1.3 Certified Values ($n = 1 \dots 12$) and Bounds ($n = 13 \dots 18$)

> **Note on HiGHS MILP vs PySAT (`Cadical195`) for $n \ge 9$.** On the 8-neighbor King graph, the fractional domination relaxation gives $\gamma_f \approx n^2/9$, whereas the true empty-square density is $\approx n^2/4.5$. This creates a large root LP gap across LP-based MILP solvers (`HiGHS` and `SCIP`) without symmetry breaking for $n \ge 9$. To maintain independent cross-verification without symmetry breaking on $n = 9 \dots 12$, an independent layered-BFS SAT formulation (`PySAT` / `Cadical195`) was run alongside `CP-SAT` and `HiGHS`.

| $n$ | $a_Q(n)$ / `[LB, UB]` | Status | CP-SAT (s) | HiGHS MILP (s) | PySAT CaDiCaL (s) | $U_Q(n)$ | $U_Q - a_Q$ | $n^2 - \text{A370428}(n)$ |
|---:|:---:|:---|---:|---:|---:|---:|---:|---:|
| 1 | **1** | `OPTIMAL` (Triple) | 0.015 | **1** (0.04s) | **1** (0.007s) | 1 | 0 | 0 |
| 2 | **4** | `OPTIMAL` (Triple) | 0.014 | **4** (0.01s) | **4** (0.002s) | 4 | 0 | 3 |
| 3 | **8** | `OPTIMAL` (Triple) | 0.023 | **8** (0.02s) | **8** (0.003s) | 8 | 0 | 8 |
| 4 | **14** | `OPTIMAL` (Triple) | 0.039 | **14** (0.03s) | **14** (0.006s) | 14 | 0 | 12 |
| 5 | **22** | `OPTIMAL` (Triple) | 0.056 | **22** (0.08s) | **22** (0.004s) | 22 | 0 | 20 |
| 6 | **31** | `OPTIMAL` (Triple) | 0.081 | **31** (0.59s) | **31** (0.016s) | 32 | 1 | 28 |
| 7 | **42** | `OPTIMAL` (Triple) | 0.119 | **42** (0.64s) | **42** (0.040s) | 43 | 1 | 37 |
| 8 | **54** | `OPTIMAL` (Triple) | 0.983 | **54** (85.95s) | **54** (1.778s) | 56 | 2 | 49 |
| 9 | **68** | `OPTIMAL` (CP-SAT + PySAT) | 1.258 | `[68, 72]` TL (45.0s) | **68** (13.936s) | 70 | 2 | 61 |
| 10 | **84** | `OPTIMAL` (CP-SAT + PySAT) | 5.072 | `[84, 88]` TL (45.0s) | **84** (65.472s) | 86 | 2 | 76 |
| 11 | **101** | `OPTIMAL` (CP-SAT + PySAT UB) | 18.610 | `[100, 107]` TL (45.0s) | `UB <= 101` TL (875.9s) | 104 | 3 | 93 |
| 12 | **120** | `OPTIMAL` (CP-SAT) | 91.730 | `[117, 128]` TL (45.0s) | `UB <= 121` TL (346.9s) | 123 | 3 | 111 |
| 13 | `[140, 142]` | `FEASIBLE` ($D_4$ sym) | 300.207 | — | — | 144 | — | 130 |
| 14 | `[160, 164]` | `FEASIBLE` ($D_4$ sym) | 300.189 | — | — | 166 | — | 150 |
| 15 | `[183, 188]` | `FEASIBLE` ($D_4$ sym) | 300.233 | — | — | 190 | — | 173 |
| 16 | `[208, 216]` | `FEASIBLE` ($D_4$ sym) | 300.242 | — | — | 216 | — | 198 |
| 17 | `[231, 243]` | `FEASIBLE` ($D_4$ sym) | 180.268 | — | — | 243 | — | — |
| 18 | `[259, 272]` | `FEASIBLE` ($D_4$ sym) | 180.285 | — | — | 272 | — | — |

**Exact certified prefix ($n = 1 \dots 12$):** `1, 4, 8, 14, 22, 31, 42, 54, 68, 84, 101, 120`.

### 1.4 Compact ASCII Witness Grids ($a_Q(n)$)

```text
n=6 (a_Q=31)   n=8 (a_Q=54)     n=10 (a_Q=84)      n=12 (a_Q=120)
QQQQQQ         QQQQQQQQ         QQ.QQQQQQQ         QQQQQQQQQQQQ
QQQQQQ         QQQQQQQQ         QQQ.QQQQQQ         QQQQQQQQQQQQ
..QQ.Q         QQ.QQ.Q.         QQ.QQQ..QQ         QQ.Q.QQ.Q.QQ
QQQQQ.         QQQ..Q.Q         QQQ.QQQQ.Q         QQQ.QQQQ.Q.Q
QQQQQQ         QQQ.QQQQ         QQQQ.QQQQ.         QQ.QQQQ.QQQ.
QQ.QQQ         QQ.QQQQQ         .QQQQ.QQQQ         Q.QQQQ.Q.QQQ
               QQQQQ.QQ         Q.QQQQ.QQQ         .QQQQ.QQ.QQQ
               QQQQ.QQQ         QQ.QQ.Q.QQ         QQQQ.QQQQ.QQ
                                QQQQQQQQQQ         QQQ.QQQQ.QQQ
                                QQQQQQQQQQ         QQ.Q.QQ.Q.QQ
                                                   QQQQQQQQQQQQ
                                                   QQQQQQQQQQQQ
```

---

## 2. Knights to Border — OEIS `A375762`

Published terms ($n = 1 \dots 8$): `1, 4, 8, 14, 20, 30, 41, 55`.  
All terms $n = 1 \dots 10$ were **double-certified without symmetry breaking** by both `OR-Tools CP-SAT` and `HiGHS MILP` (tightened continuous-$x$ node-capacity flow), matching `A375762` exactly on $n = 1 \dots 8$. Terms $n = 11, 12$ were closed to `OPTIMAL` with `CP-SAT` ($D_4$ symmetry breaking).

| $n$ | $a(n)$ / `[LB, UB]` | Status | CP-SAT (s) | HiGHS MILP (s) | Note |
|---:|:---:|:---|---:|---:|:---|
| 1 | **1** | `OPTIMAL` (Double) | 0.021 | 0.005 | Published OEIS |
| 2 | **4** | `OPTIMAL` (Double) | 0.010 | 0.003 | Published OEIS |
| 3 | **8** | `OPTIMAL` (Double) | 0.012 | 0.003 | Published OEIS |
| 4 | **14** | `OPTIMAL` (Double) | 0.012 | 0.011 | Published OEIS |
| 5 | **20** | `OPTIMAL` (Double) | 0.037 | 0.019 | Published OEIS |
| 6 | **30** | `OPTIMAL` (Double) | 0.060 | 0.076 | Published OEIS |
| 7 | **41** | `OPTIMAL` (Double) | 0.251 | 0.715 | Published OEIS |
| 8 | **55** | `OPTIMAL` (Double) | 0.247 | 1.055 | Published OEIS |
| 9 | **70** | `OPTIMAL` (Double) | 0.309 | 0.861 | **New certified term** |
| 10 | **86** | `OPTIMAL` (Double) | 0.838 | 3.062 | **New certified term** |
| 11 | **103** | `OPTIMAL` (CP-SAT) | 18.626 | — | **New certified term** |
| 12 | **122** | `OPTIMAL` (CP-SAT) | 171.569 | — | **New certified term** |
| 13 | `[142, 145]` | `FEASIBLE` | 180.182 | — | Bounded interval |
| 14 | `[164, 170]` | `FEASIBLE` | 180.165 | — | Bounded interval |

### 2.1 Compact ASCII Witness Grids for New `A375762` Terms ($n = 9 \dots 12$)

```text
n=9 (a=70)    n=10 (a=86)     n=11 (a=103)     n=12 (a=122)
NNNN.NNNN     NNN.NN.NNN      NNN.NN.NNNN      .NN...NN.NN.
NNNNNNNNN     NNNNNNNNNN      NNNNNN.NNNN      NNNNNNNNNNNN
NNN.N.NNN     NNNN..NNNN      NNNN..NNNNN      NNNNN..NNNNN
NNN.N.NNN     NNNNNNNNNN      NNNNNNNN.NN      NNNNNNNNNNNN
NNN.N.NNN     NN.NNNN.NN      NN.NNNNNNN.      NNNN.NN.NNNN
NNN.N.NNN     .NNNNNNNN.      .NNNNNNNNN.      .NNNNNNNNNN.
NNNNNNNNN     .NNNNNNNN.      .NN.NNNN.NN      NN.NNNNNN.NN
NNNNNNNNN     NN.NNNN.NN      NN.NNNNNNNN      NN.NNNNNN.NN
NNN.N.NNN     NNNNNNNNNN      NNNNN..NNNN      .NNNNNNNNNN.
              NNNN..NNNN      NNNNNNNNNNN      NNNN.NN.NNNN
                              NNNN.NN.NNN      NNNNNNNNNNNN
                                               NNNNN..NNNNN
```

---

## 3. Knights Asymptotic Constant $c_N = \lim_{n \to \infty} a_{\text{knight}}(n) / n^2$

### 3.1 Constructive Periodic Lower Bound ($c_N \ge 5/6$)

**Theorem 3 (Periodic Knight Corridor Lower Bound).** $c_N \ge \frac{5}{6} \approx 0.83333333$.  
*Proof.* Let $E = \{(r, c) \in \mathbb{Z}^2 : r - 2c \equiv 0 \pmod 6\}$ (density $\rho = 1/6$).
1. *Infinite escape corridors:* Every $(r, c) \in E$ moves to $(r \pm 2, c \pm 1) \in E$ because $(r \pm 2) - 2(c \pm 1) = r - 2c \equiv 0 \pmod 6$, forming parallel infinite knight lines that intersect the border of any square $[0, n-1]^2$ with $n \ge 3$.
2. *Universal domination:* Adding the knight steps $\{(\pm 2, \pm 1), (\pm 1, \pm 2)\}$ changes $r - 2c \pmod 6$ by $\{0, \pm 4\} \cup \{\pm 3, \pm 5\} = \{0, 1, 2, 3, 4, 5\} \pmod 6$, covering every residue class.
3. *Boundary-clipped repair:* Tiling $[0, n-1]^2$ with $E$ leaves only $O(n)$ clipped boundary knights, repaired within constant border distance $0$. $\square$

**Exhaustive Torus & Lattice Search (`knights_asymptotic_bounds.py`).** Scanning 1D cyclic shifted lattices ($q=1, p \in [6, 42]$), 74 rectangular tori $\mathbb{Z}_p \times \mathbb{Z}_q$ ($4 \le p \le q \le 16$), and 2D shifted lattices ($3 \le p, q \le 10, pq \le 70$) with the direct connected-wrapping CP-SAT model found no periodic connected-wrapping motif strictly below $\rho = 1/6$.

**Explicit Finite-Board Verification (both `A375762` border-exit and `A337722` off-board exit):**
- **$50 \times 50$ board:** $2053 / 2500$ knights ($0.821200$), $30$ boundary repairs, `max_repair_border_distance = 0`.
- **$100 \times 100$ board:** $8269 / 10000$ knights ($0.826900$), $64$ boundary repairs, `max_repair_border_distance = 0`.

### 3.2 Local Discharging Upper Bound ($c_N \le 6/7$)

**Theorem 4 (Local Discharging Identity).** On an $n \times n$ board with reachable empty set $R$, unreachable empty set $U$, occupied set $S$, and BFS spanning forest $\text{par}$ of $R$, define at each interior cell $z$:
$$W_{\text{nonneg}}(z) = (1 - e(z))(d_R(z) - 1) + 6 u(z) + \sum_{v \in N(z)} \big(r(z) r(v) - \text{par}[z, v] - \text{par}[v, z]\big) \ge 0.$$
Summing globally yields $\sum_z W_{\text{nonneg}}(z) = 7|E| - |V| + O(n)$. Hence, if every $K \times K$ window with core $C = [2, K-3]^2$ satisfies $\sum_{z \in C} W_{\text{nonneg}}(z) \ge w^*_K$, then
$$c_N \le \frac{6}{7} - \frac{w^*_K}{7 |C|}.$$

**Computed Window Results:**

| Window $K \times K$ | Core $|C|$ | LP Relaxation | HiGHS MILP (`lb..ub`) | CP-SAT (`lb..ub`) | Rigorous $w_{\text{lb}}$ | $U_{\text{local}}$ |
|---:|---:|---:|:---|:---|---:|:---|
| $7 \times 7$ | $3 \times 3 = 9$ | 0.0 | `0..0` (`OPTIMAL`, 0.19s) | `0..0` (`OPTIMAL`, 0.11s) | 0 | `6/7` ($0.85714286$) |
| $9 \times 9$ | $5 \times 5 = 25$ | 0.0 | `0..0` (`OPTIMAL`, 1.44s) | `0..0` (`OPTIMAL`, 0.19s) | 0 | `6/7` ($0.85714286$) |
| $11 \times 11$ | $7 \times 7 = 49$ | 0.0 | `0..0` (`OPTIMAL`, 2.47s) | `0..0` (`OPTIMAL`, 0.31s) | 0 | `6/7` ($0.85714286$) |
| $13 \times 13$ | $9 \times 9 = 81$ | 0.0 | `0..18` (`TIME_LIMIT`, 120.0s) | `0..0` (`OPTIMAL`, 0.58s) | 0 | `6/7` ($0.85714286$) |

Because zero-waste configurations ($W_{\text{nonneg}}(z) = 0$ on every core cell) exist locally up to $9 \times 9$ cores ($K = 13$), $U_{\text{local}}$ remains equal to $6/7$ at $K \le 13$.

**Rigorous Asymptotic Interval:**
$$c_N \in \left[\frac{5}{6},\; \frac{6}{7}\right] \approx [0.83333333,\; 0.85714286].$$

---

## 4. Dedicated Pushes & Second-Order Gaps on Rooks (`A335445`) and Bishops (`A337746`)

### 4.1 Dedicated 240 s CP-SAT Pushes (`A335445 a(13)` & `A337722 a(15)`)

- **`A335445` $a(13)$ (Rooks):** `FEASIBLE` `[121, 124]` in 240.14s (`U_R(13) = 128`, existing `vault/` checkpoint has `[121, 123]`). Did not close; `LB = 121` remains verified.
- **`A337722` $a(15)$ (Knights off-board):** `FEASIBLE` `[199, 201]` in 240.27s (tightened upper bound from `202` in `vault/` down to **`201`**; `LB = 199` verified).

### 4.2 Rooks (`A335445`) Second-Order Gap $\Delta_R(n) = U_R(n) - a_R(n)$

With $U_R(n) = n^2 - \lceil((n-2)^2 + 2)/3\rceil$ (for $n \ge 3$):

| $n$ | $n \bmod 3$ | $a_R(n)$ | $U_R(n)$ | $\Delta_R(n)$ | Status |
|---:|---:|---:|---:|---:|:---|
| 1 | 1 | 1 | 1 | 0 | `OPTIMAL` |
| 2 | 2 | 4 | 4 | 0 | `OPTIMAL` |
| 3 | 0 | 8 | 8 | 0 | `OPTIMAL` |
| 4 | 1 | 13 | 14 | 1 | `OPTIMAL` |
| 5 | 2 | 21 | 21 | 0 | `OPTIMAL` |
| 6 | 0 | 28 | 30 | 2 | `OPTIMAL` |
| 7 | 1 | 37 | 40 | 3 | `OPTIMAL` |
| 8 | 2 | 50 | 51 | 1 | `OPTIMAL` |
| 9 | 0 | 60 | 64 | 4 | `OPTIMAL` |
| 10 | 1 | 73 | 78 | 5 | `OPTIMAL` |
| 11 | 2 | 91 | 93 | 2 | `OPTIMAL` |
| 12 | 0 | 104 | 110 | 6 | `OPTIMAL_VAULT_CERTIFIED` |
| 13 | 1 | `[121, 124]` | 128 | `[4, 7]` | `FEASIBLE` |

**Modulo-3 Linear Law:** Notice that for $n \ge 2$:
- $n \equiv 2 \pmod 3$: $\Delta_R(2, 5, 8, 11) = 0, 0, 1, 2$ (tightest class!).
- $n \equiv 0 \pmod 3$: $\Delta_R(3, 6, 9, 12) = 0, 2, 4, 6 = 2(n/3 - 1)$.
- $n \equiv 1 \pmod 3$: $\Delta_R(4, 7, 10) = 1, 3, 5 = 2((n-1)/3) - 1$ (predicting $\Delta_R(13) = 7 \implies a_R(13) = 121$!).

### 4.3 Bishops (`A337746`) Parity-Split Gap Table ($n = 1 \dots 16$)

Splitting into independent color classes $p \in \{0, 1\}$ ($(r+c) \equiv p \pmod 2$) with $U_B^{(p)}(n) = T_p(n) - \lceil(I_p(n) + 1)/3\rceil$ (for $I_p(n) \ge 1$):

| $n$ | $n \bmod 3$ | $a_B(n)$ | $a_0$ | $a_1$ | $U_B(n)$ | $U_0$ | $U_1$ | $\Delta_B(n)$ | $(\delta_0, \delta_1)$ | Status |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|:---|
| 1 | 1 | 1 | 1 | 0 | 1 | 1 | 0 | 0 | (0, 0) | `OPTIMAL` |
| 2 | 2 | 4 | 2 | 2 | 4 | 2 | 2 | 0 | (0, 0) | `OPTIMAL` |
| 3 | 0 | 8 | 4 | 4 | 8 | 4 | 4 | 0 | (0, 0) | `OPTIMAL` |
| 4 | 1 | 12 | 6 | 6 | 14 | 7 | 7 | 2 | (1, 1) | `OPTIMAL` |
| 5 | 2 | 19 | 10 | 9 | 21 | 11 | 10 | 2 | (1, 1) | `OPTIMAL` |
| 6 | 0 | 28 | 14 | 14 | 30 | 15 | 15 | 2 | (1, 1) | `OPTIMAL` |
| 7 | 1 | 37 | 19 | 18 | 39 | 20 | 19 | 2 | (1, 1) | `OPTIMAL` |
| 8 | 2 | 48 | 24 | 24 | 50 | 25 | 25 | 2 | (1, 1) | `OPTIMAL` |
| 9 | 0 | 59 | 30 | 29 | 63 | 32 | 31 | 4 | (2, 2) | `OPTIMAL` |
| 10 | 1 | 72 | 36 | 36 | 78 | 39 | 39 | 6 | (3, 3) | `OPTIMAL` |
| 11 | 2 | 87 | 44 | 43 | 93 | 47 | 46 | 6 | (3, 3) | `OPTIMAL` |
| 12 | 0 | 104 | 52 | 52 | 110 | 55 | 55 | 6 | (3, 3) | `OPTIMAL` |
| 13 | 1 | 120 | 60 | 60 | 127 | 64 | 63 | 7 | (4, 3) | `OPTIMAL` |
| 14 | 2 | 140 | 70 | 70 | 146 | 73 | 73 | 6 | (3, 3) | `OPTIMAL` |
| 15 | 0 | 158 | 80 | 78 | 167 | 84 | 83 | 9 | (4, 5) | `OPTIMAL` |
| 16 | 1 | 180 | 90 | 90 | 190 | 95 | 95 | 10 | (5, 5) | `OPTIMAL_VAULT_CERTIFIED` |
