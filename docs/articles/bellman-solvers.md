# Bellman Solvers: Algorithms, Theory, and Guidance

## The Bellman Fixed-Point Problem

### The Infinite-Horizon DDC Setting

A single-agent dynamic discrete choice model posits an agent who, at
each discrete period $`t`$, observes a Markov state
$`s_t \in \mathcal{S}`$ ($`|\mathcal{S}| = S`$) and chooses an action
$`a_t \in \mathcal{A}`$ ($`|\mathcal{A}| = K`$) to maximise expected
discounted lifetime utility. Under the logit-error assumption (Rust
1987), each choice-specific payoff includes an i.i.d. type-I
extreme-value shock $`\varepsilon_{it}(a)`$:

``` math

u(s, a, \varepsilon) = \bar{u}(s, a;\,\theta) + \varepsilon(a),
\qquad \varepsilon(a) \sim \text{Gumbel}(0,1).
```

Integrating out the shocks produces the *emax* (expected maximum)
operator. The **Bellman equation** for the integrated value function
$`V : \mathcal{S}
\to \mathbb{R}`$ is

\$\$ V(s) = \operatorname{emax}\_a\bigl\[\bar{u}(s,a;\theta) + \beta \\
\mathbb{E}\[V(s') \mid s, a\]\bigr\] = \ln\\\sum\_{a=1}^{K}
\exp\\\bigl(\bar{u}(s,a;\theta) + \beta \sum\_{s'} P(s'\mid
s,a)\\V(s')\bigr) + \gamma\_{\rm EM}, \$\$

where \$\gamma\_{\rm EM} \approx 0.5772\$ is the Euler–Mascheroni
constant and $`\beta \in [0,1)`$ is the discount factor.

### The Fixed-Point Contraction

Define the **Bellman operator** $`T : \mathbb{R}^S \to \mathbb{R}^S`$ by

\$\$ (TV)(s) = \ln\\\sum\_{a=1}^{K} \exp\\\bigl(u(s,a) + \beta (P_a
V)(s)\bigr) + \gamma\_{\rm EM}, \$\$

where $`P_a \in \mathbb{R}^{S \times S}`$ is the row-stochastic
transition matrix for action $`a`$ and
$`u(s,a) \equiv \bar{u}(s,a;\theta)`$.

**Blackwell’s sufficient conditions** (Blackwell 1965) guarantee that
$`T`$ is a contraction mapping on $`(\mathbb{R}^S, \|\cdot\|_\infty)`$
with modulus $`\beta`$:

``` math

\|TV - TW\|_\infty \le \beta\,\|V - W\|_\infty, \qquad \forall\,V,W.
```

By the **Banach fixed-point theorem**, there exists a unique solution
$`V^* \in \mathbb{R}^S`$ satisfying $`TV^* = V^*`$, and the iterates
$`V^{(n+1)} = TV^{(n)}`$ converge to $`V^*`$ from any starting point.

The *a priori* error bound after $`n`$ iterations is

``` math

\|V^{(n)} - V^*\|_\infty
\;\le\; \frac{\beta^n}{1-\beta}\,\|TV^{(0)} - V^{(0)}\|_\infty.
```

### The Core Computational Challenge

Despite guaranteed convergence, **standard VFI can be extremely slow**
for two structural reasons:

1.  **Slow linear convergence.** The spectral radius of the linearised
    iteration at the fixed point equals $`\beta`$. For $`\beta = 0.99`$
    (common in annual models) the sup-norm error halves only every
    $`\log(2)/\log(1/0.99) \approx 69`$ iterations. Reaching
    $`\|V^{(n)}-V^*\|_\infty < 10^{-10}`$ from a cold start requires
    $`\approx 1600`$ iterations.

2.  **Repeated expensive applications of $`T`$.** Each Bellman step
    costs $`O(SK^2 + S^2 K)`$ operations (transition-matrix
    multiplications plus log-sum-exp); for $`S = 500`$ states this is
    $`\sim 10^6`$ flops per step.

The ten algorithms implemented in `ddcm` attack these bottlenecks
through five distinct strategies:

| Strategy | Algorithms |
|----|----|
| **Policy iteration** — jump to policy fixed point | Howard, Newton-MPI |
| **Sequence extrapolation** — predict the limit from recent iterates | Aitken, Steffensen, Wynn ε, SQUAREM |
| **Window mixing** — weighted combination of past search directions | Anderson mixing |
| **Asynchronous / partial updates** — update cheaply, sweep in clever order | SOR/Gauss-Seidel, Randomised async |
| **Hierarchy** — solve cheap surrogate, use as warm start | Two-level multigrid |
| **Structure exploitation** — reduce per-step argmax cost | Concave-monotone |

------------------------------------------------------------------------

## Algorithm Reference

### Value Function Iteration (Baseline)

#### Algorithm

Starting from $`V^{(0)} \in \mathbb{R}^S`$ (typically zero), iterate:

``` math
V^{(n+1)} = T V^{(n)}.
```

Stop when $`\|V^{(n+1)} - V^{(n)}\|_\infty < \varepsilon`$.

#### Theory

Convergence is guaranteed with rate $`\beta`$ per step. The number of
steps to achieve tolerance $`\varepsilon`$ from a cold start is

``` math
n^\star = \left\lceil \frac{\ln(\varepsilon(1-\beta)/\delta_0)}{\ln\beta}
            \right\rceil,
```

where $`\delta_0 = \|TV^{(0)}-V^{(0)}\|_\infty`$.

#### Usage

``` r
bellman_operator(util, P, beta = 0.95,
                 inner_algo = "vfi", engine = "cpp")
```

**When to use:** Reference baseline; unbeatable when $`S`$ is tiny
($`S \le 5`$) because overhead from smarter algorithms dominates. Never
the best choice for $`S \ge 20`$.

------------------------------------------------------------------------

### Howard Policy Iteration

#### Algorithm

Howard’s (1960) algorithm alternates between a *greedy policy
improvement* step and a *policy evaluation* (linear solve) step.

**Improvement.** Given $`V^{(n)}`$, compute the greedy policy

``` math

\pi^{(n)}(s) = \arg\max_a \bigl[u(s,a) + \beta P_a V^{(n)}\bigr].
```

**Evaluation.** Solve the linear system for $`V_\pi`$ associated with
policy $`\pi^{(n)}`$:

``` math

V_\pi = r_\pi + \beta P_\pi V_\pi
\;\Longrightarrow\;
(I - \beta P_\pi) V_\pi = r_\pi,
```

where $`r_\pi(s) = u(s, \pi(s))`$ and
$`P_\pi(s,s') = P(s' \mid s, \pi(s))`$.

#### Theory

The linear solve can be interpreted as an infinite-horizon evaluation of
the fixed policy $`\pi^{(n)}`$, so a single Howard step dominates all
future VFI steps on $`V_\pi`$. Under the logit model the improvement
step uses the soft argmax (the emax operator), and the evaluation solve
uses the stochastic transition matrix induced by the current CCP vector.

**Convergence is superlinear** near $`V^*`$: the error contracts as
$`O(\beta^{2^n})`$ in the deterministic case (Puterman 1994, §6.4). In
practice, Howard PI typically terminates in 5–20 outer iterations
regardless of $`\beta`$.

#### Usage

``` r
bellman_operator(util, P, beta = 0.95,
                 inner_algo = "howard", engine = "cpp")
```

**When to use:** Default choice for $`S \le 200`$ when no special
structure is present. The `"auto"` heuristic selects Howard for
$`S \le 50`$. Avoid when $`S`$ is very large (linear solve costs
$`O(S^3)`$ dense or $`O(S\cdot\text{nnz})`$ sparse).

------------------------------------------------------------------------

### Aitken $`\Delta^2`$ Acceleration

#### Algorithm

The Aitken $`\Delta^2`$ method (Aitken 1926) applies component-wise to a
linearly converging sequence $`(V^{(n)})`$.

Let $`\Delta V^{(n)} = V^{(n+1)} - V^{(n)}`$ and
$`\Delta^2 V^{(n)} = V^{(n+2)} - 2V^{(n+1)} + V^{(n)}`$. The accelerated
iterate is

``` math

\hat{V}^{(n)} = V^{(n)} - \frac{(\Delta V^{(n)})^2}{\Delta^2 V^{(n)}},
```

applied component-wise. This is algebraically exact
(i.e. $`\hat{V} = V^*`$ in one step) whenever the sequence converges as
a geometric series $`V^{(n)} - V^* \approx c \cdot \lambda^n`$ with the
**same** scalar ratio $`\lambda`$ on every component.

**Monotone safeguard.** Raw Aitken can diverge when
$`|\Delta^2 V^{(n)}|`$ is near zero or the convergence ratio varies
across components. We apply a SQUAREM-style *test step*: after forming
$`\hat{V}`$, compute $`T\hat{V}`$ and only accept the extrapolation if
$`\|T\hat{V} - \hat{V}\|_\infty \le \|V^{(n+2)} - V^{(n+1)}\|_\infty`$;
otherwise revert to $`V^{(n+2)}`$.

#### Theory

For sequences with asymptotically constant ratio, Aitken converts
$`O(\lambda^n)`$ convergence to $`O(\lambda^{2n})`$, a quadratic
improvement in the exponent. In practice the Bellman iterates do not
converge with a perfectly constant ratio, so the actual gain is
problem-dependent.

#### Usage

``` r
bellman_operator(util, P, beta = 0.95,
                 inner_algo = "aitken", engine = "cpp")
```

**When to use:** Medium-sized problems ($`50 \le S \le 300`$) with high
discount factors ($`\beta \ge 0.95`$), where the slow scalar geometric
tail dominates. Performs best when value function components converge at
similar rates. The monotone safeguard makes it robust but introduces an
extra Bellman step per cycle.

------------------------------------------------------------------------

### Steffensen’s Method

#### Algorithm

Steffensen (1933) applies Aitken’s formula to the *residual sequence*
$`g^{(n)} = TV^{(n)} - V^{(n)}`$ rather than the value-function sequence
itself, which can improve numerical stability:

``` math

\hat{V}^{(n)} = V^{(n)} - \frac{(g^{(n)})^2}{g^{(n+1)} - g^{(n)}},
```

again applied component-wise and with the same monotone test-step
safeguard.

#### Theory

Steffensen’s method is equivalent to applying Newton’s method to the
fixed-point equation $`F(V) = TV - V = 0`$ using a finite-difference
approximation of the Jacobian. Near the fixed point, where $`T`$ is
approximately linear with spectral radius $`\beta`$, the method achieves
*superlinear* (quadratic) convergence (Burden & Faires 2010, §2.5).

The key advantage over plain Aitken is that the residual $`g`$ is more
sensitive to location near $`V^*`$, so the quadratic regime is entered
sooner.

#### Usage

``` r
bellman_operator(util, P, beta = 0.95,
                 inner_algo = "steffensen", engine = "cpp")
```

**When to use:** Similar setting to Aitken but often slightly faster
when the value function has heterogeneous convergence rates across
states. Prefer Steffensen over plain Aitken as a first-try
scalar-extrapolation method.

------------------------------------------------------------------------

### SQUAREM

#### Algorithm

SQUAREM (Varadhan & Roland 2008) is a squared-iterative-scheme
accelerator for fixed-point iterations. Given two auxiliary steps
$`V^1 = TV^{(n)}`$ and $`V^2 = TV^1`$, define

``` math

r = V^1 - V^{(n)}, \qquad
v = V^2 - 2V^1 + V^{(n)} = (TV^1 - V^1) - (TV^{(n)} - V^{(n)}),
```

and compute the scalar step-length

``` math

\alpha = -\frac{\|r\|_2}{\|v\|_2},
\qquad \alpha \le -1.
```

The proposed extrapolation is

``` math

\hat{V} = V^{(n)} - 2\alpha\,r + \alpha^2\,v.
```

**Monotone safeguard.** A third Bellman step $`T\hat{V}`$ is computed;
if $`\|T\hat{V} - \hat{V}\|_\infty > \|V^2 - V^1\|_\infty`$ the
extrapolation is rejected and $`V^{(n+1)} = V^2`$.

#### Theory

SQUAREM is derived from the Cauchy–Barzilai–Borwein gradient method
applied to the least-squares objective $`\min_V \|TV - V\|^2`$. It can
be viewed as a parameter-free version of restarted Polyak momentum.
Varadhan & Roland (2008) prove that SQUAREM accelerates *any*
contractive fixed-point iteration and establish global convergence under
mild conditions. Empirically it is among the most robust of the scalar
extrapolation schemes.

#### Usage

``` r
# Default for 50 < S <= 500 under "auto" heuristic
bellman_operator(util, P, beta = 0.95,
                 inner_algo = "squarem", engine = "cpp")
```

**When to use:** Robust default for medium state spaces. Preferred over
raw Aitken/Steffensen when robustness is paramount (the safeguard costs
one extra step but prevents divergence on difficult outer-loop parameter
values). The `"auto"` heuristic selects SQUAREM for $`50 < S \le 500`$.

------------------------------------------------------------------------

### Anderson Mixing

#### Algorithm

Anderson (1965) acceleration maintains a window of $`m`$ recent
(iterate, residual) pairs and finds the optimal affine combination of
those iterates.

At iteration $`n`$, collect the $`m`$ most recent residuals
$`F_j = TV_j - V_j`$ into a matrix
$`\mathcal{F} = [F_{n-m+1},\ldots,F_n]`$. Form the difference matrix
$`\dot{\mathcal{F}}`$ whose columns are
$`\mathcal{F}_{j+1} - \mathcal{F}_j`$, and solve the constrained problem

``` math

\min_\gamma \;\bigl\|\mathcal{F}_n + \dot{\mathcal{F}}\,\gamma\bigr\|_2^2,
```

then set

``` math

V^{(n+1)} = \sum_{j=0}^{m-1} \theta_j \bigl(V_{n-m+1+j} + F_{n-m+1+j}\bigr),
\qquad \theta = (1-\mathbf{1}^\top\hat\gamma,\,\hat\gamma^\top)^\top.
```

The method reduces to VFI when $`m = 1`$ and approaches a quasi-Newton
method as $`m \to \infty`$.

#### Theory

Walker & Ni (2011) establish that Anderson mixing is equivalent to a
multi-secant quasi-Newton update with an implicit Broyden Jacobian
approximation. Convergence theory (Toth & Kelley 2015) shows that the
method is locally $`r`$-linearly convergent with the same asymptotic
rate as the underlying fixed-point iteration, but the pre-asymptotic
reduction in residuals can be dramatic. For the Bellman contraction,
empirical evidence shows $`3\text{–}10\times`$ speedup over VFI for
$`m = 5`$ on large state spaces.

#### Usage

``` r
# window size m = 5 (default); increase for smoother value functions
bellman_operator(util, P, beta = 0.95,
                 inner_algo = "anderson", engine = "cpp",
                 m = 5L)
```

**When to use:** Large state spaces ($`S > 500`$) and problems where
$`V^*`$ is smooth (slow variation across states), so the quasi-Newton
Jacobian approximation is accurate. The `"auto"` heuristic selects
Anderson for $`S > 500`$. Increasing $`m`$ beyond 10 rarely helps and
increases the cost of the small least-squares solve.

------------------------------------------------------------------------

### Wynn Epsilon (Shanks Transformation)

#### Algorithm

The Wynn epsilon algorithm (Wynn 1956; Shanks 1955) is a recursive
scheme for accelerating scalar sequences that can be adapted
component-wise to vector sequences.

Using a rolling window of three consecutive iterates
$`(V^{(n)}, V^{(n+1)},
V^{(n+2)})`$, the component-wise accelerated estimate is

``` math

\hat{V}^{(n)}_s = V^{(n)}_s + \frac{1}{\displaystyle
  \frac{1}{V^{(n+2)}_s - V^{(n+1)}_s} -
  \frac{1}{V^{(n+1)}_s - V^{(n)}_s}}.
```

Algebraically this is the $`e_2`$ entry of the epsilon table, which
corresponds to a Padé $`[1/1]`$ rational approximation to the sequence.

**Monotone safeguard.** The same test-step safeguard as SQUAREM is
applied.

#### Theory

The Shanks transformation (Shanks 1955) is the theoretical basis: it
exactly recovers the limit of *any* linear recurrence in a finite number
of terms. For a sequence satisfying $`V^{(n)} - V^* = \sum_{k=1}^p c_k
\lambda_k^n`$ with $`p`$ dominant eigenvalues, the $`e_{2p}`$ entry of
the epsilon table equals $`V^*`$ exactly. In the Bellman context, the
iteration is linear near $`V^*`$ with spectral radius $`\beta`$; the
epsilon accelerator targets this dominant mode.

Wynn epsilon is algebraically related to Aitken Δ² (they coincide for
$`p=1`$) but can handle multi-modal convergence better through its
recursive structure.

#### Usage

``` r
bellman_operator(util, P, beta = 0.95,
                 inner_algo = "epsilon", engine = "cpp")
```

**When to use:** When the value function converges with a single
dominant eigenmode (typical for problems with one strongly connected
component in the transition graph) and $`\beta`$ is very high
($`\ge 0.97`$). Similar performance to Aitken/Steffensen; choose based
on numerical diagnostics.

------------------------------------------------------------------------

### Modified Policy Iteration (Newton-MPI)

#### Algorithm

Modified Policy Iteration (Puterman & Shin 1978) is a middle ground
between VFI (\$k\_{\rm eval} = 1\$) and full Howard PI (\$k\_{\rm eval}
= \infty\$).

At each outer iteration:

1.  **Improvement step.** Compute the greedy policy $`\pi^{(n)}`$ and
    the CCP matrix $`\hat{P} = P_{\pi^{(n)}}`$ using the soft-argmax
    under the logit model.

2.  **\$k\_{\rm eval}\$ evaluation steps.** Iterate \$\$V^{(i+1)}\_{\rm
    eval} = r\_\pi + \beta \hat{P}\\V^{(i)}\_{\rm eval}, \quad i = 0,
    \ldots, k\_{\rm eval}-1,\$\$ starting from \$V^{(0)}\_{\rm eval} =
    V^{(n)}\$.

3.  Set \$V^{(n+1)} = V^{(k\_{\rm eval})}\_{\rm eval}\$.

#### Theory

Let $`\lambda_{\pi}`$ be the spectral radius of $`\beta \hat{P}`$ (at
most $`\beta < 1`$). After $`k`$ evaluation steps the error satisfies

\$\$ \\V\_{\rm eval}^{(k)} - V\_\pi\\\_\infty \\\le\\
\lambda\_{\pi}^k\\\\V^{(n)} - V\_\pi\\\_\infty. \$\$

Puterman & Shin (1978) show that the outer iteration converges
superlinearly when \$k\_{\rm eval} \ge 2\$. The optimal \$k\_{\rm
eval}\$ balances the cost of evaluation steps against the benefit of a
more accurate policy-improvement step. Empirically, \$k\_{\rm eval} \in
\\10, 20\\\$ captures most of the benefit of full PI at a fraction of
its cost.

#### Usage

``` r
bellman_operator(util, P, beta = 0.95,
                 inner_algo = "newton_mpi", engine = "cpp",
                 k_eval = 20L)
```

**When to use:** When Howard PI is too expensive ($`S`$ large, linear
solve cost $`O(S^3)`$ prohibitive) but plain VFI is too slow. The C++
implementation is particularly efficient because it avoids forming
$`P_\pi`$ explicitly. Larger \$k\_{\rm eval}\$ is better when $`\beta`$
is high.

------------------------------------------------------------------------

### Gauss-Seidel / Successive Over-Relaxation (SOR)

#### Algorithm

Standard VFI applies the Bellman operator $`T`$ to the *entire* state
vector simultaneously (Jacobi-style). Gauss-Seidel instead updates
states one at a time, immediately re-using the latest values:

\$\$ V^{(n+1)}\_s = \bigl(T\_{\rm GS} V^{(n,s)}\bigr)(s), \qquad s = 1,
\ldots, S, \$\$

where $`V^{(n,s)}`$ denotes the iterate that has already been updated at
states $`1, \ldots, s-1`$ in the current sweep.

Successive Over-Relaxation damps or extrapolates each update with
parameter $`\omega \in (0, 2)`$:

\$\$ V^{(n+1)}\_s = (1 - \omega)\\V^{(n)}\_s + \omega\\(T\_{\rm GS}
V^{(n,s)})(s). \$\$

$`\omega = 1`$ recovers plain Gauss-Seidel; $`\omega > 1`$ is
over-relaxation (acceleration); $`\omega < 1`$ is under-relaxation
(stabilisation).

#### Theory

For linear contractions with a consistently ordered coefficient matrix,
SOR converges with rate

\$\$ \rho\_{\rm SOR}(\omega) = \left(\frac{\omega - 1 +
\sqrt{(\omega-1)^2 + \omega^2\\\rho\_{\rm J}^2}}{...}\right), \$\$

where \$\rho\_{\rm J}\$ is the Jacobi spectral radius. The optimal
\$\omega^\* = 2/(1 + \sqrt{1-\rho\_{\rm J}^2})\$ achieves a convergence
rate of $`\omega^* - 1`$, which is strictly less than \$\rho\_{\rm J}\$.

For the Bellman operator the theoretical optimum is $`\omega^* \approx
1 + \beta/(1+\sqrt{1-\beta^2})`$, but since states need not be
consistently ordered in a DDC model, gains are problem-dependent. The
C++ implementation is cache-efficient because it processes states in
sequence.

#### Usage

``` r
bellman_operator(util, P, beta = 0.95,
                 inner_algo = "sor", engine = "cpp",
                 omega = 1.5)   # tune in (1, 2) for acceleration
```

**When to use:** Problems where transitions are *sparse and
lower-triangular* in state order (e.g., durables with only forward
wear), or when memory bandwidth is the bottleneck (Gauss-Seidel
reads/writes each state once per sweep vs. twice for Jacobi).
Over-relaxation ($`\omega > 1`$) can yield $`2\text{–}4\times`$ speedup
over Gauss-Seidel; the optimal $`\omega`$ should be tuned via a short
grid search.

------------------------------------------------------------------------

### Randomised Asynchronous VFI

#### Algorithm

At each “sweep” only a random subset of
$`\lceil \text{frac} \cdot S \rceil`$ states is updated, chosen without
replacement:

``` math

V^{(n+1)}_s = \begin{cases}
  (TV^{(n)})(s) & \text{if } s \in \mathcal{I}^{(n)}, \\
  V^{(n)}_s     & \text{otherwise,}
\end{cases}
```

where
$`\mathcal{I}^{(n)} \sim \text{Uniform}\bigl(\binom{\mathcal{S}}{\lceil
\text{frac}\cdot S\rceil}\bigr)`$ is a random subset of states. The
random seed is fixed via `seed` for reproducibility.

#### Theory

Bertsekas & Tsitsiklis (1989, Chapter 6) establish that *totally
asynchronous* DP is convergent for any update sequence that visits each
state infinitely often. The random selection strategy guarantees this
almost surely.

The per-sweep cost is $`O(\text{frac} \cdot S)`$ instead of $`O(S)`$, so
the algorithm is useful when: (a) full-sweep cost is prohibitive and
partial progress is acceptable, or (b) the value function has a small
active set of states with large residuals and the random selector
approximates a prioritised sweep.

Convergence in expectation is guaranteed but the rate is slower than
synchronous VFI by a factor of approximately $`1/\text{frac}`$ per unit
time.

#### Usage

``` r
bellman_operator(util, P, beta = 0.95,
                 inner_algo = "randomized", engine = "cpp",
                 frac = 0.3, seed = 42L)
```

**When to use:** Extremely large state spaces where even a single full
sweep is expensive, or as a *stochastic warm-start* before switching to
a full solver. Not recommended as a standalone solver for high-precision
convergence ($`\varepsilon \le 10^{-8}`$) because the stochastic
sampling introduces noise in the final digits.

------------------------------------------------------------------------

### Two-Level Multigrid Warm Start

#### Algorithm

Multigrid (Brandt 1977; Hackbusch 1985) applied to Bellman equations
uses a coarse-grid problem to generate a warm start for the fine grid.

1.  **Coarsening.** Partition states into \$n\_{\rm coarse}\$ contiguous
    groups of size \$\approx S / n\_{\rm coarse}\$. Form aggregated
    utility and transition matrices by averaging within each group.

2.  **Coarse solve.** Run VFI on the \$n\_{\rm coarse}\$-state problem
    to tolerance $`\varepsilon_c = 100\varepsilon`$.

3.  **Prolongation.** Assign each fine state $`s`$ the coarse-grid value
    $`V_c[g(s)]`$ where $`g(s)`$ is its group index.

4.  **Fine solve.** Run VFI on the full $`S`$-state problem starting
    from the prolongated warm start.

#### Theory

The coarse-grid correction speeds up convergence by eliminating the
**smooth, low-frequency error components** that are costly for fine-grid
iteration. For problems where the value function is approximately
constant within each coarse group (i.e., $`V^*`$ is smooth with respect
to the aggregation), the warm start is near $`V^*`$ and the fine-grid
phase requires only $`O(\log S)`$ additional iterations.

The total cost is approximately \$n\_{\rm coarse}^2 \cdot c\_{\rm
coarse} + S^2 \cdot c\_{\rm fine\\ warmup}\$, which is $`O(S^2)`$
overall but with a small constant when \$n\_{\rm coarse} \ll S\$.

#### Usage

``` r
bellman_operator(util, P, beta = 0.95,
                 inner_algo = "multigrid", engine = "cpp",
                 n_coarse = 20L,     # number of coarse groups
                 coarse_tol = 1e-6)  # can be looser than fine-grid tol
```

**When to use:** Large state spaces ($`S \ge 200`$) with *smooth* value
functions (gradual variation across ordered states, e.g. a
mileage/capital stock accumulation model). The benefit is negligible for
problems where the value function varies wildly across adjacent states,
because the prolongated warm start will be far from $`V^*`$.
Automatically sets \$n\_{\rm coarse} = \max(2, \min(S/5, 20))\$ when
`n_coarse = NULL`.

------------------------------------------------------------------------

### Concave-Monotone Argmax Bounding

#### Algorithm

For problems where both the value function and the policy function are
**monotone non-decreasing** in the state index — typical when the state
is a scalar like capital stock or asset holdings — the argmax search in
each Bellman step can be bounded.

Let $`a^*(s)`$ denote the optimal action at state $`s`$. Under monotone
concavity, $`a^*(s) \le a^*(s+1)`$. At each sweep the algorithm tracks
the previous state’s optimal action \$a^\*\_{\rm prev}\$ and only
searches \$a \ge a^\*\_{\rm prev}\$ for the current state:

\$\$ a^\*(s) = \arg\max\_{a \ge a^\*\_{\rm prev}}\bigl\[u(s,a) + \beta
P_a V(s)\bigr\], \qquad a^\*\_{\rm prev} \leftarrow a^\*(s). \$\$

#### Theory

Under the assumption of a monotone optimal policy, the total argmax work
per sweep is $`O(S + K)`$ rather than $`O(SK)`$, reducing the inner loop
cost from $`O(S^2 K)`$ to $`O(S^2 + SK)`$. For problems with large
action spaces ($`K \gg 1`$), this can yield substantial speedups.

The convergence rate per sweep is identical to VFI — the same Bellman
operator is applied — so the method only improves *wall-clock time*, not
the number of iterations.

The assumption of a monotone policy is not validated automatically.
Using this method on a non-monotone problem produces incorrect results.

#### Usage

``` r
# Only valid when optimal policy is monotone in state index
bellman_operator(util, P, beta = 0.95,
                 inner_algo = "concave_monotone", engine = "cpp")
```

**When to use:** Discrete capital stock, asset accumulation, inventory,
or durable goods problems with an ordered action space and a verified
monotone policy. Combine with `engine = "cpp"` for maximum benefit — the
inner action loop is tight C++. **Do not use** when the optimal policy
is non-monotone or the state ordering is not economically meaningful.

------------------------------------------------------------------------

## Selection Guide

### Decision Tree

    Is S very small (S ≤ 20)?
    ├── Yes → "vfi" (overhead of smarter methods dominates)
    └── No
        Is the optimal policy known to be monotone in state order?
        ├── Yes → "concave_monotone"
        └── No
            Is S ≤ 50?
            ├── Yes → "howard" (exact linear solve is cheap)
            └── No
                Is the value function smooth / slowly varying across states?
                ├── Yes
                │   ├── S ≤ 500  → "squarem" (robust scalar extrapolation)
                │   └── S > 500  → "anderson" (window quasi-Newton)
                └── No (V* has sharp variation)
                    Is a single Bellman sweep expensive (memory/time)?
                    ├── Yes → "randomized" (partial sweeps) or
                    │         "multigrid" (warm start)
                    └── No  → "newton_mpi" (k_eval=20) as robust default

### Summary Table

| Algorithm | Iter. type | Worst-case rate | Extra cost/iter | Best for |
|----|----|----|----|----|
| `vfi` | Synchronous | $`O(\beta^n)`$ | — | $`S \le 20`$ |
| `howard` | Policy iteration | Superlinear | $`O(S^3)`$ or $`O(S \cdot \text{nnz})`$ | $`S \le 200`$ |
| `aitken` | Scalar extrap. | $`O(\beta^{2n})`$ | $`+1`$ test step | High $`\beta`$, uniform convergence |
| `steffensen` | Scalar extrap. | Superlinear | $`+1`$ test step | High $`\beta`$, hetero. convergence |
| `squarem` | Scalar extrap. | Problem-dep. | $`+1`$ safeguard step | $`50 < S \le 500`$, robust |
| `anderson` | Window mixing | Linear (asymp.) | $`O(m^3)`$ QP solve | $`S > 500`$, smooth $`V^*`$ |
| `epsilon` | Sequence accel. | $`O(\beta^{2n})`$ | $`+1`$ test step | Single dominant eigenmode |
| `newton_mpi` | Modified PI | Superlinear | \$k\_{\rm eval}\$ cheap steps | Any $`S`$, high $`\beta`$ |
| `sor` | Async. Jacobi | Linear | — | Sparse triangular transitions |
| `randomized` | Random partial | Linear (stoch.) | — | Very large $`S`$, warm starts |
| `multigrid` | Hierarchy | Linear (fine) | Coarse solve | Large $`S`$, smooth $`V^*`$ |
| `concave_monotone` | Bounded argmax | $`O(\beta^n)`$ | — | Large $`K`$, monotone policy |

### Parameter Reference

| Parameter | Algorithms | Default | Guidance |
|----|----|----|----|
| `m` | `anderson` | `5L` | Increase for smoother $`V^*`$; rarely useful above 15 |
| `k_eval` | `newton_mpi` | `20L` | Increase with $`\beta`$; diminishing returns above 50 |
| `omega` | `sor` | `1.5` | Tune in $`(1, 2)`$; optimal $`\approx 1 + \beta/(1+\sqrt{1-\beta^2})`$ |
| `frac` | `randomized` | `0.3` | Fraction of states updated per sweep |
| `seed` | `randomized` | `42L` | Integer; set for reproducibility |
| `n_coarse` | `multigrid` | `NULL` | Auto: $`\max(2, \min(S/5, 20))`$ |
| `coarse_tol` | `multigrid` | `NULL` | Auto: $`100 \times \varepsilon`$ |

------------------------------------------------------------------------

## The `"auto"` Heuristic

When `inner_algo = "auto"` (the default),
[`bellman_operator()`](https://zvez-t.github.io/ddcm/reference/bellman_operator.md)
selects the algorithm based on state-space cardinality:

| Condition | Chosen algorithm | Rationale |
|----|----|----|
| $`S \le 50`$ | `howard` | Linear solve is cheap; superlinear convergence dominates |
| $`50 < S \le 500`$ | `squarem` | Robust scalar extrapolation; SQUAREM has best safeguard |
| $`S > 500`$ | `anderson` | Large-$`S`$ regime; Anderson’s window mixing scales well |

You can always override `"auto"` by specifying `inner_algo` explicitly.

``` r
# Automatic selection
bellman_operator(util, P, beta = 0.95, inner_algo = "auto", engine = "auto")

# Manual override with extra parameter
bellman_operator(util, P, beta = 0.95,
                 inner_algo = "anderson", engine = "cpp", m = 10L)
```

------------------------------------------------------------------------

## Worked Convergence Comparison

``` r
library(ddcm)
library(Matrix)

# Build a 200-state bus problem
S <- 200L
rows0 <- cols0 <- vals0 <- c()
for (s in seq_len(S)) {
  sn <- min(s + 1L, S)
  if (sn == s) {
    rows0 <- c(rows0, s); cols0 <- c(cols0, s); vals0 <- c(vals0, 1.0)
  } else {
    rows0 <- c(rows0, s, s); cols0 <- c(cols0, s, sn)
    vals0 <- c(vals0, 0.4, 0.6)
  }
}
P0 <- sparseMatrix(i = rows0, j = cols0, x = vals0, dims = c(S, S))
P1 <- sparseMatrix(i = seq_len(S), j = rep(1L, S),
                   x = rep(1.0, S), dims = c(S, S))
P <- structure(list("0" = P0, "1" = P1),
               class = c("ddcm_transitions", "list"),
               n_states = S, n_actions = 2L,
               action_levels = c(0L, 1L))
util <- matrix(0.0, S, 2L)
util[, 1L] <- -0.05 * seq_len(S)
util[, 2L] <- -1.0

# Compare iteration counts across algorithms
algos <- c("vfi", "howard", "squarem", "anderson",
           "aitken", "steffensen", "epsilon",
           "newton_mpi", "sor", "multigrid", "concave_monotone")

results <- lapply(algos, function(alg) {
  res <- suppressWarnings(
    bellman_operator(util, P, beta = 0.95,
                     inner_algo = alg, engine = "cpp",
                     tol = 1e-10)
  )
  data.frame(algorithm = alg, iter = res$iter,
             sup_norm  = res$tol_achieved,
             converged = res$converged)
})
do.call(rbind, results)
```

------------------------------------------------------------------------

## References

- Aitken, A.C. (1926). “On Bernoulli’s numerical solution of algebraic
  equations.” *Proceedings of the Royal Society of Edinburgh*, 46,
  289–305.

- Anderson, D.G. (1965). “Iterative procedures for nonlinear integral
  equations.” *Journal of the ACM*, 12(4), 547–560.

- Bertsekas, D.P. and Tsitsiklis, J.N. (1989). *Parallel and Distributed
  Computation: Numerical Methods*. Prentice-Hall.

- Blackwell, D. (1965). “Discounted dynamic programming.” *Annals of
  Mathematical Statistics*, 36(1), 226–235.

- Brandt, A. (1977). “Multi-level adaptive solutions to boundary-value
  problems.” *Mathematics of Computation*, 31(138), 333–390.

- Burden, R.L. and Faires, J.D. (2010). *Numerical Analysis*, 9th ed.
  Brooks/Cole.

- Hackbusch, W. (1985). *Multi-Grid Methods and Applications*.
  Springer-Verlag.

- Howard, R.A. (1960). *Dynamic Programming and Markov Processes*. MIT
  Press.

- Puterman, M.L. (1994). *Markov Decision Processes: Discrete Stochastic
  Dynamic Programming*. Wiley.

- Puterman, M.L. and Shin, M.C. (1978). “Modified policy iteration
  algorithms for discounted Markov decision problems.” *Management
  Science*, 24(11), 1127–1137.

- Rust, J. (1987). “Optimal replacement of GMC bus engines: An empirical
  model of Harold Zurcher.” *Econometrica*, 55(5), 999–1033.

- Shanks, D. (1955). “Non-linear transformations of divergent and slowly
  convergent sequences.” *Journal of Mathematics and Physics*, 34(1),
  1–42.

- Steffensen, J.F. (1933). “Remarks on iteration.” *Skandinavisk
  Aktuarietidskrift*, 16, 64–72.

- Toth, A. and Kelley, C.T. (2015). “Convergence analysis for Anderson
  acceleration.” *SIAM Journal on Numerical Analysis*, 53(2), 805–819.

- Varadhan, R. and Roland, C. (2008). “Simple and globally convergent
  methods for accelerating the convergence of any EM algorithm.”
  *Scandinavian Journal of Statistics*, 35(2), 335–353.

- Walker, H.F. and Ni, P. (2011). “Anderson acceleration for fixed-point
  iterations.” *SIAM Journal on Numerical Analysis*, 49(4), 1715–1735.

- Wynn, P. (1956). “On a device for computing the $`e_m(S_n)`$
  transformation.” *Mathematical Tables and Other Aids to Computation*,
  10(54), 91–96.
