# Two of four tied ports: exact marginal constraints

`proof.tex` is a standalone English insert for an article using `amsmath`.
`preview.tex` and `preview.pdf` show the typeset insert. The theorem concerns
the law of one unordered selection. It requires neither independence nor a
distributional assumption about losses. No empirical inputs are used.

## Exact decomposition

Let $E=\{12,13,14,23,24,34\}$, with $ij$ denoting an unordered pair. Write
$u_e$ for the unit mass at edge $e$, $\bar e$ for the unique disjoint edge,
and $\mathcal F=\{\{12,34\},\{13,24\},\{14,23\}\}$. Let $\Delta$ be the
probability simplex on $E$. For $F=\{e,\bar e\}$ define
$c_F=(u_e+u_{\bar e})/2$ and $C=\operatorname{conv}\{c_F:F\in\mathcal F\}$.
Each $c_F$ selects every port with probability $1/2$. For $x\in\Delta$ put
$p_i=\sum_{e\ni i}x_e$, $D(x)=\max_i|p_i-1/2|$ and $P_\delta=\{x:D(x)\le\delta\}$
within $\Delta$. Negative $\delta$ is infeasible; for $\delta\ge1/2$ every
law is feasible.

Set $m_F=\min(x_e,x_{\bar e})$. The nonnegative residual
$y=x-\sum_F 2m_Fc_F$ has mass

$$
r=1-2\sum_F m_F=\sum_{F=\{e,\bar e\}\in\mathcal F}|x_e-x_{\bar e}|.
$$

Each removed part contributes half its mass to every marginal. Thus
$p_i-1/2=\sum_{e\ni i}y_e-r/2$. No two residual edges are disjoint, so
the support is a subgraph of a star or a triangle. In either case at least
one vertex has residual incidence $0$ or $r$, while all incidences lie in
$[0,r]$. Hence $r=2D(x)$, including $r=0$.

**Independent sign check.** In port order $1,2,3,4$,

$$
2p-\mathbf1=
\begin{pmatrix}
1&1&1\\1&-1&-1\\-1&1&-1\\-1&-1&1
\end{pmatrix}
\begin{pmatrix}x_{12}-x_{34}\\x_{13}-x_{24}\\x_{14}-x_{23}\end{pmatrix}.
$$

The four rows together with their negatives are all eight sign vectors.
The maximum absolute coordinate on the left is therefore the sum of the
absolute differences on the right.

**Sharpness.** Any representation $x=(1-s)c+sz$ for $c\in C$, $z\in\Delta$,
$0\le s\le1$ has $2D(x)\le s$. Stripping attains $s=r$ by normalizing its
two parts whenever nonzero. Thus $r$ is the *least* possible unrestricted
mass. For $t=\min(2\delta,1)$ and $0\le r\le t$, retain mass $1-t$ of the
balanced part in equal-weight pairs and combine its unused mass $t-r$ with
the residual. Consequently

$$
P_\delta=(1-t)C+t\Delta .
$$

In particular $P_0=C$. Equal marginals do **not** force a uniform law over
six edges: the law $c_{\{12,34\}}$ places half its mass on each of just two
edges. The stripping rule is deterministic, but a decomposition at a larger
cap need not be unique.

## Extremizers and nonuniqueness

For finite real losses $L_e$ let $A_F=(L_e+L_{\bar e})/2$. For either
$\operatorname{ext}=\min$ or $\operatorname{ext}=\max$ the extremal expected
loss is

$$
(1-t)\operatorname{ext}_F A_F+t\operatorname{ext}_e L_e .
$$

The full set of optimizers is
$(1-t)\operatorname{conv}\{c_F:F\text{ optimal}\}
+t\operatorname{conv}\{u_e:e\text{ optimal}\}$.
Indeed no component can compensate for a suboptimal value in another
positive-weight component. Conversely, mixing any two optimal components
attains the bound. Thus uniqueness is equivalent to a unique optimal
**unordered complementary pair** if $t<1$ and a unique optimal edge if
$t>0$, imposing both conditions in the interior. The two labels $e,\bar e$
of a single complementary pair do not count as a tie.

If the two component extrema coincide, the balanced optimum remains optimal
at every tolerance. In that case the allowed marginal deviation need not be
used. If they differ and $0<t\le1$, every optimizer has $r=t$: otherwise
its decomposition at $r<t$ gives a strictly inferior bound. For $\delta>1/2$,
the cap $t=1$ is essential, even though $D(x)$ never exceeds $1/2$.

## Why the half-size rule does not extend directly

For $n=6,k=3$, assign probability $1/4$ each to $123,145,246,356$.
Every port appears twice and no two listed triples are complements. Thus
$D=0$ but stripping leaves all the mass. Setting loss zero on those four
triples and one elsewhere gives a balanced minimum of zero, whereas every
equal-weight complementary lottery costs at least $1/2$.

## Reproduction (standard library, exact arithmetic)

Run `python -B -X utf8 verify.py` in this directory. It takes no input files
and prints the same report it writes to `verification.json`. The finite checks
support, but do not replace, the proof.

* All 53,130 laws of denominator 20 (including reducible fractions) satisfy
  the identity and the sign check. All 27 residual supports occur.
* Independently of stripping, enumerate all $\binom{14}{5}=2,002$ choices
  of five active inequalities alongside normalization: six nonnegativity
  bounds and eight marginal bounds. The 750 nonsingular systems are solved
  over the rationals, then filtered for feasibility and deduplicated. This
  covers every vertex because the active normals and normalization span
  six dimensions at a vertex, also in degenerate cases.
* For $\delta=0,1/8,1/4,1/3,1/2,3/4$, the respective vertex counts are
  3, 18, 18, 18, 6, 6. The complete vertex sets match the predicted mixtures.
  All 729 vectors in $\{-1,0,1\}^6$ and two additional integer vectors give
  8,772 comparisons of the optimum, the vertices of the optimal face, and
  uniqueness, counting both directions and all six tolerances.
* The six-port counterexample is also checked using exact arithmetic.
