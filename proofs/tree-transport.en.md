# Helly numbers for pairwise optimal transport on trees

**English** · [简体中文](tree-transport.zh.md) · [Repository home](../README.md)

Let $T$ be a finite tree with positive edge lengths. A finite family of vertex distributions is *feasible* if one joint coupling realizes the Wasserstein distance $W_1$ for every pair. Let $h(\Delta)$ be the least positive integer such that, on every tree of maximum degree at most $\Delta$, feasibility of every subfamily of at most $h(\Delta)$ distributions implies feasibility of the entire family. Each tested subfamily may use its own coupling. Set $h(\Delta)=\infty$ when no such integer exists.

**Classification theorem.** Every family on a path is feasible. In all degrees the exact answer is

```math
h(\Delta)=\begin{cases}1 & 0\le \Delta\le 2,\\ 3 & \Delta=3,\\ 6 & \Delta=4,\\ \infty & \Delta\ge 5.\end{cases}
```

On any fixed five-leaf star and for each integer $n\ge 1$, there exist $4n+1$ rational distributions such that the entire family is infeasible and every proper subfamily is feasible. Each distribution is supported on the center and two leaves. The result holds in particular with all five edge lengths equal to one.

The tree reduction rests on uniqueness of the law on each edge cut. The star reduction expresses feasibility as membership in the stable-set polytope of a graph whose vertices are increments of leaf probabilities. Up to four leaves, a violated clique inequality has a witness consisting of one distribution for each pair of leaves in that clique. At five leaves a weighted inequality can involve arbitrarily many distinct probability levels. The construction gives this inequality together with a rational coupling for every single deletion. The appendix bounds the size of a witness under a specified positive fractional-coloring margin.

Li and Anantharam formulate the simultaneous pairwise problem using a multiplicative cost ratio. Here the coupling must attain ratio one in the sense of exact equality for each pair. Their Proposition 5 gives the common quantile coupling on the line. [Li and Anantharam, *Pairwise multi-marginal optimal transport and embedding for earth mover’s distance*](https://arxiv.org/abs/1908.01388).

A second, elementary construction gives a minimal infeasible family of every odd size $2n+3$ for $n\ge1$. On the unit star the least achievable maximum additive pairwise excess for this family is of order $n^{-2}$.

## Reduction from trees to stars

Let $T=(V,E)$ be a finite tree with positive edge lengths $\ell_e$. Call a finite indexed family $`(\mu_i)_{i=1}^n`$ of probability measures on $`V`$ *feasible* if it admits a joint coupling $`(X_i)_{i=1}^n`$ in which $\mathbb E d_T(X_i,X_h)=W_1(\mu_i,\mu_h)$ for every pair $i,h$.

For an oriented edge $(v,z)$, write $B(v,z)$ for the component containing $z$ after deletion of $vz$. For each unoriented edge $e$, choose one of its two sides $B_e$. Then

```math
d_T(x,y)=\sum_{e\in E}\ell_e
  \left|\mathbf 1_{B_e}(x)-\mathbf 1_{B_e}(y)\right|,
\qquad
W_1(\mu,\nu)=\sum_{e\in E}\ell_e\left|\mu(B_e)-\nu(B_e)\right|.
```

The first identity follows from the unique path between $x$ and $y$. It gives a lower bound for the second identity by taking expectations. For the reverse inequality, take an optimal two-marginal plan, which exists by compactness. If the plan sends positive mass both ways across an edge $e$, take two positive entries from opposite crossing directions and switch a common positive amount to the two pairs lying within the two sides. The four points' paths to the endpoints of $e$ show that this reduces cost by at least $2\ell_e$ per unit switched. The optimal plan therefore has only one direction of crossing across every edge, and its crossing mass is the absolute cut imbalance. [Evans and Matsen, *The phylogenetic Kantorovich–Rubinstein metric for environmental sequence samples*](https://arxiv.org/abs/1005.1699).

For events $A,C$ with $\mathbb P(A)\le \mathbb P(C)$, the probability of disagreement is $\mathbb P(C)-\mathbb P(A)+2\mathbb P(A\setminus C)$. It follows from positive edge lengths that a joint coupling is feasible exactly when, on each edge side $B_e$, the events $`\{X_i\in B_e\}`$ are almost surely nested in the order of their probabilities. For a fixed side write $b_i=\mu_i(B_e)$. The joint law of the indicator vector on that side is unique. In nondecreasing order of $b_i$, its ones form a suffix, and the probability of a suffix changing at a given threshold is the difference of its consecutive probabilities, with the two end intervals determined by $0$ and $1$. Equivalently the vector has the law of $`(\mathbf 1\{U\le b_i\})_{i=1}^n`$ for $U$ uniform on $[0,1]$. Equal $b_i$ force identical indicators almost surely. This is the binary multimaximal coupling of Dzhafarov and Kujala, Theorem 1 and Corollary 1. [Binary multimaximal couplings](https://arxiv.org/abs/1604.04799).

**Theorem (tree–star equivalence).** At each $v\in V$ form a star with center $v$, one leaf for every $z\in N(v)$, branch length $\ell_{vz}$, and projected measures

```math
\mu_i^v(z)=\mu_i(B(v,z))\quad(z\in N(v)),\qquad
\mu_i^v(v)=\mu_i(v).
```

The family on $T$ is feasible if and only if the family on each such star is feasible.

**Proof.** Given a feasible coupling on $T$, project each $X_i$ to the first neighbor on the path from $v$ to $X_i$, using the center if $X_i=v$. Its leaf events are the original cut events, so the projected coupling is feasible.

Conversely let $Q_v$ be a feasible joint law at each star, and write $`D_i(v)\in\{v\}\cup N(v)`$ for its $i$-th coordinate. Across the edge $vz$, the two indicator vectors

```math
\left(\mathbf 1\{D_i(v)=z\}\right)_{i=1}^n
\quad\text{and}\quad
\left(1-\mathbf 1\{D_i(z)=v\}\right)_{i=1}^n
```

have the same law by uniqueness of the nested indicator law, since their respective means coincide for all $i$. Root the tree and sample its root star according to $Q_v$. Given the parent state, sample each child star from its own $Q_z$ conditional on the second vector matching the first vector supplied by the parent. The agreement of the two vector laws ensures that the child has its prescribed unconditional law. Values of a conditioning vector with probability zero may be assigned arbitrary conditional laws. Repeating the construction along the rooted tree preserves all $Q_v$ and makes all edge vectors agree almost surely.

For each $i$ and sample, orient an edge from $v$ to $z$ when $D_i(v)=z$. The matching vectors give precisely one direction per edge, and every vertex has outdegree zero or one. Since $|E|=|V|-1$, there is precisely one vertex with outdegree zero. The edge orientations on a tree have no directed cycle, so following arrows from any vertex ends at this unique sink. Let $X_i$ be the sink. The event $X_i=v$ is exactly $D_i(v)=v$, so $X_i$ has law $\mu_i$. For a neighbor $z$, the event $X_i\in B(v,z)$ is exactly $D_i(v)=z$. The glued law therefore has nested cut events and is feasible. $\square$

For $\Delta\ge 1$, the least Helly number for trees of maximum degree at most $\Delta$ equals that for the $\Delta$-leaf star, with infinity allowed. In one direction the star is itself such a tree. In the other direction, if every subfamily of size at most $h$ is feasible on $T$, its projection to every star is feasible by the theorem. A star of degree less than $\Delta$ embeds into the $\Delta$-leaf star by giving the other leaves zero mass, so the star Helly property implies feasibility at every vertex. The theorem then gives feasibility on $T$. The same least number applies when the maximum degree is prescribed to equal $\Delta$.


## Stable-set formulation on a star

On a $d$-leaf star, write $p_{ij}$ for the mass of leaf $j$ in measure $i$. The center has mass $1-\sum_j p_{ij}$. The edge criterion says that feasibility is equivalent to having events $A_{ij}$ of probabilities $p_{ij}$, nested in order of $p_{ij}$ for each fixed $j$, and pairwise disjoint across leaves for each fixed $i$, up to null sets. Assign the outcome to the center whenever no leaf event occurs.

For each leaf $j$, write its distinct positive levels as $0=a_{j,0}<a_{j,1}<\cdots<a_{j,m_j}$ and set $w_{j,s}=a_{j,s}-a_{j,s-1}$ for $1\le s\le m_j$. Construct a conflict graph $G$ with one vertex $(j,s)$ for each increment. The vertices of a fixed leaf form a clique, called its track. For distinct leaves $j,k$, join $(j,s)$ and $(k,t)$ exactly when some row $i$ satisfies $a_{j,s}\le p_{ij}$ and $a_{k,t}\le p_{ik}$. In each track, smaller levels have larger closed neighborhoods, since any row witnessing an edge for a level also witnesses it for all lower levels on that track.

**Proposition.** The family on the star is feasible if and only if $`w\in\mathrm{STAB}(G)`$, the convex hull of the incidence vectors of stable sets of $G$.

**Proof.** In a feasible family, all events of a given leaf and level agree almost surely. For each leaf take the successive increments of its event chain, starting from the empty event at level zero. These increment events have probabilities $w_{j,s}$. The increments within one track are disjoint, and each cross-track edge has a witnessing row that forces its two increment events to be disjoint. Thus the set of increments containing a random outcome is a stable set with inclusion probabilities $w$.

Conversely, realize $w$ as the vector of inclusion probabilities of a random stable set. For row $i$ take as $A_{ij}$ the event that the stable set contains a vertex $(j,s)$ with $a_{j,s}\le p_{ij}$. At most one vertex per track can belong to the stable set, so this event has probability $p_{ij}$ by summation of the increments. These events are nested within each track. If two occurred for one row, the associated vertices would be adjacent by the definition of the graph. The event criterion now yields a feasible family. $\square$

Equivalently, $w$ has a weighted fractional coloring of total weight at most $1$. Such a coloring assigns nonnegative weights $x_S$ to the stable sets $S$ so that $\sum_{S\ni u}x_S\ge w_u$ for each vertex $u$. Append weight on the empty set to reach total $1$ and interpret it as a law of a random stable set. Independently deleting vertices with excessive inclusion probabilities gives inclusion probabilities exactly $w$, while every outcome remains a stable set.

## Exact Helly numbers through degree four

### Perfection of the slice graph

For a star with $d$ leaves, write $p_{ij}$ for the mass that row $i$ puts on leaf $j$. The vertices in column $j$ are the positive observed levels $t_{j,1}<\cdots<t_{j,m_j}$, with slice weights $t_{j,r}-t_{j,r-1}$ and $t_{j,0}=0$. Each column is a clique. A vertex at level $s$ in column $j$ is adjacent to a vertex at level $t$ in a different column $k$ exactly when some row $i$ satisfies $p_{ij}\ge s$ and $p_{ik}\ge t$. The neighborhoods outside a column are therefore nested as the level varies. Each column is a chain for the vicinal preorder, so the slice graph has Dilworth number at most $d$. Payan's perfectness theorem for graphs of Dilworth number at most four applies when $d\le 4$. [Payan, *Perfectness and Dilworth number*](https://doi.org/10.1016/0012-365X%2883%2990064-X).

The cycle argument also gives the conclusion directly from the strong perfect graph theorem. In an induced cycle of length at least four, two vertices of the same column would have to be consecutive because they are adjacent. The vertex with the larger outside neighborhood would also be adjacent to the other vertex's second neighbor on the cycle, yielding a chord. This second neighbor lies outside the column because three vertices from a column would form a triangle. In the complement, each column is independent, and its vertices still have nested neighborhoods outside that column. Two vertices of the same column in an induced cycle of length at least five would therefore have nested neighborhoods *in the cycle*. Both neighborhoods have size two, so they would coincide. Distinct vertices of such a cycle have different neighborhoods. Every induced cycle of length at least five in either graph thus uses distinct columns. For $d\le 4$, the graph has neither an odd hole nor an odd antihole, so it is perfect. [Chudnovsky, Robertson, Seymour and Thomas, *The strong perfect graph theorem*](https://annals.math.princeton.edu/2006/164-1/p02).

On a perfect graph, the stable-set polytope is the set of nonnegative weights whose sum over each clique is at most one. By the slice representation, the star family is feasible exactly when its slice weights meet these clique inequalities. [Chvátal, *On certain polytopes associated with graphs*](https://doi.org/10.1016/0095-8956%2875%2990041-6).

### A subfamily witnessing a clique violation

This step applies to any number $d$ of leaves. Given a clique $K$, let $J$ be the columns it meets and $t_j$ the largest level it contains in column $j\in J$. Adding all lower levels in those columns preserves the clique because cross-column adjacency persists when either level decreases. The enlarged clique has weight $\sum_{j\in J}t_j$ by telescoping. A clique of weight greater than one therefore yields a set of at least two columns $J$ with

$$
\sum_{j\in J}t_j>1.
$$

For each pair of distinct columns in $J$, select one row that reaches both levels. This gives a subfamily of at most $\binom{|J|}{2}$ rows. Suppose it has a feasible coupling. For each $j\in J$, take the event of visiting leaf $j$ in a selected row of smallest $j$-mass among those with $j$-mass at least $t_j$. By nesting, this event is contained up to null sets in the leaf-$`j`$ event of every selected row that reaches $t_j$. On adjoining an independent uniform random variable, shrink it to an event $A_j$ of probability exactly $t_j$. This handles the case in which the selected rows do not attain $t_j$ exactly. For every distinct $j,k\in J$, the witness row for that pair makes $A_j$ and $A_k$ disjoint up to null sets. This contradicts their summed probability. Thus the selected subfamily is already infeasible.

For stars with $d=3,4$, perfection now gives the upper bound $\binom{d}{2}$ on the number of rows needed to witness infeasibility. For trees of maximum degree three or four, apply the star reduction. If each subfamily of at most the required size couples on the tree, it couples on every projected star, hence each full projected family couples. The star couplings then glue to a coupling on the original tree. For degree at most two every tree is a path or a singleton. On a path, a common uniform variable and the inverse distribution functions in path order give nested indicators for every edge cut. Every finite family therefore couples.

### Sharpness

For $d\ge 3$, set $p=1/(d-1)$ and take one measure per unordered pair of distinct leaves of a $d$-leaf star. The measure for $`\{j,k\}`$ gives mass $p$ to each of $j,k$ and mass $1-2p$ to the center. In a feasible coupling of the full family, all leaf-$`j`$ events with mass $p$ would agree up to null sets by nesting. Call their common event $A_j$. The row for $`\{j,k\}`$ forces $A_j$ and $A_k$ to be disjoint. Then the events $A_1,\ldots,A_d$ would have summed probability $dp>1$.

Every proper subfamily omits a pair $`\{a,b\}`$. Partition the probability space into $d-1$ sets of mass $p$. Use the same set for $A_a$ and $A_b$, and distinct remaining sets for all other leaves. For each included pair, send its two sets to its two leaves and the rest to the center. The two sets within every included row are disjoint and each column has nested leaf events. This gives a feasible coupling of the subfamily. The construction proves the matching lower bounds at degrees three and four and gives $h(d)\ge \binom{d}{2}$ at every degree $d\ge 3$ for which a finite $h(d)$ exists.

For $d=3$ the example has zero center mass. On a unit star the cost between two leaves is twice the disagreement indicator, so this triple is also the familiar obstruction to simultaneous maximal coupling in the discrete metric. It appears in Dzhafarov and Kujala, Example 1, and in the introduction of Angel and Spinka. [Dzhafarov and Kujala](https://arxiv.org/abs/1604.04799) · [Angel and Spinka](https://arxiv.org/abs/1903.00632).

## A threshold-switch construction on five leaves

For every integer $n\ge 1$, there are $2n+3$ distinct probability distributions on a five-leaf star that admit no coupling simultaneously attaining $W_1$ for every pair, while every proper subfamily admits such a coupling. The construction works with any positive edge lengths. On the unit-edge star its smallest possible maximum additive pairwise excess is between $1/[n(4n+1)]$ and $1/n^2$.

### The obstruction

Let $p=1/(2n)$. The table gives the five leaf probabilities in units of $p$. Each row puts its remaining probability at $o$.

| Distribution | $A$ | $B$ | $C$ | $D$ | $E$ |
|---|---:|---:|---:|---:|---:|
| $R_j$, $0\le j\le n$ | $j$ | $n-j$ | $n-j$ | $j$ | $0$ |
| $Q_i$, $0\le i<n$ | $i+1$ | $n-i$ | $0$ | $0$ | $0$ |
| $H_C$ | $0$ | $0$ | $n$ | $0$ | $1$ |
| $H_D$ | $0$ | $0$ | $0$ | $n$ | $1$ |

Every $R_j$ has zero center mass. All other rows have center mass $(n-1)p$. The $A$ entries distinguish rows within each indexed family. The $C,D$ total distinguishes the $R_j$ from the $Q_i$, and the two $H$ rows are distinguished by their positive $E$ entries and their different support on $C,D$. In particular, when $n=1$ the five rows are distinct, with supports $`\{B,C\},\{A,D\},\{A,B\},\{C,E\},\{D,E\}`$.

Suppose there is a simultaneously optimal coupling. Write $A_j,B_j,C_j,D_j$ for the four leaf events of $R_j$. They partition the space. The $E$ events of $H_C,H_D$ agree and define an event $J$ of probability $p$. The $C$ event of $H_C$ equals $C_0$, and the $D$ event of $H_D$ equals $D_n$, by equality of the corresponding leaf probabilities. Thus $J$ avoids $C_0$ and $D_n$. Nesting implies that it avoids every $C_j$ and $D_j$.

It follows that every point of $J$ belongs to $A_j\cup B_j$ at every step $j$, beginning in $B_0$ and ending in $A_n$. At the first step $i+1$ where such a point belongs to $A_{i+1}$, it lies in $A_{i+1}\cap B_i$. Yet the two leaf events of $Q_i$ agree with $A_{i+1}$ and $B_i$ by their probabilities, and must be disjoint. This rules out $J$ of positive probability.

### Couplings after one deletion

Use a space consisting of $2n$ atoms $S_i,T_i$, $0\le i<n$, each with probability $p$. In the ordinary assignment, until and including step $i$, atom $S_i$ belongs to $B$ and atom $T_i$ belongs to $C$. At step $i+1$ and afterward, $S_i$ belongs to $D$ and $T_i$ belongs to $A$. For a specified index $k$, the switched assignment exchanges these two destinations at $i=k$, so $S_k$ goes to $A$ and $T_k$ goes to $D$. This gives disjoint events $A_j,B_j,C_j,D_j$ with the required probabilities at every step in either assignment. The $A,D$ events grow and the $B,C$ events shrink.

In the switched assignment, take the two $H$ rows' common $E$ event to be $`\{S_k\}`$, and use $C_0$ and $D_n$ for their other positive leaf events. This is valid because $S_k$ is always in $B$ or $A$. Give each kept $Q_i$ the two events $A_{i+1},B_i$ unless a modification is specified below. These events are disjoint for $i\ne k$. Indeed, the only atom that can go from $B$ to $A$ is $S_k$, and it lies in $A_{i+1}\cap B_i$ precisely when $i=k$.

- **Delete $Q_k$.** Use the switched assignment at $k$ and keep the events just defined for all remaining rows.
- **Delete $R_j$ for $0<j<n$.** Switch at $k=j-1$. For the $A$ event of $Q_{j-1}$, replace $S_{j-1}$ by $T_j$ in $A_j$. The resulting event is $`A_{j-1}\cup\{T_j\}`$, lies between $A_{j-1}$ and $A_{j+1}$, and avoids $B_{j-1}$. Only the deleted row and $Q_{j-1}$ use this probability level at $A$.
- **Delete $R_n$.** Switch at $k=n-1$. For the $A$ event of $Q_{n-1}$, use $`A_{n-1}\cup\{T_{n-1}\}`$. This event has the mass of $A_n$, contains $A_{n-1}$, and avoids $B_{n-1}$.
- **Delete $R_0$.** Switch at $k=0$. For the $B$ event of $Q_0$, use $`B_1\cup\{T_0\}`$. This event has the mass of $B_0$, contains $B_1$, and avoids $`A_1=\{S_0\}`$.
- **Delete $H_C$ or $H_D$.** Use the ordinary assignment. All $Q_i$ then have disjoint leaf events. If $H_C$ is deleted, put the remaining $E$ mass on $T_0$, which avoids $D_n$. If $H_D$ is deleted, put it on $S_0$, which avoids $C_0$.

Each construction assigns the prescribed event sizes and preserves the nesting of all retained levels at each leaf. It gives each row disjoint leaf events and uses the complement for its center event. Any proper subfamily is contained in a family with a single row deleted, so restricting the corresponding coupling proves the claim. Taking $n$ arbitrarily large excludes a finite local test at maximum degree five, and the same examples apply as soon as the permitted maximum degree is at least five.

### Additive excess on the unit-edge star

For a coupling of the full family, let $\delta$ be the maximum of $\mathbb E[d(X,Y)]-W_1(P,Q)$ over its pairs. To achieve $\delta\le 1/n^2$, start with the switched assignment at $k$, which couples all rows other than $Q_k$ optimally. Keep $B_k$ as the $B$ event of $Q_k$ and give it the $A$ event $`A_k\cup\{F_k\}`$, where $F_k=T_{k+1}$ if $k<n-1$ and $F_k=T_k$ if $k=n-1$. This event has the size of $A_{k+1}$ and avoids $B_k$. The new event contains the $A$ events of smaller-indexed $Q_i$. If any larger-indexed $Q_i$ exists, the new event is contained in $A_{k+2}$ and hence in all of their $A$ events. The $H$ rows have zero mass at $A$. Thus only pairs $Q_k,R_j$ can have excess in mode $k$. Their excess is at most $2p$ since the original $A_{k+1}$ is nested with each $A_j$, and exchanging one atom leaves a probability of at most $p$ on the wrong side of the inclusion. Mix the $n$ modes uniformly. Each pair can incur any excess in at most one mode, so $\delta\le 2p/n=1/n^2$. Every pair that can incur excess has $W_1\ge 1/2$ from the $C,D$ coordinates alone, which gives simultaneous multiplicative distortion at most $1+2/n^2$.

For the lower bound, take any coupling and write $J_C,J_D$ for the $E$ events of $H_C,H_D$. Write $`C^*,D^*`$ for the $C$ event of $H_C$ and the $D$ event of $H_D$. Let $\widehat A_i,\widehat B_i$ be the $A,B$ events of $Q_i$. Each of the following events has probability at most $\delta/2$, by the formula for the excess on a single edge.

- $J_C\setminus J_D$, since the two events have the same mass.
- $`C_j\setminus C^*`$ for $`0\le j\lt n`$, and $`D_j\setminus D^*`$ for $1\le j\le n$, since each step event has mass no larger than its corresponding starred event.
- $A_{i+1}\setminus\widehat A_i$ and $B_i\setminus\widehat B_i$ for $0\le i<n$, since the compared events have equal masses.

Every point of $J_C$ belongs to at least one of these events. If it avoids the first two groups, it also lies in $J_D$ and avoids all the $C_j,D_j$, by disjointness within the two $H$ rows. Its first entry into an $A$ event again identifies an $A_{i+1}\cap B_i$. Since $\widehat A_i,\widehat B_i$ are disjoint, the point belongs to the third group. Taking probabilities and summing over the $4n+1$ events gives $p\le (4n+1)\delta/2$, or $\delta\ge 1/[n(4n+1)]$.

## Five-leaf obstructions with only two positive leaves per distribution

**Theorem.** For every integer $n\ge 1$, a five-leaf star with arbitrary positive edge lengths admits a family of $4n+1$ rational probability distributions that has no common pairwise $W_1$-optimal coupling. Every proper subfamily has such a coupling. Consequently $h(\Delta)=\infty$ for every $\Delta\ge 5$.

Use the slice representation above. Call a set of slices *compatible* if it is a stable set of the conflict graph. After a row is removed, we retain the original slice lists. Any law on the resulting compatible sets with the original inclusion probabilities gives the correct marginals for every surviving row by summing its prefixes. This remains true if deleting the row removes an observed level.

### The rows and their compatibility graph

Write $q=4n+1$, $u=1/(n+1)$, $\epsilon=u/(5q)$, and $\sigma=2(1+\epsilon)/q$. The five leaf labels are $A,B,C,D,E$. On the four leaves other than $D$, put $n$ slices of mass $\sigma$ each. The ordered lists on those leaves are

$$
(A_n,\ldots,A_1),\quad (B_1,\ldots,B_n),\quad
(C_n,\ldots,C_1),\quad (E_1,\ldots,E_n).
$$

On leaf $D$ put the single slice $D$ of mass $\rho=(n+1)\sigma/2$. For each line of the table, include one row for each index in the indicated range. Its displayed leaf masses determine its prefixes. Put the remaining mass at the center and set the mass at each unlisted leaf to zero. The last column will be used to construct a coupling after deleting that row.

| Row | Indices | Positive leaf masses | Compatible set after deletion |
| --- | --- | --- | --- |
| $AB(k)$ | $1\le k<n$ | $A=(n-k)\sigma$, $B=k\sigma$ | $`\{A_{k+1},B_k\}`$ |
| $AE(k)$ | $1\le k<n$ | $A=(n-k)\sigma$, $E=k\sigma$ | $`\{A_{k+1},E_k\}`$ |
| $CE(k)$ | $1\le k<n$ | $C=(n-k)\sigma$, $E=k\sigma$ | $`\{C_{k+1},E_k\}`$ |
| $BC(k)$ | $1\le k\le n$ | $B=k\sigma$, $C=(n+1-k)\sigma$ | $`\{B_k,C_k,D\}`$ |
| $AC$ | one row | $A=n\sigma$, $C=n\sigma$ | $`\{A_1,C_1,E_1\}`$ |
| $AD$ | one row | $A=n\sigma$, $D=\rho$ | $`\{A_1,D,B_1\}`$ |
| $BE$ | one row | $B=n\sigma$, $E=n\sigma$ | $`\{B_n,E_n,A_n\}`$ |
| $ED$ | one row | $E=n\sigma$, $D=\rho$ | $`\{E_n,D,C_n\}`$ |

The table has $3(n-1)+n+4=q$ distinct rows. Each row has total leaf mass at most $2n\sigma<1$ because $\rho\le n\sigma$ and $4n\epsilon<1$. Every prefix length occurs on each of the four leaves with $n$ slices, and the positive level $\rho$ occurs on $D$. Thus the prescribed slice masses are exactly the successive differences of the leaf probabilities. The case $n=1$ uses the last five rows including $BC(1)$.

The edges of the compatibility graph are precisely the pairs in the following list.

```math
\begin{array}{c|c}
\text{pair}&\text{condition}\\ \hline
A_iB_j,\ A_iE_j,\ C_iE_j&i\le j
\\ C_iB_j&i\lt j
\\ B_jD,\ C_iD&\text{all indices}
\end{array}
```

For the first line, a row creates a conflict when $j\le k<i$. The rows $BC(k)$ create a conflict when $j\le k\le i$. The four unindexed rows forbid all pairs across their respective leaves. There is no row containing positive probabilities on $BD$ or $CD$. Slices on the same leaf cannot appear together.

### An obstruction for the full family

Assign a coefficient $a_v$ to each slice $v$ by

$$
a_{A_i}=a_{C_i}=i u,\qquad a_{B_i}=a_{E_i}=1-i u,\qquad a_D=u.
$$

Every compatible set has coefficient sum at most $1$. Each compatible pair satisfies the bound by the index conditions. The only possible triangles have the form $`\{B_j,C_i,D\}`$ with $i<j$, and their coefficient sum is $1+(i-j+1)u\le 1$. There is no compatible set with four slices. In particular, all of the following $q$ compatible sets have coefficient sum exactly $1$.

```math
\begin{aligned}
X_i&=\{A_i,B_i\},& Y_i&=\{C_i,E_i\},& Z_i&=\{A_i,E_i\} && (1\le i\le n),
\\ G_0&=\{B_1,D\},&G_i&=\{B_{i+1},C_i,D\} && (1\le i\lt n),&G_n&=\{C_n,D\}.
\end{aligned}
```

Let $\mathcal S$ denote this collection of $q$ sets, let $\mathbf 1_S$ be the incidence vector of $S$, and put $w=q^{-1}\sum_{S\in\mathcal S}\mathbf 1_S$. Each slice other than $D$ occurs twice, and $D$ occurs $n+1$ times. The prescribed vector of slice masses is therefore $w'=(1+\epsilon)w$. Since $a\cdot w'=1+\epsilon$, the expectation of the coefficient sum of a compatible set would exceed $1$. This rules out a common optimal coupling for the full family.

### A coupling after any single deletion

For each row, the set in its table entry becomes compatible when that row is removed. In the first three line types, the previously forbidden pair can only occur in the deleted row because the condition $j\le k<i$ reduces to a single index. For $BC(k)$ the pair $B_kC_k$ can only occur in $BC(k)$, and both $B_k$ and $C_k$ are compatible with $D$. In each of the last four lines, the only formerly incompatible pair in the displayed set is across the two leaves of the deleted row. If $t$ is the incidence vector of the displayed set, direct substitution gives $a\cdot t=1+u$ in every line.

We give a uniform bound for expressing $t$ as a linear combination of the original compatible sets. For $0\le i\le n$, choose numbers $g_i$ with

$$
g_i-g_{i-1}=t_{A_i}+t_{C_i}-t_{B_i}-t_{E_i}\quad(1\le i\le n),
\qquad \sum_{i=0}^n g_i=t_D.
$$

Successive differences determine the sequence up to a common additive constant, which the sum fixes. Set

$$
x_i=t_{B_i}-g_{i-1},\qquad y_i=t_{C_i}-g_i,\qquad z_i=t_{A_i}-x_i.
$$

Then $t=\sum_{i=1}^n(x_i\mathbf 1_{X_i}+y_i\mathbf 1_{Y_i}+z_i\mathbf 1_{Z_i})+\sum_{i=0}^n g_i\mathbf 1_{G_i}$. In fact, the coordinates at $A_i,B_i,C_i$ are $x_i+z_i,x_i+g_{i-1},y_i+g_i$, and the coordinate at $E_i$ is $y_i+z_i=t_{E_i}$ by the difference equation. The $D$ coordinate is the sum of the $g_i$.

Write the coefficients in this expansion as $b_S$ for $S\in\mathcal S$. The vector $t$ has at most three nonzero entries, all equal to one. Hence the sum of the absolute successive differences of the $g_i$ is at most $3$. Their mean $t_D/(n+1)$ lies between $0$ and $1/2$, so all $g_i$ lie in $[-3,7/2]$. Thus $x_i,y_i\le 4$ and $z_i=t_{A_i}-t_{B_i}+g_{i-1}\le 9/2$. In particular $b_S\le 5$ for every $S$. Applying the coefficients $a$ to the expansion and using $a\cdot\mathbf 1_S=1$ gives $\sum_{S\in\mathcal S}b_S=1+u$.

In the family with the chosen row deleted, assign probability $(1+\epsilon)/q-b_S/(5q)$ to each of the original compatible sets $S\in\mathcal S$, and probability $1/(5q)$ to the new set with incidence vector $t$. All probabilities are nonnegative by $b_S\le 5$. Their sum and incidence expectation are

$$
1+\epsilon-\frac{1+u}{5q}+\frac1{5q}=1,\qquad
\frac{1+\epsilon}{q}\sum_{S\in\mathcal S}\mathbf 1_S
-\frac1{5q}\sum_{S\in\mathcal S}b_S\mathbf 1_S+\frac{t}{5q}=w'.
$$

This law has the prescribed slice probabilities, so it gives a common pairwise $W_1$-optimal coupling after the deletion. Every proper subfamily lies in one such deletion and inherits its coupling by restriction. Because the number of rows tends to infinity with $n$, no finite test size suffices on the five-leaf star. At a vertex of degree at least five in any fixed tree, the vertex and five chosen neighbors form an isometric copy of a five-leaf star. Every coupling of distributions supported on these vertices stays on that copy. The obstruction therefore applies to each such tree. The same embedding transfers the sharp examples at degrees three and four.

## Appendix. Finite witnesses at a fixed dilation margin

For a leaf-mass array $P=(p_{ij})$ on a $d$-leaf star, define $\tau(P)$ as the minimum total measure of a space carrying leaf events of measures $p_{ij}$ that are nested within each leaf and disjoint across leaves within each row. The stable-set proof applies on a space of arbitrary total measure and identifies $\tau(P)$ with the weighted fractional chromatic number of the conflict graph with increment weights $w$. The minimum is attained by the finite stable-set linear program. Feasibility is equivalent to $\tau(P)\le 1$. For any $\lambda\ge 1$, the array $P/\lambda$, with the remainder put at the center, is feasible if and only if $\tau(P)\le\lambda$.

For the five-leaf family with two positive leaves per row, $\tau(P)=1+\epsilon$. Indeed, its coefficient inequality bounds every compatible-set score by one and the required total score is $1+\epsilon$. Conversely, giving each of the $q$ tight sets mass $(1+\epsilon)/q$ realizes every prescribed increment. Hence these arbitrarily large minimal obstructions have exact excess $1/[5(4n+1)(n+1)]$, which tends to zero.

**Proposition (finite witnesses).** Let $d\ge 2$ and let $k$ be a positive integer. Every finite array $P$ has a subfamily $P'$ of at most $k\binom d2$ rows such that

```math
\tau(P)\le \max\{1,\tau(P')\}+\frac{d}{k}.
```

In particular, if all subfamilies of at most $k\binom d2$ rows are feasible, then $\tau(P)\le 1+d/k$. If $\tau(P)>1+d/k$, then the subfamily $P'$ itself has $\tau(P')\ge \tau(P)-d/k>1$.

**Proof.** Put $q_{ij}=\lfloor k p_{ij}\rfloor/k$ and $Q=(q_{ij})$. For each unordered pair of distinct leaves $j,l$, consider the occupied pairs $(kq_{ij},kq_{il})$ whose entries are both positive. For every coordinatewise maximal pair select one original row realizing it. The maximal pairs are an antichain, so their first coordinates are distinct. Each first coordinate is an integer between $1$ and $k-1$, since $q_{ij}+q_{il}\le 1$. The union $P'$ of selected rows has size at most $k\binom d2$.

Take a realization of the leaf events of $P'$ on a space of total measure $`m=\max\{1,\tau(P')\}`$, adding unused measure if needed. Extend each selected leaf chain to nested events of every measure $t\in[0,m]$, keeping its existing events up to null sets. One construction adjoins an independent uniform random variable and interpolates inside each successive difference of the chain, including the complement of its largest event. Use $A_j(t)$ for these events. For a given row $i$, if $q_{ij},q_{il}$ are positive then there is a selected row for the pair $j,l$ with rounded coordinates at least $q_{ij},q_{il}$. Therefore $A_j(q_{ij})$ and $A_l(q_{il})$ are contained in two disjoint events of that selected row. If one coordinate is zero then disjointness follows from $A_j(0)=\varnothing$. This proves $\tau(Q)\le m$.

Set $\delta=1/k$ and extend a realization of $Q$ of measure $\tau(Q)$ to chains of all intermediate sizes as above. For row $i$, use its old leaf-$`j`$ event of size $`(p_{ij}-\delta)_+`$, which is contained in its event of size $`q_{ij}`$. Append a new disjoint interval of length $\delta$ for every leaf $j$. On the $j$-th new interval use a prefix of length $`\min\{p_{ij},\delta\}`$ for row $i$. Each combined event has measure $p_{ij}$. For each leaf, both pieces are nested in $p_{ij}$. For each row, the old pieces are disjoint by feasibility of the realization of $Q$, and the new pieces use different intervals. This gives $\tau(P)\le\tau(Q)+d\delta$ and proves the claim. $\square$

For a whole tree, let $P^v$ be the array of branch masses at $v$, and put $\tau_T=\max_{v\in V}\tau(P^v)$. At an isolated vertex use $\tau(P^v)=0$. The tree–star equivalence gives feasibility exactly at $\tau_T\le 1$. If $T$ has maximum degree at most $\Delta$ and $\tau_T>1+\Delta/k$, some vertex of degree at least two attains the maximum. The proposition at that vertex produces at most $k\binom{\Delta}{2}$ original measures whose projections, and hence whose joint coupling on the tree, are infeasible. The bound depends on the prescribed positive margin $\Delta/k$.

On a star the dilation bound also yields an additive transport guarantee with the original marginals. If $\tau(P)\le\lambda$ and $\lambda\ge 1$, couple the scaled measures with leaf masses $p_{ij}/\lambda$ exactly. For each $i$, couple its scaled coordinate to the original one by moving the missing masses $(1-1/\lambda)p_{ij}$ from the center to the leaves. Use the resulting conditional kernels to extend the common coupling. For any pair $i,h$, the triangle inequality and the cut formula give

```math
\mathbb E d(X_i,X_h)-W_1(\mu_i,\mu_h)
\le 2(1-1/\lambda)\sum_j\ell_j\min\{p_{ij},p_{hj}\}
\le 2(1-1/\lambda)\max_j\ell_j.
```

Here the scaled pair costs $W_1(\mu_i,\mu_h)/\lambda$, while the two marginal corrections cost $(1-1/\lambda)\sum_j\ell_j(p_{ij}+p_{hj})$ in total.
