---
title: "First Lee–Yang zeros on covers of the cube and on graphs joined along a tree"
author: "Xinglang Zhang and Zhiqing Cui"
date: "17 December 2026 (UTC) · Physics Commons PC-90127 · Partial result"
---

# 1. Results

Use finite loopless multigraphs and the ferromagnetic Ising weight
$w_J(\sigma)=\exp(\sum_{e=ab}J_e\sigma_a\sigma_b)$ on spins $\pm1$.
For $y\ge0$ let
$$
 F_X(y)=\sum_\sigma w_J(\sigma)e^{i y\cdot\sigma},\qquad
 K_X=\{y\ge0:F_X(sy)>0\text{ for }0\le s\le1\}.
$$
Write $t_X(\lambda)$ for the first positive zero along $y=t\lambda$,
$\lambda\ge0$, $\lambda\ne0$. A finite surjective graph cover $\pi:H\to G$
is locally bijective on incident edges; couplings and directions are
pulled back. It is trivial if each component projects isomorphically.
The base is connected. In conclusions on zeros all couplings are finite
and **strictly positive**.

**Theorem 1.** For every finite cover,
$$
 t_H(\pi^*\lambda)\le t_G(\lambda)
 \quad\text{with equality exactly for trivial covers}
$$
in **every** nonnegative nonzero direction, if:

1. $G$ has cycle rank $|E|-|V|+1\le4$; or
2. $G$ is simple, triangle-free, subcubic (maximum degree at most three) and has at most eight vertices.

This includes the cube $Q_3$ and the Wagner graph (an eight-cycle
with its opposite pairs joined), each of rank five, with arbitrary
individual couplings and no sheet bound. The result persists for
connected loopless minors and under subdivisions and attaching trees.
In fact these graphs are inversion-free in the sense of [W, Definition
7.8]. For rank at most four [W, Theorem 7.27] already proves the
uniform result and weak comparison in all directions.

**Theorem 2.** Start with a finite tree $S$, possibly a single vertex.
Attach any finite list of connected inversion-free graphs $B_i$, each
at just one vertex $a_i\in S$, with no further identifications.
Several may use the same vertex. For every finite cover of the result,
the same comparison holds, with strict inequality for nontrivial covers
provided $\lambda$ is positive somewhere on $S$. Without that proviso
we assert the weak inequality. In particular the full order and
equality statements hold for the uniform field, with no bound on the
total cycle rank. For example one may join any number of cubes at one
vertex, with unrelated sheet permutations in the different cubes.

These results do not settle all bases of rank five or the general
conjecture. We give analytic proofs; the accompanying computations
are checks only.

# 2. Rooted comparisons

In the proof, couplings may also be zero. For $y\in K_X$ write
$M_{X,v}(y)=-\partial_{y_v}\log F_X(y)=-i\langle\sigma_v\rangle_{iy}$.
An inversion consists of a choice of cover and couplings, a root $u$,
a lift $x$, and angles satisfying
$$
 y_u=0,\quad y\in K_G,\quad \pi^*y\in K_H,\quad
 M_{H,x}(\pi^*y)<M_{G,u}(y).
$$
Here “multisheeted” means at least two sheets.
Inversion-free means that no such choice exists. We use the following
inputs from [W]:

* Decreasing couplings or angles preserves membership of the first
  region and cannot increase any $M$ there. All $M$ are nonnegative,
  and every coordinate of a first-region point is below $\pi/2$
  (Theorem 2.10 and Lemmas 2.16, 2.19, 7.1, 7.3).
* For a connected multisheeted cover with positive couplings, a failure
  of strict comparison gives an inversion at **any** chosen
  $u$ with $\lambda_u>0$, at any chosen lift. Indeed take
  $y=t_G(\lambda)(\lambda-\lambda_u e_u)$ and restore the omitted
  angle at only one lift. The base is on its first boundary but the
  lifted point is strictly inside because another lift is missing the
  angle (Lemma 7.10). For disconnected covers take the minimum over
  components (Lemmas 2.9 and 7.11).
* On a fixed cover admitting inversions, minimize lexicographically
  the number of positive angles and then the number of positive edges
  among inversions, varying even the couplings and the root. All
  positive edges at the resulting root go to zero-angle vertices,
  with at least two distinct neighbours (Lemma 7.20). In degree two
  an inversion then transfers to one neighbour at unchanged angles and
  couplings (Lemma 7.14).
* A nonroot zero-angle vertex of degree at most three may be summed
  out, yielding an inversion on a cover of a smaller base, with edges
  added between distinct neighbours (Lemma 7.15). Every connected
  base on at most five vertices, and every subcubic one on six
  vertices, is inversion-free (Proposition 7.23).

Here and below edge counts in reductions refer to positive edges,
with multiplicity. Zero edges may be discarded and one may restrict
to the positive component of the root and its full preimage, by
factorization. This keeps the comparison strict in the same direction.

One elementary observation is useful. Suppose both points are in their
first regions but the marked base angle is $\alpha>0$. A strict deficit
at one lift still yields an inversion. Clear the angle at that lift and
at the base mark. When restored, either response transforms by
$$
             m\longmapsto \frac{m+\tan\alpha}{1-m\tan\alpha}.
$$
The denominators are positive by the ratio of partition functions
([W, Lemma 7.3]), so the map is strictly increasing on the relevant
interval. The deficit therefore persists after clearing the single
mark. Clear the other lifts too, using monotonicity. In particular a
comparison at zero marked angle suffices for a pointwise comparison
at any angle.

# 3. Suppression with a field

**Lemma.** A nonroot vertex $v$ of degree at most two, even with
positive angle, can be removed from an inversion. In degree two add
an edge between the neighbours if distinct, also when parallel to an
existing edge. When they coincide add no edge. The new angles and
couplings need not be the old ones. Neither cycle rank nor the maximum
degree increases.

**Proof.** Work in the positive component. Let $\alpha=y_v$ and
let $A,B>0$ be the couplings to the two terminals. Temporarily treat
their spins $s,r$ as separate arguments, even for coincident terminals.
At scale $h\in[0,1]$ the local sum is
$$
 2\cosh(As+Br+ih\alpha)=L\exp(Ksr+ips+iqr).
$$
To see this, put $C_\pm=2\cosh(A\pm B+ih\alpha)$ and take
$$
 L=\sqrt{|C_+C_-|},\quad K=\tfrac12\log(|C_+|/|C_-|),\qquad
 p,q=\tfrac12(\arg C_+\ \pm\arg C_-)
$$
with plus for $p$. The real parts are positive because
$\alpha<\pi/2$, and $|C_\pm|^2/4=\sinh^2(A\pm B)+\cos^2(h\alpha)$.
Hence $K>0$. The arguments are
$\arctan(\tanh(A\pm B)\tan(h\alpha))$, giving $p,q\ge0$,
continuous and zero at $h=0$. The other entries follow by conjugation.
This is the two-edge instance of [W, Lemma 3.10]. For a leaf use
$B=0$, so $K=q=0$ and only the first angle is added.

Apply the identity at all lifts. For distinct base terminals the new
edges form a perfect matching, since each of the original two edge
labels gives a bijection from the removed fibre to a terminal fibre.
For the same base terminal the added angles sum to $p+q$ at **each**
lift by the same bijections. The new interaction on the base is
constant; upstairs we may get edges between different lifts in that
fibre, or constants for coincident endpoints. Keep these edges for now.
The angular vectors on the remaining vertices are still pullbacks.

At every $h$ the reduced partition functions are positive by the exact
identity applied at $hy$ and $h\pi^*y$, respectively. Their couplings
as well as angles vary continuously. Both reduced models stay in their
first regions: along any such path $(J(h),z(h))$ starting at zero
angles the continuous quantity $1/t_{J(h)}(z(h))$ starts at zero
and cannot reach one. Here [W, Lemma 2.17] gives continuity away
from zero angles; set the reciprocal to zero at zero and use
$1/t_J(z)\le 2\sum_j z_j/\pi$
by positivity of the cosines before total angle $\pi/2$.

At $h=1$ the root spin is retained, so the two responses are
unchanged by summation. Now delete any extra same-fibre edges upstairs:
the point stays in its first region and the lifted response can only
decrease. This leaves a genuine cover and a strict deficit. If the
root gained an angle, use the clearing observation in Section 2.
A leaf or ordinary suppression preserves cycle rank; the coincident
case lowers it by one. These operations preserve connectivity on the
remaining base and do not increase degrees. An isolated nonroot can
just be discarded. $\square$

# 4. Descent and the eight-site case

First suppose an inversion exists on a connected base of rank at
most four. Choose a base with as few vertices as possible, then a
minimal inversion on its cover as in Section 2. Pass to the positive
component of the root; it must use all vertices by minimality, and
its cycle rank is at most four. No nonroot can have degree below three,
by Section 3. The root has at least two distinct neighbours and if
it has degree two, transfer the inversion to a neighbour and suppress
the old root. This too contradicts minimality. Thus $3n\le2|E|$
on the positive graph, so $n\le 2(4-1)=6$, with equality only for a
cubic graph. Both possibilities contradict [W, Proposition 7.23].
This proves inversion-freeness, not just weak comparison of zeros.

A subcubic graph on at most eight vertices has rank at most four
unless it is cubic on eight vertices. In the simple triangle-free
exceptional case, again choose a minimal inversion on its cover.
The positive component of the root must still have rank at least five,
hence is itself cubic on all eight vertices. The three neighbours
of its root are distinct, pairwise nonadjacent and at angle zero.
Apply [W, Lemma 7.15] successively to these **three** vertices.
Each elimination adds edges only among the eliminated vertex's
neighbours, so it does not change any remaining member of the
triple or its incident edges. Parallel edges in the output are harmless:
the final inversion has a base on at most five vertices. This is
impossible. The root need not stay subcubic during these eliminations.

# 5. Closure properties

The class of inversion-free connected bases is closed under taking
connected loopless minors. For a connected subgraph, any offending
cover extends by adding the missing fibres and arbitrary matchings of
the given sheet count, setting all omitted couplings and new angles
to zero. For an edge contraction, lift the hypothetical inversion back
by splitting the contracted vertex, joining the two halves by coupling
$R$ on the base and a matching of coupling $R$ upstairs. Assign the
old angle to just one half, respecting the incident edge labels.
Edges that would give loops may be set to zero. If the contracted
vertex was the root, mark either half at angle zero and its matching
lift.

After removing the factor $e^R$ per new bond, the partition functions
converge uniformly along the angle segments to those of the contracted
models: every disagreement costs a factor $e^{-2R}$ in a finite sum.
The marked numerators converge as well. The positive minima on the
segments and the strict deficit therefore persist for sufficiently
large **finite** $R$. This contradicts inversion-freeness before
contraction. Equivalently for a general connected minor, take a
connected subgraph of disjoint branch trees linked by the retained
edges and contract those trees.

To subdivide one edge or add one leaf, suppose an inversion exists
after the operation and take a minimal one. If the new vertex is
the root, Section 2 either excludes it or transfers the inversion away
from it. If all its incident edges are positive, Section 3 then
recovers the old base, possibly with zero couplings elsewhere. If an
incident edge has zero coupling, removal instead gives a subgraph of
the old base, and we use its root component. These cases also apply
when the new vertex was outside that component from the start.
Iteration gives the claimed closure. Section 2 now proves Theorem 1.

# 6. A tree of attachment sites

We prove the rooted comparison for a mark $u\in S$. Work at $y\in K_G$
and $\pi^*y\in K_H$ with $y_u=0$, and fix $x$ above $u$. The preimage
of the tree is a disjoint union of copies of it. Select the copy
through $x$.

**Splitting off unused junctions.** Separate the tree and all the
attached graphs upstairs, except for their junctions on the selected
tree copy. More precisely, at every other tree lift of each $a_i$ give
the lifted $B_i$ its own copy of that junction. Keep the original
angle on the tree vertex and put zero angle on each new copy. In
particular the restricted $B_i$ covers have zero angles throughout
the attachment fibre if one assigns the junction angle to the tree
also at the selected copy.

This splitting keeps the point in its first region and cannot raise
the response at $x$. Indeed connect each split pair by a bond of
strength $R$, leaving the selected junctions identified. The limit
as $R\to\infty$ recovers $H$ as in Section 5. Hence for sufficiently
large $R$ the point is in the first region; comparison with $R=0$
and passage to the limit give both assertions. The restricted pieces
with zero junction angles are in their own first regions, by dropping
other edges and angles. This is true also of the corresponding base
pieces. Denote the split graph upstairs by $D$.

**Eliminating the pieces.** With zero junction angle, let $m_i$
be the response of $B_i$ at its attachment vertex. Define $\widehat
m_i$ in its full restricted cover at the attachment on the selected
copy. Inversion-freeness gives $\widehat m_i\ge m_i\ge0$. There may
be many junction lifts in the same connected component of this
restricted cover; only one is still attached to the selected tree.

For a piece $P$ with distinguished spin $s$ at its attachment,
the sum with that spin fixed is
$$
       \tfrac12 F_P\,\big(1+i s M_{P,a}\big)
        =\tfrac12 F_P\sqrt{1+M_{P,a}^2}\,
                    \exp(i s\arctan M_{P,a}).
$$
Here $F_P$ denotes the partition function at the current angles,
and the first equality to the pinned sum follows by inserting the
indicator of the spin value. Thus the two resulting tree models have
angles
$$
 z=y|_S+\sum_i(\arctan m_i)e_{a_i},
 \qquad \widehat z=y|_S+\sum_i(\arctan\widehat m_i)e_{a_i}.
$$
All omitted factors are positive, including the partition functions
of unused tree copies. Both reduced points are in $K_S$: scale all
original angles by $h$ from zero to one, apply the identity throughout,
and use the continuous positive-path argument of Section 3. The
responses at the retained tree marks are unchanged because the
identities hold with the tree spins fixed. Consequently
$$
 M_{H,x}\ \ge\ M_{D,x}
     =M_{S,u}(\widehat z)\ \ge\ M_{S,u}(z)=M_{G,u}.
$$
There is no assumption that the twists on different pieces are
coordinated. What matters is that a **single** lifted copy of the
whole tree was available.

For $\lambda_u>0$ this excludes a failure of strict comparison on
each connected multisheeted component by Section 2. If $\lambda$
vanishes throughout the tree, approximate it by $\lambda+\epsilon e_u$
and use [W, Lemma 2.17] for the weak inequality. This proves Theorem 2.
We do not assert inversion-freeness at marks inside arbitrary attached
pieces of the assembled graph.

# Reference

[W] Yusuke Watanabe, [A Covering Conjecture for the First Lee–Yang
Zero of the Ferromagnetic Ising Model](https://arxiv.org/pdf/2612.02542v1),
arXiv:2612.02542v1 (2026). Numbering throughout refers to this version.
