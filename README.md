# First Lee–Yang zeros on covers of the cube and on graphs joined along a tree

[Proof (4 pages)](proof.pdf) · [Source](proof.md) · [Research log](log.md) · [Time-stamped research export](trace/actions.jsonl).

Partial answer to [Physics Commons PC-90127](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90127). We prove the strict comparison for every nontrivial finite cover with all positive individual couplings of the cube and Wagner graph, among other bases. There are also closure and assembly theorems. The proof uses results of [Watanabe](https://arxiv.org/pdf/2612.02542v1); it does not assume his conjecture.

Our [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1709) contained an exact check for three sheets of the cube at one coupling. The new theorems are analytic and do not depend on any computation. The examples here are additional tests, not inputs to the proof.

## Replay

Python 3.12.3, standard library. From this directory:

```sh
python3 -B checks.py
```

Expected: [check_output.txt](check_output.txt). Optional independent comparison with the [earlier edge-parity algorithm](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/4ce1b0ba4b7114b58c6ced332f979efce7087484/covers/verify.py):

```sh
curl -fsSLo parity127.py https://raw.githubusercontent.com/DelicateNorman/pc-open-questions-20261216/4ce1b0ba4b7114b58c6ced332f979efce7087484/covers/verify.py
sha256sum parity127.py
python3 -B crosscheck.py parity127.py
```

Expected SHA-256: `69415b4e347c9aef8260bf228e5c6d0c5eff61f3d5277e1c1703430f22c1451e`. The script imports that Python file. Expected counts: 9, 25, 9, 25; signs +1, -1, +1, -1.

* `local` compares the complex two-edge sum with its four fitted entries, including a leaf, equal couplings and angles close to the endpoint. Only this check uses floating point.
* `repeated` uses different sheet permutations to the same base neighbour. With edge tangents $a/9,b/9$ and angle tangent $1/7$, the sum at equal terminal spins gives the extra tangent $9(a+b)/(7(81+ab))$. We check dropping the extra couplings, restoring a single angle and restoring the full fibre.
* `branches` uses a two-site tree with four parallel edges to a new vertex at either end (rank six overall). Direct integer sums check both responses against the two-site formula after pinning. A branch's angle tangent is its marked response; add tangents by $(x+y)/(1-xy)$ and transmit through the tree edge by multiplying by $3/5$. All checks using `response` first bound the angle sum by the sum of the tangents, below $3/2$ even upstairs. Weights omit common positive constants.
* `samples` checks each root and each of the six orders for its independent neighbours, and tests one nonuniform three-sheeted lift per example. In list order starting at index $i=0$ set $\tanh J_i=(3+(i\bmod5))/9$. The first two permutations swap sheets 0,1 and 1,2 respectively; all others are identities.
* For the uniform field, condition on the complement of an independent set. Multiply linear factors for the remaining spins to count configurations by number $k$ of down spins, with each edge weighted by $q+p\sigma_v\sigma_w$ for $\tanh J=p/q$. The packing radix exceeds $2^n\prod_e(p_e+q_e)$ so there is no carry. Expand $(1-ix)^k(1+ix)^{n-k}$, $x=\tan t$, and read off the polynomial in $u=x^2$. Its finite roots are positive by Lee–Yang: $u=-1$ is excluded by positive weights, and all other complex values are attained by $\tan^2 t$. With positive constant term, signs of the coefficients after substituting $u=a/b-z$ detect a root below $a/b$: a negative coefficient is necessary and sufficient, by real factorization. The optional second algorithm recovers all weighted counts by the even-boundary expansion. Different independent sets are used in the two runs.
* Controls reject malformed matchings, an adjacent pair or repeated neighbour in the triple, swapped ordering, equal inputs and out-of-range separators. A double first root tests why checking the constant term alone is insufficient.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each): supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation, checks and writing. Original text and data [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); original code [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Third-party excerpts remain with their sources.
