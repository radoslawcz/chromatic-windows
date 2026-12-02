# Chromatic Windows

Chromatic Windows presents a **proposed exact solution to Problem 2 of Dębski, Lonc and Rzążewski**. The formula gives the minimum asymptotic number of equal-color pairs per site for every radius and number of colors. The proof and its priority await independent review. [Original problem, §4](https://arxiv.org/pdf/1711.05091#page=24) · [Proof](TWO_RUNS.md) · [Four-page manuscript](output/pdf/two-run-theorem.pdf)

Color a line with three colors. How few pairs of equal colors can you have within nine steps? The obvious cycle `012012…` costs **3 pairs per site**. Repeating `000011112222` costs **7/4**, and the two-run theorem gives a matching lower bound for every coloring.

![Arc counts for one color in a 12-site window. The simple cycle has twelve arcs and the blocks of four have seven.](examples/radius-nine.png)

## An optimal coloring at radius one googol

At radius $10^{100}$ the optimal three-color pattern has an attaining period of about $1.342 \times 10^{100}$ sites. Its **1,130-byte certificate** describes the runs and proves their score optimal using the manuscript's two-block lemma. The solver locates the gap with one integer square root. The checker uses only rational and integer arithmetic on the short description. [Certificate](examples/three-colors-googol.json) · [Derivation](TWO_RUNS.md#the-optimal-gap-from-one-square-root)

~~~sh
uv run --no-project python windows.py verify examples/three-colors-googol.json
uv run --no-project python windows.py compact --colors 3 --radius 1000000000000
~~~

At a trillion, the second command gives the whole sequence in one sentence. Cycle through the three colors in runs of **447,213,595,500** sites each. As the radius grows, the optimal proportion of matching neighbors tends to $\sqrt{5}-2$, about **23.61%**, compared with one third for the simple cycle.

## Try it

Run from the project directory with Python 3.10 or later. No third-party packages are needed.

~~~sh
uv run --no-project python windows.py solve --colors 10 --radius 47 --out /tmp/ten-colors.json
uv run --no-project python windows.py verify /tmp/ten-colors.json
uv run --no-project python windows.py solve --colors 3 --weights 0,2,1,0,1
uv run --no-project python windows.py future --colors 3 --history 000010100010000011110
uv run --no-project python windows.py verify examples/three-colors-radius-1000.json
uv run --no-project python two_run_audit.py
uv run --no-project python audit.py
~~~

The tool also supports a separate integer weight at each distance and can search for optimal periodic words under that score. For a nonempty period $x$ of length $n$ and integer weights $w_1,\ldots,w_k$, the objective is

$$
\frac1n\sum_{i=0}^{n-1}\sum_{d=1}^{k}w_d\,[x_i=x_{(i+d)\bmod n}].
$$

Signed weights are supported. The sites and offsets are counted with multiplicity even for a short period. The result also gives the asymptotic minimum on linear words for fixed weights, since cutting or closing a sufficiently long word changes only a bounded number of boundary terms. For unit weights and $n>2k$, minimizing this score maximizes the number of edges cut by a $t$-partition of the $k$-th power of a cycle.

## What the proof search does

1. **Solve uniform radii.** Set $q=t-1$. When $k<q$, repeating $k+1$ distinct colors gives zero. Otherwise choose a total length $s$ for the intervening $q$ runs, spread it as evenly as possible, and minimize the ratio in Theorem 1 over the integers from $q$ to $k$. The scalar optimizer uses one integer square root and at most one correction to the rounded gap. A periodic witness takes up to $tk$ symbols and the checker directly counts its pairs. The lower-bound certificate consists of rational prices. The two-block proof reduces their verification to separate lists of run and gap costs of length $k+1$. [Formula and proof](TWO_RUNS.md)
2. **Count return gaps.** For unit weights, the program tests the theorem's rational charging condition. If it holds, the program builds the matching word directly. A gap certificate asks the checker to verify the theorem's hypotheses and count the witness. The mathematical dependency for this route is the short human proof. A zero lower bound also suffices when enough distinct colors are available and all weights are nonnegative. [Theorem](THEOREM.md)
3. **Optimize a single color.** Write each color as a binary indicator and choose a supporting line for the lower convex hull of its density and energy, at density $1/t$. The individual color densities may differ. Their sum is one, so the same affine lower bound can be summed over all colors. The proof records an integer potential on the $2^k$ bit masks and one or two binary periods attaining the supporting line. Their densities bracket $1/t$, certifying the best value of this relaxation. For two colors, complementing a word gives an exact construction for arbitrary signed weights. Indeed, if one indicator has density $p$ and energy $E$, its complement has energy $E+(1-2p)\sum w_d$.
4. **Assemble a coloring.** Try to partition one period into disjoint translates of the tight binary indicators. The translates may have different densities. A successful partition immediately attains the lower bound. This witness search considers common periods up to 256 and up to 10,000 search nodes. Simple runs supply additional candidate words.
5. **Solve the joint problem when needed.** The state is the equality pattern of the last $k$ letters, recorded by naming each color in order of first appearance. An appended color is either one of those names or a fresh name. The exact minimum cycle mean gives the optimum. After one circuit the names may be permuted. The program lifts the circuit to actual letters and repeats its color permutation until the labels close. The checker enumerates all canonical windows and legal transitions, verifies the potential inequalities, and directly scores the concrete word.

Use `--method binary` to see the isolated one-color bound and its best constructed witness. Use `--method orbits` for the exact joint solver or `--method gaps` to test the analytic theorem alone. The default `auto` requires matching bounds. The state budget is 20,000 per graph and can be changed with `--max-states`. For arbitrary distance weights, either graph can grow exponentially in the radius. An exhausted budget reports an error. Standalone certificate verification uses [checker.py](checker.py).

Use `--method unit` to apply the all-radius formula. It uses a shorter surgery proof when the selected prices permit it. Use `--method diagram` to generate an independent Bellman certificate for the same unit-weight answer. The diagram search has a default budget of 1,200,000 nodes, configurable with `--max-nodes`. The `future` subcommand computes an exact minimum and a concrete continuation from the history supplied, in $O(k^3)$ arithmetic operations and $O(k)$ space. [Earlier surgery proof and diagram survey](EQUAL_WEIGHTS.md)

## Three findings with replayable evidence

| Input | Observation | Certificate |
|---|---|---|
| Three colors, unit weights through radius 9 | Alternating run lengths four and five give $16/9$. The sharp answer is $7/4$, attained by 000011112222. This invalidates extrapolating the formula beyond its hypotheses. | [Radius nine](examples/three-colors-radius-9.json) |
| Three colors, weights 0,2,1,0,1 | The run templates achieve a best value of $2/5$. Translating the tight binary words 1100000 and 1100100 assembles 0011221, which attains the sharp value $2/7$. | [Assembled word](examples/assembled-period-seven.json) |
| Three colors, weights 1,0,1,2,1 | Single-color optimization gives exactly $1/2$ in the relaxed problem. The true answer is $10/17$, attained by a 17-letter word. The 41 joint states encode the compatibility condition lost by optimizing colors independently. | [One-color proof](examples/weighted-relaxation.json) · [Joint proof](examples/weighted-orbits.json) |

For a graph certificate, the lower bound follows by summing the local inequalities around any closed walk. Every potential difference cancels. The explicit witness proves sharpness when its mean matches. De Bruijn cycle optimization is established prior work, including in the original binary problem. For general weights, the assembly step tests whether the indicators can coexist, and the joint solver measures the cost when they cannot. [Dębski, Lonc and Rzążewski](https://arxiv.org/abs/1711.05091) · [Bochi and Zhang](https://arxiv.org/abs/1501.00961)

## Verification

The reproducible audit compares 72 unit, zero, and signed-weight cases against Karp's dynamic program on the **full labeled** graph. This independent implementation uses a fixed start, a path-length table, and no quotient states or negative-cycle search. The binary and joint methods also agree on all 45 unit-weight cases with two through six colors and radii one through nine. The gap theorem applies in 26 of these cases. A separate direct enumeration checks the one-color charging inequality on 25,550 combinations of a cyclic word, radius, and neighbor rank. Six deliberately corrupted certificates are rejected. [Audit script](audit.py)

A targeted follow-up for three colors also closed both bounds at radii 10 through 15. In increasing order the exact values were $2,11/5,27/11,8/3,38/13,22/7$. The last case can be replayed with `uv run --no-project python windows.py solve --colors 3 --radius 15 --method binary --max-states 32768`.

The all-radius audit directly checks 149,792 full history/block/block patterns, compares 4,508 optimal continuation costs and their reconstructed words with unrestricted Bellman iteration, and compares 42 single-color support queries with full Karp optimization. Its 3,450 scalar-minimization checks compare the square-root solution and its tie handling with direct enumeration of the formula. The separate decision-diagram survey also agrees through radius 32. [All-radius audit](two_run_audit.py) · [Decision-diagram survey](unit_audit.py)

## Ideas

Minimum cycle means identify optimal periods. Local cost inequalities certify lower bounds. Counting colorings up to relabeling makes small counterexamples easier to find.
