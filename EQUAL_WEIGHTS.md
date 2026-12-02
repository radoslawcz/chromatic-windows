# The first transition in the equal-weight coloring problem

This note records the first transition and the finite Bellman survey. The later two-block argument gives the formula at all radii. [All-radius proof](TWO_RUNS.md)

Let $q=t-1$ for an alphabet of $t\ge2$ colors. For an $n$-letter period, count equal pairs at forward offsets $1,\ldots,k$ in its periodic extension and divide by $n$. Write $a_{k,t}$ for the infimum over periods.

The one-color relaxation takes a mixture of periodic binary words with mean occupancy $1/t$, minimizes the mean number of occupied–occupied pairs per site, and multiplies the answer by $t$. Write its value as $R_{k,t}$. Picking a color uniformly from a periodic coloring gives an admissible mixture of its indicator words. Consequently $R_{k,t}\le a_{k,t}$. If there is a lower bound for all mixtures and a coloring attaining that bound, both optima are determined.

## An exact interval and its first departure

For every $q\le k\le 2q^2$, put $m=\lfloor k/q\rfloor$. Then

$$
 R_{k,t}=a_{k,t}=m-\frac{q}{k}\binom{m+1}{2}.
$$

For $k<q$ both values are zero. At the very next radius,

$$
 R_{2q^2+1,t}=a_{2q^2+1,t}
 =q-\frac12+\frac{1}{2q}.
$$

For $q\ge2$ this is strictly less than the extrapolated first formula, by $(q-1)/(2q(2q^2+1))$. The transition changes the optimal construction while preserving exactness of the relaxation.

For three colors the transition is at radius nine. For ten colors it is at radius 163, where cycling the ten colors in runs of eighteen attains $77/9$. The proof below applies to every alphabet size. The earlier gap-counting argument covered a range of order $t^{3/2}$. [Earlier theorem](THEOREM.md)

## A finite-word lemma

For a finite binary word let $M,H,E$ denote its number of ones, its number of zeros, and its number of pairs of ones at distance $1$ through $k$, respectively. Set $J=E-\alpha M+\beta H$. Let $I_k(a)$ be the number of such pairs in a contiguous run of $a$ ones. Suppose

$$
 0\le\beta\le1,\quad 0\le\alpha\le k,\qquad
 I_k(a)-\alpha a\ge-\beta k\quad(a\ge0).
$$

**Lemma.** Every finite word satisfies $J\ge-\beta k$. Every periodic word satisfies $J\ge0$ per period, with pairs counted cyclically.

**Proof.** Erase trailing zeros. This weakly decreases $J$. If at least two occupied runs remain, write the suffix as $1\,0^g\,1^a$, taking the displayed single one to be the last letter of the previous occupied run.

* If $g+a\le k$, move the displayed one right across the gap. It already interacted with every one in the last run. Its distance from every earlier one increases, so the pair count weakly decreases. Symbol counts are preserved.
* If $g+a>k$, erase the final gap and run. Their contribution to $J$ is at least
  $$
  \beta g+I_k(a)-\alpha a+(k-g)_+.
  $$
  The last term counts interactions with the single displayed one. All other interactions with the prefix are nonnegative. For $g\ge k$, the expression is at least $\beta(g-k)\ge0$. For $g<k$, it is at least $(1-\beta)(k-g)\ge0$.

Each erasure shortens the word. At fixed length, each move reduces the number of ones before the final occupied run. The process terminates at the empty word or a single occupied run with possible leading zeros. Its $J$ is at least $-\beta k$ by hypothesis. All operations weakly decreased $J$, which proves the finite bound. For a periodic word concatenate $N$ copies and apply the finite bound. The difference between linear and cyclic counts at the two ends is bounded by $k(k+1)/2$ for all sufficiently large $N$. Divide by $N$ and let $N$ increase. ∎

Checking the hypothesis on $I_k$ takes one integer evaluation. Its successive increments are $\min(a,k)$ on going from length $a$ to $a+1$. Thus a minimizer of $I_k(a)-\alpha a$ is $a=\lceil\alpha\rceil\le k$.

Dividing the periodic inequality by length gives a lower bound of $\alpha p-\beta(1-p)$ for any binary word of density $p$. Averaging over a mixture of mean density $1/t$ gives $R_{k,t}\ge\alpha-q\beta$.

## Proof of the interval formula

Choose $m$ with $mq\le k\le(m+1)q$ and $1\le m\le2q-1$. The floor works throughout the stated interval except at $k=2q^2$, where we use $m=2q-1$. Put $C=\binom{m+1}{2}$, $\alpha=m$, $\beta=C/k$. Since $(m+1)/2\le q$, we have $C\le mq\le k$. The minimum single-run value is $I_k(m)-m^2=-C$. The lemma therefore gives $R_{k,t}\ge m-qC/k$.

Rotate the $t$ colors through successive runs. Independently repeat a list of $q$ run lengths in $\{m,m+1\}$ with sum $k$. Between consecutive runs of the same color lie exactly $q$ other runs, of total length $k$. Every bad pair is internal to one run. For each allowed length $L$, its pair count is $\binom L2=mL-C$. Summing gives $m-qC/k$ per site. This coloring certifies equality. At the shared endpoint $k=(m+1)q$, replacing $m$ by $m+1$ gives the same formula.

## Proof at the first departure

Let $k=2q^2+1$ and choose $\beta=1$ and $\alpha=2q-1/2+1/(2q)$. A minimum of $I_k(a)-\alpha a$ is attained at $a=2q$ and equals $-k$. The lemma gives $R_{k,t}\ge\alpha-q$.

Use runs of length $2q$ in cyclic color order. The intervening $q$ runs have total length $2q^2=k-1$, so exactly one pair bridges each gap between successive runs of the same color. Its distance is $k$. Each run contributes $\binom{2q}{2}+1$ pairs, including the bridge to its successor. Dividing by $2q$ proves attainment. Substitution in the extrapolated formula gives the claimed strict difference for $q\ge2$. ∎

## Exact computation beyond the theorem

More generally, let the $q$ intervening runs have total length $s\le k$, with sizes $L$ and $L+1$, and put $u=k-s$. If $u\le L$, the number of pairs across a gap is $u(u+1)/2$. Every bridge is between successive same-color runs. Writing $s=qL+r$, this gives the explicit coloring upper bound

$$
 U(s)=\frac{q\binom L2+rL+q\binom{u+1}{2}}{s}.
$$

The tool proposes a supporting line by using the discrete slopes of the within-run and cross-gap costs. The independent lower-bound test is essential here. For candidates outside the lemma it constructs a function $V$ of the last $k$ binary symbols. If $s'$ is obtained by appending $x\in\{0,1\}$ and dropping the oldest bit, the required inequalities are

$$
 V(s)\le x\,\mathrm{popcount}(s)-\alpha x+\beta(1-x)+V(s').
$$

Around a periodic orbit the values of $V$ cancel. As above, an attaining coloring then proves that the one-color relaxation is exact. Search uses integer-scaled min-plus iteration with an optional stop at zero cost. The certificate stores $V$ as an ordered binary decision diagram with integer edge offsets. The checker independently minimizes the slack for each appended bit, recursively following the old and shifted diagrams together. It covers every binary history. Its check uses neither convergence nor the search iteration bound.

Together the analytic results and the finite certificates prove **$R_{k,t}=a_{k,t}$ for every alphabet size and every $k\le32$**. With two colors, complementing a binary indicator is enough at every radius, as explained in the project README. With five or more colors the interval theorem or the zero bound covers this grid. The remaining three- and four-color cases are regenerated by the survey. At $(t,k)=(3,32)$ there are 58,489 nonterminal nodes in the certificate. They cover $2^{33}$ local inequalities and prove the exact value $208/29$. A witness uses an 87-letter period. [Certificate](examples/unit-radius-32.json) · [Survey and independent small-case checks](unit_audit.py)

## An obstruction to extending the proof

The natural attempt to extend the surgery lemma is to let $V$ minimize over future words consisting of a wait followed by one occupied run. This can fail at an actual binary history. At $(t,k)=(3,15)$, use the valid supporting prices $\alpha=182/28$ and $\beta=47/28$. For the history 000100011000110, oldest bit first, the least incremental cost of any future $0^j1^a$ is $-56/28$. Checking $0\le j\le15$ and $0\le a\le16$ suffices. Longer waits add cost after the history has been cleared, and extending a run beyond this length has positive marginal cost. The two-run future $1\,0^{13}\,1^7$ costs $-61/28$. The complete Bellman certificate gives $a_{15,3}=22/7$.

At radius 21, changing the supporting prices cannot repair this argument. The one-color periods consisting of nine ones and nineteen zeros, or ten ones and nineteen zeros, have 39 and 48 pairs respectively. Their densities $9/28$ and $10/29$ strictly bracket $1/3$. Both meet the supporting line $19E=213M-42n$. Their mixture attains the optimum there, so any other sharp affine lower bound must agree on both contacts and must be this same line. At these prices and history 000010100010000011110 the best single-run continuation costs $-57/19$. The future $1\,0^{18}\,1^9$ costs $-61/19$.

A separate census minimized the number of future occupied runs among all minimum-cost continuations, with stopping allowed. It checked every history at each three-color radius from 3 to 21, using the solver's selected prices. At radius 15, exactly 115 of 32,768 histories require two runs. At radius 21 the count is 3,646 of 2,097,152. Two runs suffice throughout this census. The algorithm iterates the Bellman equation with the run count as a secondary cost and checks the primary fixed point independently.

The subsequent packing and deletion proof shows that two runs suffice for every history at all valid prices. The radius-21 obstruction above proves that two is the sharp universal count. [All-radius proof](TWO_RUNS.md) · [Exact obstruction and continuation checks](unit_audit.py)

## Reproduction

From the chromatic_windows directory run

~~~sh
uv run --no-project python unit_audit.py --survey
uv run --no-project python unit_audit.py --continuations
uv run --no-project python windows.py verify examples/unit-radius-32.json
uv run --no-project python windows.py solve --colors 10 --radius 163 --method unit
~~~

The analytic result is a written proof. Its priority and independent review remain open. The source question is the multicolor constant in Problem 2 of Dębski, Lonc and Rzążewski. A separate recent preprint concerns the binary case. [Source problem](https://arxiv.org/pdf/1711.05091#page=24) · [Binary preprint](https://projectdiderot.com/papers/6a01c68e-4dc8-4e58-bb7f-9c645a38bbac)
