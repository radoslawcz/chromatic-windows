# Two runs suffice

## An exact formula for nearby equal pairs

Fix a radius k ≥ 1 and an alphabet of t ≥ 2 colors. An equal pair consists of two sites carrying the same color at distance from 1 to k. Let a<sub>k,t</sub> be the limiting minimum number of equal pairs per site in a long word. Dębski, Lonc and Rzążewski ask for an estimate of this constant in Problem 2 of *Sequences of radius k for complete bipartite graphs*. The following argument gives a finite exact formula. [Original problem, §4](https://arxiv.org/pdf/1711.05091#page=24)

**Theorem 1.** Put q = t − 1, C(a) = a(a − 1)/2 and T(u) = u(u + 1)/2 for nonnegative integers. If k < q, the answer is zero. Otherwise take integers q ≤ s ≤ k and write s = qm + r with 0 ≤ r < q. Then

> F(s) = q [ C(m) + T(k − s) ] + rm
>
> a<sub>k,t</sub> = min<sub>q ≤ s ≤ k</sub> F(s)/s.

An optimal period uses t colors in cyclic order. Its run lengths repeat every q runs, with r runs of length m + 1 and q − r of length m, using a minimizing s. A period of length ts suffices. For example, with three colors at radius nine, s = 8 gives runs of length four. In 000011112222 every run contributes six internal pairs and one pair across the eight intervening sites. The mean is 7/4.

**Theorem 2.** Consider a binary history of k sites and a finite continuation, with immediate stopping allowed. Let E count pairs of ones at distance at most k whose later site belongs to the continuation. Let M and H be the numbers of ones and zeros appended. Call real prices α, β valid if J = E − αM + βH is nonnegative per period on every periodically extended binary word. For every history and every valid price pair, a minimum-cost continuation exists with at most two runs of ones and length at most 2k + 1.

The proof first characterizes valid prices by the cost of a single run and gap. This reduces the many-color lower bound to two one-variable convex functions. The rotating coloring attains their common bound.

<!-- page -->

## Packing and deleting two blocks

Set L = k + 1. Call a pair of integers (a,g) admissible if 1 ≤ a ≤ L, g ≥ 0 and a + g ≥ L. Write u = max(k − g, 0). In the periodic repetition of g zeros followed by a ones, the pair count per period is C(a) + T(u). Every two ones in a run interact. Across its preceding gap there are u + (u − 1) + ⋯ + 1 pairs, because u ≤ a − 1. A pair cannot skip a whole intervening run and both adjacent gaps since a + g ≥ L. This counting convention also covers g = 0 by treating each copy as a designated block.

**Price test.** A price pair is valid precisely when β ≥ 0 and every admissible pair satisfies

> C(a) − αa + βg + T(max(k − g, 0)) ≥ 0.      (1)

Necessity follows from the all-zero period and the periods just counted. To prove sufficiency and Theorem 2 together, assume (1) and β ≥ 0. Take the last two full blocks of length L in any continuation of length at least 2L. Number the sites within each block from 1 to L. Keep fixed everything before them and fix the numbers of ones in the left and right blocks, denoted by b and a.

**Pack the right block.** Each site sees a nonincreasing number of ones from before its block as it moves right. The number of internal pairs is fixed at C(a). Thus we may put its ones at the last a sites at no increase in cost. If a = 0, erase the final L zeros. If a > 0 and b = 0, erase both blocks. The latter deletion costs exactly the left side of (1) with g = 2L − a, since the right run has no incoming pairs.

**Pack the left block.** Suppose a,b > 0 and let j = L − a + 1 be the first right-hand one. For a left site i, let P(i) count visible ones strictly before the left block. Its external pair cost is

> P(i) + max(i − j, 0).

Indeed a right site at index d is visible exactly when d < i. Each step to the right makes P fall by zero or one. The external cost is therefore nonincreasing up to j and nondecreasing from j. The b cheapest sites can be chosen as an interval [v,h] containing j. Starting at j, repeatedly take the cheaper of the two available neighbors. The internal count C(b) is unchanged.

**Delete the suffix.** After h the word is g zeros followed by a ones, with g = k + j − h. Put u = h − j. Then u ≤ min(a,b) − 1 and a + g ≥ L. The last u left sites see 1 through u right ones. Nothing before the left block reaches the right block. Deleting the suffix removes precisely the cost in (1). The shorter continuation therefore costs at most the original.

<!-- page -->

## From a binary history to a lower bound for all colors

Repeat the deletion while the future has at least 2L sites. With at most L remaining sites all pairs inside the future interact, so its ones can be packed to the right. With between L + 1 and 2L − 1 sites, keep the full right block and regard the first sites as a suffix of a virtual left block of length L. Only those first sites can move. Pack right as before. If the right block has ones, the same external cost on the movable left interval is minimized at j clamped to that interval. Here P counts visible fixed ones preceding the movable sites, including any history in the virtual block. Its successive differences remain zero or minus one. Pack left contiguously around the minimum. If the right block is empty, discard it and pack the rest. The result has at most two runs and length at most 2k + 1.

Every finite future is thus dominated by a member of a finite set. This proves attainment and the claimed horizon. To finish the sufficiency of (1), start from k zeros and append N copies of any period. The cost is bounded below independently of N by the minimum on the finite set. Its difference from N times the periodic cost is at most T(k), the number of pairs cut at the initial boundary. Division by N and passage to the limit prove validity.

**Lower bound for Theorem 1.** For k < q, cyclically repeating k + 1 distinct colors gives zero. Assume k ≥ q. Extend the integer functions C(a) and G(g) = T(max(k − g, 0)) by linear interpolation on the nonnegative reals. Both are convex. For real s > 0 set

> B(s) = q C(s/q) + q G(s).

On [q,k] this function is affine between successive integers and B(s) = F(s) at the integers. The ratio of an affine function to s is monotone or constant on each such interval. For s ≤ q, C(s/q) vanishes and G is nonnegative and nonincreasing. For s ≥ k, G vanishes and C(x)/x is nondecreasing by convexity and C(0) = 0. Consequently z = min F(s)/s is the global minimum of B(s)/s on s > 0, attained at an integer s in [q,k].

At this minimizing s the left and right slopes of B bracket z, since B(y) − zy has its minimum there. The slopes of B are the sums of those of C at s/q and q times those of G at s. We may thus choose supporting slopes α for C and −β for G with α − qβ = z. Since G is nonincreasing, β ≥ 0. Adding the two supporting-line inequalities gives, for all a,g ≥ 0,

> C(a) + G(g) ≥ αa − βg.

The constant term vanishes by B(s) = zs. This proves (1), hence the prices are valid. A binary indicator of density p and energy e per site obeys e ≥ αp − β(1 − p). Sum this bound over the t color indicators of any periodic coloring. Their densities sum to one and their energies sum to its equal-pair mean, giving a lower bound of α − qβ = z. The same calculation covers every mixture of binary periods with mean density 1/t after multiplying its mean energy by t.

<!-- page -->

## Attainment, sharpness and reproduction

**A matching coloring.** Cycle through the t colors, with the run lengths repeating a q-term list as in Theorem 1. Every q consecutive runs total s. Hence consecutive runs of any one color have exactly s intervening sites. The length and color schedules repeat jointly after tq runs and ts sites. Internal pairs contribute t[qC(m) + rm] per joint period. Indeed every run length is at most k + 1, and each length entry occurs t times.

Assign each same-color pair with endpoints in different runs to the first gap of its color following its earlier endpoint's run. For each gap the number of possible pairs with endpoints on opposite sides within distance k is at most T(k − s), even allowing both endpoints to be anywhere outside the gap. This follows by summing the k − s, k − s − 1, … available choices on the far side. In the infinite repetition the assignment commutes with a shift by the joint period. There are tq gaps per joint period, one after each run. Thus its mean is at most F(s)/s. Choosing a minimizer attains the lower bound. Choosing a color uniformly from this word attains the binary mixture bound as well.

Closing a linear word of length at least k adds at most T(k) forward-offset pairs. Conversely the prefixes of the optimal periodic coloring approach its periodic mean. The periodic and limiting linear optima therefore agree.

**Two runs can be necessary.** With k = 21 and t = 3, the sharp prices are α = 9 and β = 42/19. Periods of nine ones or ten ones followed by nineteen zeros have respectively 39 and 48 pairs. Their densities bracket 1/3 and both attain the bound. Any sharp supporting line there must pass through both points, which fixes the prices. For history 000010100010000011110 (oldest first), the best single-run cost is −57/19. One one, eighteen zeros and nine ones give the unrestricted optimum −61/19. For the single-run check one can enumerate waits 0 through k and lengths 0 through k + 1. Extra waiting costs β per site after the history clears, and each additional one in a longer run costs k − α > 0.

**Reproduction.** The accompanying standard-library solver constructs the extremal word and uses integer arithmetic to check its score and its lower-bound prices. The first implementation located the minimizing s using O(log k) integer comparisons and the nondecreasing successive differences of F. The addendum derives the square-root rule now used by the solver. Finding an optimum from a fixed history takes O(k³) arithmetic operations and O(k) space by enumerating the horizon and right-run size and growing the cheapest left interval. The local rearrangement has also been checked on 149,792 full patterns through radius five. Unrestricted Bellman iteration agrees on 4,508 tested history/price optima.

**Prior work and status.** The two-color specialization gives the equal alternating blocks studied by Dębski, Lonc and Rzążewski. A November 2026 preprint also claims that binary result. The multicolor proof above is a research manuscript awaiting independent mathematical review and a wider priority check. [Original paper](https://arxiv.org/abs/1711.05091) · [Binary preprint](https://projectdiderot.com/papers/6a01c68e-4dc8-4e58-bb7f-9c645a38bbac)

## The optimal gap from one square root

Write T(x) = x(x + 1)/2, also for real x. Assume k ≥ q = t − 1. The smallest minimizing gap s in Theorem 1 is the first integer in [q,k] satisfying

> T(s) + T(⌊s/q⌋) ≥ T(k).

To see this, write m = ⌊s/q⌋. Increasing s by one adds m internal pairs and removes q(k − s) from the gap term of F. For q ≤ s < k, subtraction gives

> s[F(s + 1) − F(s)] − F(s) = q [ T(s) + T(m) − T(k) ].

The sign on the left determines whether F(s + 1)/(s + 1) rises or falls. The right side strictly increases, and the threshold holds at k. Equality before k gives two adjacent minimizers. For a geometric interpretation, the threshold is exactly (2s + 1)² + (2m + 1)² ≥ (2k + 1)² + 1.

**One integer square root.** Drop the floor and let x be the positive solution of T(x) + T(x/q) = T(k). Equivalently, A x² + B x = D, where A = q² + 1, B = q(q + 1) and D = q²k(k + 1). The integer part of x is obtained by taking the integer square root of B² + 4AD, subtracting B, then dividing by 2A and rounding down. Set c = max(q, ⌈x⌉). No smaller admissible gap can cross the threshold. If c fails, c + 1 succeeds. Indeed the rounding loss T(c/q) − T(⌊c/q⌋) is at most ⌊c/q⌋ + 1, while T(c + 1) − T(c) = c + 1. The computation uses one integer square root and a bounded number of other integer operations to locate the gap. Bit costs grow with the size of the inputs.

**A succinct witness and its check.** Encoding the colors, radius, gap, rational score and supporting prices determines a complete periodic word. Cycle through the colors and repeat r long runs followed by q − r short runs in the length schedule. For a zero optimum with t > k, use k + 1 distinct colors in singleton runs. At a minimizing gap, u = k − s satisfies T(m) ≥ T(k) − T(s) = su + T(u), so u ≤ m. Each same-color gap then contributes exactly T(u) bridges between its adjacent runs. A pair skipping an intervening run spans at least two gaps and that run, hence exceeds k = s + u. The verifier counts the internal and bridging pairs by arithmetic.

For the lower bound the verifier receives integers p,b,d with d > 0 representing α = (p − b)/d and β = b/d ≥ 0. Over 1 ≤ a ≤ k + 1 the minimum of dC(a) − (p − b)a is attained at ⌊α⌋ + 1 clamped to this interval. Over 0 ≤ g ≤ k the minimum of dT(k − g) + bg is attained when k − g is ⌊β⌋ clamped to [0,k]. Both facts follow from successive differences. Larger gaps have cost bg and cannot improve the minimum. A nonnegative sum of the two minima implies (1). The verifier checks that the resulting many-color lower bound (p − tb)/d matches the encoded word's mean. It needs neither the root calculation nor an expanded period. [Checker](checker.py) · [Googol-radius example](examples/three-colors-googol.json)

**The limiting frequency.** For fixed t the root formula gives s/k → q/√(q² + 1). Writing r = s − qm, the exact identity

> F(s)/s = (q + 1/q)s/2 + qk(k + 1)/(2s) − qk − (q + 1)/2 + r(q − r)/(2qs)

follows by expanding the internal and gap terms. Dividing by k and substituting the limit proves that a<sub>k,t</sub>/k tends to √(q² + 1) − q. This is the asymptotic fraction of the k forward neighbors that match a site's color, averaged over sites in an optimal coloring. For three colors it equals √5 − 2, compared with 1/3 for the repeated cycle 012.
