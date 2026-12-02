# How often must a color repeat nearby?

The all-radius result and its proof are in [Two runs suffice](TWO_RUNS.md). An intermediate finite-word proof extends the formula through radius $2(t-1)^2$ and computes its first strict departure for every $t\ge3$. [Equal-weight follow-up](EQUAL_WEIGHTS.md)

Write a word on an alphabet of at most $t$ colors. Count one bad pair whenever positions of the same color lie at forward distance $1,\ldots,k$. Let $a_{k,t}$ be the infimum of bad pairs per site over periodic words. We prove an exact formula in a range where the radius can grow faster than the alphabet. The proof gives an explicit extremal word.

This is the asymptotic constant in Problem 2 of Dębski, Lonc and Rzążewski. For a finite period we always count offsets in its infinite repetition. Repeating the period until its length exceeds $2k$ gives precisely the usual count of unordered nearby pairs on a circle, after division by the length. Closing a linear word of length at least $k$ introduces at most $k(k+1)/2$ pairs. Conversely, cutting a long prefix of a periodic word changes its mean by a quantity tending to zero. Thus the infimum of periodic means equals the limit of minimum linear counts per site. [Original problem, §4](https://arxiv.org/pdf/1711.05091#page=24)

## The formula

Take integers $t\ge2$, $k\ge1$, and $1\le m\le k$. Put $C=m(m+1)/2$. Suppose

$$
 m(t-1)\le k\le(m+1)(t-1),\qquad
 \sum_{r=2}^{m}\frac{kr}{k+1-r}\le C.
$$

An empty sum is zero. Then

$$
 \boxed{\displaystyle a_{k,t}=m-\frac{(t-1)\binom{m+1}{2}}{k}.}
$$

The parameter $m$ is the number of subsequent occurrences of a given color that we account for at each site. Two immediate cases are

| Radius | Exact minimum per site |
|---|---|
| $t-1\le k\le2(t-1)$ | $1-(t-1)/k$ |
| $2(t-1)\le k\le3(t-1)$ | $2-3(t-1)/k$ |

For the second row, $m=2$ requires $k\ge3$. The shared endpoint $(t,k)=(2,2)$ also follows from the first row. For $k<t$, cycling through $k+1$ distinct colors gives zero.

The criterion has a convenient sufficient form. Subtract $C-1=\sum_{r=2}^{m}r$ from the sum. The excess is $\sum_{r=2}^m r(r-1)/(k+1-r)$, which is at most $m(m+1)(m-1)/(3(k+1-m))$. Consequently it suffices to have

$$
 k\ge m-1+\frac{m(m+1)(m-1)}{3}.
$$

In particular every integer $t-1\le k<(t-1)(\lfloor\sqrt{t-1}\rfloor+1)$ qualifies. Choose $m=\lfloor k/(t-1)\rfloor$, so $k\ge m(t-1)\ge m^3$. The formula therefore covers an entire range of radii of order $t^{3/2}$ as the alphabet grows.

## Lower bound from one color

Fix a period of length $n$. For a color occurring $M>0$ times, list the successive gaps $h_j$, counting the sites of other colors strictly between consecutive occurrences. Their sum is $n-M$. Enlarge the chosen period by repetition so that every used color occurs more than $m$ times and $n>2k$.

From each occurrence, consider its first through $m$-th subsequent occurrences. Its $r$-th successor is at distance

$$
 r+h_j+\cdots+h_{j+r-1}.
$$

Call this pair *missed* if the distance exceeds $k$. We show that the total number of misses for this color, multiplied by $k$, is at most $C(n-M)$.

* A gap containing $h\ge k$ other sites belongs to exactly $r$ blocks of $r$ consecutive gaps. Summing over ranks, it belongs to at most $C$ candidate pairs. Assign a miss that contains any such gap to one of them. Its charge is $k$, so the total assigned to this gap is at most $kC\le Ch$.
* In a miss containing only gaps smaller than $k$, the rank is at least two. The gaps in its block have sum at least $k+1-r$. Thus a charge of $k$ is covered by charging each gap $h$ in that block $kh/(k+1-r)$. A given small gap occurs in at most $r$ blocks of rank $r$. Its total charge is at most $h\sum_{r=2}^m kr/(k+1-r)\le Ch$.

Summing gives the asserted budget. At least $mM- C(n-M)/k$ of the candidate pairs have distance at most $k$. The total $B$ of bad pairs of this color includes each of them once. For an unused color the same lower bound holds directly. Summing over all $t$ colors uses $\sum M=n$ and $\sum(n-M)=(t-1)n$. This proves the lower bound for every periodic word.

## A word attaining the bound

Use the colors $0,1,\ldots,t-1$ in cyclic order for consecutive monochromatic runs. Independently repeat a list of $t-1$ run lengths, each $m$ or $m+1$, whose sum is $k$. Exactly $k-m(t-1)$ entries are long. These two schedules have a common period of $t(t-1)$ runs, or $tk$ letters.

Between the last letter of one run and the first letter of the next run of the same color lie exactly $t-1$ intervening runs. Together they contain $k$ letters. Thus the distance across runs is at least $k+1$. Within a run of length $L\le m+1$, every pair contributes. For either allowed length,

$$
 \binom{L}{2}=mL-\binom{m+1}{2}.
$$

Each repeat of the length schedule contributes $mk-(t-1)C$ bad pairs on $k$ sites. This proves attainment and the formula.

For ten colors and radius 47 we may take $m=5$. In nine consecutive runs choose two sixes and seven fives. There are $2\binom 62+7\binom 52=100$ bad pairs in those 47 sites, all internal to the runs. In a full period the count is 1,000 pairs on 470 sites. The sufficient condition only needs $k\ge44$.

## Where extrapolation fails

For three colors and radius nine, the run lengths four and five give $16/9$. The period 000011112222 gives $7/4$. It allows some collisions across runs and more than compensates within them. Of the nine offsets, only 1, 2, 3 and 9 contribute. Their respective densities are $3/4,1/2,1/4,1/4$.

The lower bound $7/4$ has an independent finite proof. For the indicator of one color, retain its last nine bits in a mask $s$. Appending bit $x$ gives cost $c=x\,\mathrm{popcount}(s)$ and target $s'=(2s+x)\bmod512$. The supplied integer potential satisfies

$$
 12c-60x+13\ \ge\ H(s')-H(s)
$$

on all 1,024 transitions. Summing around a period cancels the potential. Summing over three color indicators gives $12B\ge(60-39)n=21n$. The word above attains the result. [Certificate](examples/three-colors-radius-9.json)

The theorem is a partial answer for the multicolor problem. A bounded search found the original question and a recent unrefereed claim for the binary case. Priority for the multicolor formula remains open. [Dębski, Lonc and Rzążewski](https://arxiv.org/abs/1711.05091) · [Binary preprint](https://projectdiderot.com/papers/6a01c68e-4dc8-4e58-bb7f-9c645a38bbac)
