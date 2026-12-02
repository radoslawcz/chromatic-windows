"""Sharp periodic words and affine lower bounds for uniform distance weights."""
from fractions import Fraction
from math import isqrt, lcm


def run_candidate(colors, radius):
    """Return (value, gap, slope, hole, scale) when radius >= colors-1."""
    other = colors - 1
    if radius < other:
        return None

    # First s with T(s) + T(floor(s/q)) >= T(k), where T(n)=n(n+1)/2.
    # Removing the floor gives a quadratic. Rounding its root up leaves at
    # most one further step: T(s+1)-T(s) covers the entire rounding loss.
    quadratic = other*other + 1
    linear = other*(other + 1)
    target = other*other*radius*(radius+1)
    root_floor = (isqrt(linear*linear + 4*quadratic*target)-linear)//(2*quadratic)
    gap = root_floor
    if gap*(quadratic*gap+linear) < target:
        gap += 1
    gap = max(other, gap)
    length = gap//other
    if gap*(gap+1) + length*(length+1) < radius*(radius+1):
        gap += 1
    length, longer = divmod(gap, other)
    overlap = radius-gap
    numerator = other*(length*(length-1) + overlap*(overlap+1))//2 + longer*length
    value = Fraction(numerator, gap)
    # Choose slopes of the within-run and cross-gap costs whose sum over
    # colors is exactly the value. At a tie either supporting price works.
    low = max(Fraction(length - (longer == 0)), value + other*overlap)
    high = min(Fraction(length), value + other*(overlap+1))
    if low > high:
        raise ArithmeticError("no supporting prices at the minimizing gap")
    alpha = min(high, value+other) if low <= value+other else (low+high)/2
    beta = (alpha-value)/other
    scale = lcm(alpha.denominator, beta.denominator)
    return value, gap, int((alpha+beta)*scale), int(beta*scale), scale


def compact_certificate(colors, radius):
    """Encode the cyclic run schedule by its constant intervening gap."""
    if type(colors) is not int or colors < 2 or type(radius) is not int or radius < 1:
        raise ValueError("need at least two colors and a positive integer radius")
    if colors > radius:
        value, gap, proof = 0, radius, {"kind": "nonnegative"}
    else:
        value, gap, p, b, d = run_candidate(colors, radius)
        proof = dict(kind="two-block", slope=p, hole=b, scale=d)
    return dict(format="chromatic-windows-compact-v1", colors=colors, radius=radius,
                gap=gap, mean=str(value), proof=proof)
