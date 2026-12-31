"""Rational ring witnesses. Root disks use Gaussian integers and Rouche's theorem."""

from fractions import Fraction as Q

SCALE = 10**12
RADIUS = 10  # in units of 1 / SCALE
QUARTER = (
    25000,
    24970,
    24880,
    24729,
    24520,
    24251,
    23924,
    23539,
    23097,
    22600,
    22048,
    21443,
    20787,
    20080,
    19325,
    18524,
    17678,
    16789,
    15860,
    14892,
    13889,
    12853,
    11785,
    10689,
    9567,
    8422,
    7257,
    6075,
    4877,
    3668,
    2450,
    1227,
    0,
)
PROFILE = QUARTER[:-1] + tuple(-j for j in reversed(QUARTER[1:]))
SPEED128 = tuple(100000 + j for j in PROFILE + tuple(-j for j in PROFILE))
SLOW32 = (150,) + (1,) * 31
WEAK = (2436286805, 1234400045)
SPECTRUM32 = (
    (0, 0),
    (91973301837, 99583887626),
    (160329954294, 247004371267),
    (256765017763, 376129183579),
    (382972941305, 487385595020),
    (535522468912, 577924119301),
    (709128538482, 644915095471),
    (897411472924, 686163505832),
    (1093302025607, 700346532795),
    (1289369541447, 687124369031),
    (1478129380658, 647179473535),
    (1652338563429, 582201433750),
    (1805275674137, 494824285407),
    (1930998123406, 388519792980),
    (2024571848388, 267449601257),
    (2082274204347, 136282948641),
    (2101773886127, 0),
)


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def advance(current, previous, a, b, c, d):
    # Update two consecutive continuants by (a+ib+c*u)*current - d*previous.
    out = [(0, 0)] * (len(current) + 1)
    for j, (x, y) in enumerate(current):
        top, bot = out[j]
        out[j] = top + a * x - b * y, bot + a * y + b * x
        out[j + 1] = c * x, c * y
    for j, (x, y) in enumerate(previous):
        top, bot = out[j]
        out[j] = top - d * x, bot - d * y
    return out


def disk(center, speed, forward, reverse, base):
    # Rates are forward/(base*speed[j]), reverse/(base*speed[j]).
    # The independent variable is z=(center + RADIUS*u)/SCALE.
    x, y = center
    below = forward * SCALE
    left = reverse * SCALE
    mat = [[[(1, 0)], [(0, 0)]], [[(0, 0)], [(1, 0)]]]
    for s in speed:
        a, b = below + left - base * s * x, -base * s * y
        c = -base * s * RADIUS
        mat = [
            [advance(col, prev, a, b, c, left) for col, prev in zip(*mat)],
            [[(below * re, below * im) for re, im in col] for col in mat[0]],
        ]
    trace = mat[0][0]
    for j, (re, im) in enumerate(mat[1][1]):
        tx, ty = trace[j]
        trace[j] = tx + re, ty + im
    tx, ty = trace[0]
    trace[0] = tx - below ** len(speed) - left ** len(speed), ty
    linear = max(map(abs, trace[1]))
    rest = sum(abs(x) + abs(y) for j, (x, y) in enumerate(trace) if j != 1)
    require(rest < linear, "Rouche disk")
    return Q(rest, linear)


def log_bounds(a, b):
    # log(a/b) = 2 atanh((a-b)/(a+b)), a>b>0.
    u = Q(a - b, a + b)
    lo = sum(2 * u**k / k for k in range(1, 80, 2))
    return lo, lo + 2 * u**81 / (81 * (1 - u**2))


def cost_interval(center, sigma):
    x, y = center
    r = RADIUS
    return (
        Q((y - r) ** 2, SCALE * (x + r)) / sigma[1],
        Q((y + r) ** 2, SCALE * (x - r)) / sigma[0],
    )


def main():
    require(len(SPEED128) == 128 and sum(SPEED128) == 128 * 100000, "profile")
    require(min(SPEED128) > 0 and max(SPEED128) == 125000, "range")
    # 81,79 divided by 80*s_j, where s_j = SPEED128[j]/10^5.
    ratio = disk(WEAK, SPEED128, 8100000, 7900000, 80)
    require(WEAK[1] + RADIUS < WEAK[0] - RADIUS, "subthreshold")
    # Four smallest eigenvalues of the symmetric part after a similarity.
    # Ky Fan and max(s)=5/4, with 4 sin^2(pi*j/128) for j=0,1,-1,2.
    low = Q(3141, 1000 * 128)
    sn1, sn2 = low - low**3 / 6, 2 * low - (2 * low) ** 3 / 6
    ky_fan = (8 * sn1**2 + 4 * sn2**2) * Q(4, 5)
    require(ky_fan > 3 * Q(WEAK[0] + RADIUS, SCALE), "leadership")
    sigma = tuple(x / 40 for x in log_bounds(81, 79))
    lo, hi = cost_interval(WEAK, sigma)
    require(Q("1.000646") < lo < hi < Q("1.000647"), "weak-mode cost")
    print("128 states: (omega^2/gamma)/sigma in (1.000646, 1.000647)")
    print("   Rouche ratio", float(ratio), "Ky Fan lower bound", float(ky_fan))

    ratios = [disk(z, SLOW32, 8, 1, 8) for z in SPECTRUM32]
    centers = list(SPECTRUM32) + [(x, -y) for x, y in SPECTRUM32 if y]
    require(len(centers) == 32, "degree count")
    for j, (x, y) in enumerate(centers):
        for X, Y in centers[:j]:
            require(max(abs(x - X), abs(y - Y)) > 2 * RADIUS, "disjoint disks")
    for (x, _), (X, _) in zip(SPECTRUM32, SPECTRUM32[1:]):
        require(X - x > 2 * RADIUS, "ordering")
    sigma = tuple(Q(28, 181) * x for x in log_bounds(8, 1))
    for j, a, b in [(1, "0.33518", "0.33520"), (4, "1.92819", "1.92820")]:
        x, y = SPECTRUM32[j]
        require(y - x > 2 * RADIUS, "oscillatory ratio")
        lo, hi = cost_interval((x, y), sigma)
        require(Q(a) < lo < hi < Q(b), "slow-site cost")
        print(f"32 states, pair {j}: (omega^2/gamma)/sigma in ({a}, {b})")
    print("   Full spectrum, worst Rouche ratio", float(max(ratios)))


if __name__ == "__main__":
    main()
