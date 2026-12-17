"""The ternary intersections in cube31:end. Python 3, integer operations only."""

from collections import Counter


def packets(q, epsilon, A):
    """Return (charge3, charge31, sum(w*l), sum(d*l), is_low, description)."""
    D = 125 * 2**q
    b = pow(27 * D, -1, 31)
    if epsilon < 0:
        b -= 31
    # The low entries, including any paired ones, force epsilon*A*D = 1 mod 3.
    assert (epsilon * A * D - 1) % 3 == 0
    yield 49, 64, -56, -8 * D, True, "full low"
    yield 36, 49, -42, 21 * D, False, "full high"
    if q == 5:
        # For the pairs we use Cauchy's inequality rounded up.
        yield 25, 32, -28, -4 * D, True, "paired low"
    yield 221, 288, -252, -36 * D, False, "paired high"
    for u in range(2, q - 1):
        d = 375 * 2**u
        for l in range(-31, 32):
            if (l - b * d) % 31:
                continue
            for w in range(-18, 19):
                if (w - epsilon * A * d) % 9:
                    continue
                if q == 4 and (31 * D * w - d) % 27:
                    continue
                yield w*w, l*l, w*l, d*l, False, (d, l, w)


def check(q, epsilon):
    D = 125 * 2**q
    b = pow(27 * D, -1, 31)
    if epsilon < 0:
        b -= 31
    F = b - 31 * epsilon
    count = Counter()

    def visit(start, kleft, lleft, dot, residue, extras):
        count["visited"] += 1
        if dot == 0 and residue % 27 == 0:
            raise AssertionError((q, epsilon, A, extras))
        # Cauchy on the unselected terms.
        if dot * dot > kleft * lleft:
            return
        for j in range(start, len(options)):
            kcost, lcost, cross, mass, _, label = options[j]
            if kcost <= kleft and lcost <= lleft:
                visit(j, kleft - kcost, lleft - lcost, dot - cross,
                      residue - mass, extras + (label,))

    for A in range(-9, 28):
        if (epsilon * A * D - 1) % 3:
            continue
        if q == 4 and (31 * D * epsilon * A - 1) % 27:
            continue
        count["vacua"] += 1
        options = list(packets(q, epsilon, A))
        # Each possibility has a low term. Select the first such term,
        # then recurse over the remaining multiset in nondecreasing order.
        options.sort(key=lambda packet: not packet[4])
        for i, (kcost, lcost, cross, mass, low, label) in enumerate(options):
            if not low:
                break
            kleft = (27 - A) * (A + 9) - kcost
            lleft = 31**2 - b*b - lcost
            if min(kleft, lleft) >= 0:
                visit(i, kleft, lleft, epsilon * (27 - A) * F - cross,
                      -F - mass, (label,))
    print(q, epsilon, b, count["vacua"], count["visited"], 0)


if __name__ == "__main__":
    print("q epsilon b vacua visited survivors")
    for q in (4, 5):
        for epsilon in (-1, 1):
            check(q, epsilon)

