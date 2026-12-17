"""A six-prime consequence of powers78."""
from powers78 import coefficients, small, large


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    least = large(5, 1001)
    assert least > 2**79
    assert not small(5, 1001, 9)
    print("Sparse exponent at least nine", least, [])
    assert (2**119 * 5**7 * 143)**5 < 7**5 * 3**500
    left = []
    for g in (3, 5, 7):
        count = 0
        u = 5**g
        for a in range(2, 120):
            v = 2**a * 1001
            for b in range(2, 500):
                if 3**b*7**5 >= (2**a*u*143)**5:
                    break
                for sign in (-1, 1):
                    m = sign * v * 3**b
                    if any((m*u//q - 1) % q for q in (7, 11, 13)):
                        continue
                    count += 1
                    c = pow(m, -1, u)
                    if c in coefficients(5, g-2):
                        left.append((a, b, g, c))
        print("Sparse exponent", g, "after packet test", count)
    print("Remaining", left)
    assert left == [(65, 55, 3, 1), (89, 37, 3, 4)]


if __name__ == "__main__":
    verify()
