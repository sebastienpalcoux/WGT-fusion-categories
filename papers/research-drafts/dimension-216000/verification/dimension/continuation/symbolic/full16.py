"""Integer check for cube-common:large, including the cost of the odd orbit."""

from math import isqrt


def least_abs_inverse(x, modulus):
    y = pow(x, -1, modulus)
    return min(y, modulus - y)


def orbit(p, bound):
    return (p - 1) // max(k for k in range(1, bound + 1) if (p - 1) % k == 0)


def cost(d, l):
    return l * (L * l - d)


def check(p):
    b = pow(L, -1, p)
    budget = L * b * (p - b) + b
    odd_cost = orbit(p, 9) * cost(3375, least_abs_inverse(64, p))
    if odd_cost > budget:
        return
    odd_fit.append(p)
    if p < 67:
        pair_cost = 2 * orbit(p, 4) * cost(864, least_abs_inverse(250, p))
        if pair_cost + odd_cost <= budget:
            pair_fit.append(p)
    full_cost = orbit(p, 9) * cost(1728, least_abs_inverse(125, p))
    if full_cost + odd_cost > budget:
        return
    two_fit.append(p)
    print("remaining p, odd orbit size, floor of residual / L",
          p, orbit(p, 9), (budget - odd_cost - full_cost)//L)


L = 216000
odd_fit, pair_fit, two_fit = [], [], []
for p in range(37, 548):
    if all(p % i for i in range(2, isqrt(p)+1)):
        check(p)
print("odd only", odd_fit)
print("odd and paired", pair_fit)
print("odd and full", two_fit)
assert not pair_fit and two_fit == [73]

