import math
from fractions import Fraction


def determinant(matrix):
    a = [list(row) for row in matrix]
    last, sign = 1, 1
    for k in range(len(a) - 1):
        pivot = next((j for j in range(k, len(a)) if a[j][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[pivot], a[k] = a[k], a[pivot]
            sign *= -1
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                num = a[k][k] * a[i][j] - a[i][k] * a[k][j]
                a[i][j], rem = divmod(num, last)
                assert rem == 0
            a[i][k] = 0
        last = a[k][k]
    return sign * a[-1][-1]

def inverse_columns(matrix):
    n = len(matrix)
    aug = [[Fraction(x) for x in row] + [Fraction(i == j) for j in range(n)]
           for i, row in enumerate(matrix)]
    for k in range(n):
        p = next(i for i in range(k, n) if aug[i][k])
        aug[k], aug[p] = aug[p], aug[k]
        aug[k] = [x / aug[k][k] for x in aug[k]]
        for i in range(n):
            if i != k and aug[i][k]:
                mult = aug[i][k]
                aug[i] = [x - mult * y for x, y in zip(aug[i], aug[k])]
    inverse = [row[n:] for row in aug]
    den = [math.lcm(*(row[j].denominator for row in inverse)) for j in range(n)]
    nums = [[int(x * d) for x, d in zip(row, den)] for row in inverse]
    for i, row in enumerate(matrix):
        for j in range(n):
            assert sum(x * v[j] for x, v in zip(row, nums)) == (den[j] if i == j else 0)
    return den, nums

def determinant_mod_prime(matrix, p):
    a = [[x % p for x in row] for row in matrix]
    det = 1
    for j in range(len(a)):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            a[pivot], a[j] = a[j], a[pivot]
            det = -det
        det = det * a[j][j] % p
        inverse_pivot = pow(a[j][j], -1, p)
        for i in range(j+1, len(a)):
            scale = a[i][j] * inverse_pivot % p
            for k in range(j+1, len(a)):
                a[i][k] = (a[i][k] - scale * a[j][k]) % p
    return det % p

def verified_determinant(matrix):
    value = determinant(matrix)
    n = len(matrix)
    primes = (1_000_000_007, 1_000_000_009)
    # Both the integer result and the true sign-matrix determinant lie inside
    # the Hadamard bound. The residue pair identifies a unique integer there.
    assert value**2 <= n**n and math.prod(primes)**2 > 4 * n**n
    for prime in primes:
        assert value % prime == determinant_mod_prime(matrix, prime)
    return abs(value)
