"""Exact positivity of the short-collision test at level nine, 14<=N<=36."""
from collections import defaultdict
from fractions import Fraction
import numpy as np
from higher_moments import harmonic_indices, refinements, weight, evaluate


def gram_tables():
    k = 9
    indices = harmonic_indices(k)
    rows = defaultdict(list)
    max_mu = 0
    for j,q in enumerate(indices):
        for p,(mu,_) in refinements(q).items():
            rows[p].append((j,mu))
            max_mu = max(max_mu,abs(mu))
    # Bounds every partial signed dot product in the machine-integer tables.
    assert 2*k*len(rows)*max_mu**2 < 2**63-1
    d = len(indices)
    tables = np.zeros((k+1,2,d,d),dtype=np.int64)
    for p, entries in rows.items():
        ids, coeffs = zip(*entries)
        outer = np.outer(coeffs,coeffs)
        short = sum(p[i] == p[(i+t)%k] for i in range(k) for t in (2,3))
        selected = np.ix_(ids,ids)
        tables[max(p)+1,0][selected] += outer
        tables[max(p)+1,1][selected] += short*outer
    return tables


def collision_bound(N):
    """Trace bounds for distances two and three. All quantities are rational."""
    pair_space = N*N-3*N+1
    pair_diagonal = Fraction(pair_space,N*(N-1))
    degree3 = (N-1)**3 - 2*N*(N-1)
    degree4 = (N-1)**4 - 3*N*(N-1)**2
    three = N*(N-1)*pair_diagonal*Fraction(N-1,N)/degree3
    four = N*(N-1)*(N-2)*pair_diagonal**2/degree4
    return 9*(three+four)


def positive_lower_bound(matrix):
    """Schur complements rounded down in the positive-semidefinite order.

    Ceil each entry removed from the trailing block. The entrywise error
    is symmetric, with absolute entries below one. Adding its size times
    the identity makes that error positive semidefinite by row dominance.
    Thus every next integer block is a lower bound for the Schur complement.
    """
    a = matrix.copy()*2**24
    while len(a) > 1:
        pivot = a[0,0]
        if pivot <= 0:
            return False
        c = a[1:,0]
        m = len(c)
        decrement = (np.outer(c,c)+pivot-1)//pivot
        a = a[1:,1:] - decrement
        a[np.diag_indices(m)] -= m
    return a[0,0] > 0


def verify():
    tables = gram_tables().astype(object)
    for N in range(14,37):
        norm, collisions = sum(evaluate(weight(9,r),N-9)*tables[r] for r in range(2,10))
        b = collision_bound(N)
        h = b.denominator*collisions - b.numerator*norm
        assert positive_lower_bound(h), N
        print(f'N={N}: all 307 pivots positive',flush=True)
    print('PASS. Full level-nine collision test for 14 through 36.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    verify()
