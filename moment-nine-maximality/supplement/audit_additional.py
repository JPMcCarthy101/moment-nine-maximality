"""Additional exact checks, independently phrased where they test conventions.

This supplements, rather than replaces, the reconstruction in check_all.py.
It uses no floating-point arithmetic and no network access.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial, isqrt
from pathlib import Path
import json

import numpy as np


def set_partitions(n):
    words = [()]
    for _ in range(n):
        words = [w + (a,) for w in words for a in range(2 + max(w, default=-1))]
    return words


def relabel(w):
    labels = []
    result = []
    for a in w:
        if a not in labels:
            labels.append(a)
        result.append(labels.index(a))
    return tuple(result)


def admissible_indices(n):
    return [p for p in set_partitions(n)
            if all(p[i] != p[(i+1) % n] for i in range(n))
            and all(p.count(a) > 1 for a in set(p))]


def lattice_mu(p, q):
    image = []
    for a in range(1 + max(p)):
        targets = {q[i] for i, t in enumerate(p) if t == a}
        if len(targets) != 1:
            return 0
        image.append(targets.pop())
    answer = 1
    for a in set(q):
        c = image.count(a)
        answer *= (-1)**(c-1) * factorial(c-1)
    return answer


def rational_bound(N, k):
    g = Q(N*N-3*N+1, N*(N-1))
    l3 = (N-1)**3 - 2*N*(N-1)
    l4 = (N-1)**4 - 3*N*(N-1)**2
    a = Q(N*(N-1), l3)*g*Q(N-1, N)
    b = Q(N*(N-1)*(N-2), l4)*g*g
    return ((k*(k-4)+2*k*a)/(2*N-k-2), k*a, k*b)


def check_counting():
    k = 9
    proper_count = 0
    for p in set_partitions(k):
        if any(p[i] == p[(i+1) % k] for i in range(k)):
            continue
        proper_count += 1
        S = sum(p.count(a) == 1 for a in p)
        Z = sum(p[i] == p[(i+t) % k] for i in range(k) for t in (2, 3))
        assert 2 <= 2*S + Z
    assert proper_count == 3425
    print(f'Counting inequalities: all {proper_count} proper equality patterns at k={k}', flush=True)
    S, Z2, Z3 = rational_bound(37, 9)
    assert S + (Z2+Z3)/2 == Q(377025535931, 388851974784) < 1
    assert (Q(45)+Q(18,33))/65 + (Q(9,33)+Q(9,31))/2 == Q(21771,22165) < 1


def interval_add(a, b):
    return (a[0]+b[0], a[1]+b[1])


def interval_neg(a):
    return (-a[1], -a[0])


def interval_mul(a, b):
    products = [x*y for x in a for y in b]
    return (min(products), max(products))


def check_root_enclosures():
    from nine_characters import root_powers, real_basis, SCALE
    D = SCALE
    approx = root_powers()
    c, _ = approx[1]
    f = lambda t: 8*t**3 - 6*t*D*D + D**3
    assert f(c) < 0 < f(c+1)
    # f is strictly increasing on [3/4,4/5]. These are rational boxes
    # containing the actual cosine and the positive sine.
    C = (Q(c,D), Q(c+1,D))
    S = (Q(isqrt(D*D-(c+1)**2),D), Q(isqrt(D*D-c*c)+1,D))
    boxes = []
    A, B = (Q(1),Q(1)), (Q(0),Q(0))
    for a,b in approx:
        boxes.append((A,B))
        error = max(abs(D*x-a) for x in A) + max(abs(D*y-b) for y in B)
        assert error < 128  # L1 dominates the complex modulus.
        A, B = (interval_add(interval_mul(A,C), interval_neg(interval_mul(B,S))),
                interval_add(interval_mul(A,S), interval_mul(B,C)))
    # Reconstruct the basis symbolically modulo Phi_9 = z^6+z^3+1.
    h = admissible_indices(9)
    ids = {p:i for i,p in enumerate(h)}
    rev = [ids[relabel(p[::-1])] for p in h]
    perm = [ids[relabel(p[1:]+p[:1])] for p in h]
    powers = []
    z = [1,0,0,0,0,0]
    for _ in range(9):
        powers.append(tuple(z))
        tail = z[-1]
        z = [0]+z[:-1]
        z[0] -= tail
        z[3] -= tail
    assert z == [1,0,0,0,0,0]
    root = next(t for t in range(2,1009) if pow(t,9,1009)==1 and pow(t,3,1009)!=1)
    from partition_forms import field_rank_mod
    for j in range(5):
        unused = set(h)
        cols = []
        while unused:
            p = min(unused)
            orbit = []
            while p not in orbit:
                orbit.append(p)
                p = relabel(p[1:]+p[:1])
            unused -= set(orbit)
            reverse = {relabel(p[::-1]) for p in orbit}
            if len(orbit)*j % 9:
                continue
            # Match the documented orbit order, not a numerically chosen basis.
            if reverse != set(orbit) and not reverse <= unused:
                continue
            unused -= reverse
            c = [0]*len(h)
            jc = [0]*len(h)
            for a,p in enumerate(orbit):
                c[ids[p]] = pow(root,a*j % 9,1009)
                jc[rev[ids[p]]] = pow(root,-a*j % 9,1009)
            cols.append([(a+b) % 1009 for a,b in zip(c,jc)])
            if reverse != set(orbit):
                # Multiplication by i is harmless for rank; in F_1009 take
                # a square root of -1, compatible with the real-basis formula.
                ii = next(t for t in range(1009) if t*t % 1009 == 1008)
                cols.append([ii*(a-b) % 1009 for a,b in zip(c,jc)])
        expected = [37,33,33,36,33][j]
        matrix = np.array(cols,dtype=object).T
        assert matrix.shape == (307,expected)
        assert field_rank_mod(matrix) == expected
        assert not np.any((matrix[perm]-pow(root,j,1009)*matrix) % 1009)
        x,y = real_basis(j)
        assert x.shape == y.shape == matrix.shape
        # J-real is exact even for the integer approximation.
        assert np.array_equal(x[rev],x) and np.array_equal(y[rev],-y)
    print('Ninth roots: rational interval propagation and all five basis dimensions passed', flush=True)


def check_literal_endpoints():
    from endpoint_forms import crossing_tests, endpoint_matrix
    from sector_tests import single_endpoint_data
    records = json.loads(Path(__file__).with_name('remaining_six.json').read_text())
    yr = list(map(int, records['1']['vectors'][0][1]))
    yi = list(map(int, records['1']['vectors'][1][2]))
    h = admissible_indices(9)
    assert len(yr) == len(yi) == len(h)
    from higher_moments import harmonic_indices
    assert h == harmonic_indices(9)

    for N in (6,7,8):
        @cache
        def val(p):
            if any(p[i] == p[(i+1)%9] for i in range(9)):
                return (0,0)
            a = b = 0
            for q,r,s in zip(h,yr,yi):
                m = lattice_mu(p,q)
                a += m*r
                b += m*s
            mult = factorial(N-1-max(p))
            return a*mult, b*mult

        def literal(p, two):
            left = p[:5]
            right = ((p[0],p[7],p[6],p[5],p[4]) if two
                     else (p[0],p[8],p[7],p[6],p[5]))
            real = imag = 0
            for I in product(range(N), repeat=4):
                a,b = val(relabel(left+I))
                c,d = val(relabel(right+I))
                real += a*c+b*d
                imag += a*d-b*c
            return real,imag

        patterns, tests = crossing_tests(N)
        w = [0]*len(tests)
        w[0] = 1
        coeff = tests[0]
        real = imag = 0
        for p,t in zip(patterns,coeff):
            if t:
                a,b = literal(p,True)
                real += int(t)*a
                imag += int(t)*b
        M = endpoint_matrix(N,w)
        r,s = np.array(yr,dtype=object),np.array(yi,dtype=object)
        assert (real,imag) == (r@M@r+s@M@s,r@M@s-s@M@r)
        print(f'Two-endpoint literal check at N={N}: {real}, {imag}',flush=True)
        if N == 6:
            indices, sparse, mobius, missing, groups, bounds = single_endpoint_data()
            assert not np.any(missing@r) and not np.any(missing@s)
            from endpoint_forms import input_rows
            patterns9 = list(input_rows(6))
            for pos in (0,len(groups)//2,len(groups)-1):
                real = imag = 0
                for (a,b),count in groups[pos].items():
                    ia,va = sparse[a]
                    ib,vb = sparse[b]
                    ar,ai = va@r[ia],va@s[ia]
                    br,bi = vb@r[ib],vb@s[ib]
                    real += count*(ar*br+ai*bi)
                    imag += count*(ar*bi-ai*br)
                assert (real,imag) == literal(patterns9[pos],False)
            print('Nine-output contraction: three independent literal-colour checks passed',flush=True)


def run():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    check_counting()
    check_root_enclosures()
    check_literal_endpoints()
    print('PASS. Additional exact convention and boundary checks completed.',flush=True)


if __name__ == '__main__':
    run()
