"""Exact two-leg test for a first new moment. Uses only the Python standard library."""
from collections import Counter
from functools import cache
from itertools import product
from math import factorial, prod


@cache
def partitions(n):
    if n == 0:
        return ((),)
    return tuple(p + (a,) for p in partitions(n - 1)
                 for a in range(max(p, default=-1) + 2))


def canonical(word):
    names = {}
    return tuple(names.setdefault(a, len(names)) for a in word)


def rotate(p):
    return canonical(p[1:] + p[:1])


def flip(p):
    return canonical((p[1], p[0]) + p[2:])


def harmonic_indices(k):
    return [p for p in partitions(k) if min(Counter(p).values()) >= 2
            and all(a != p[i-1] for i, a in enumerate(p))]


def orbits(indices):
    remaining = set(indices)
    result = []
    for p in indices:
        if p not in remaining:
            continue
        orbit = []
        while p in remaining:
            remaining.remove(p)
            orbit.append(p)
            p = rotate(p)
        result.append(orbit)
    return result


@cache
def refinements(q):
    """For every p refining q, store (mu(p,q), |p|)."""
    blocks = [[i for i, b in enumerate(q) if b == a] for a in range(max(q)+1)]
    result = {}
    for choices in product(*(partitions(len(block)) for block in blocks)):
        word = [0]*len(q)
        used, mu = 0, 1
        for block, choice in zip(blocks, choices):
            count = max(choice)+1
            for i, a in zip(block, choice):
                word[i] = used + a
            used += count
            mu *= (-1)**(count-1)*factorial(count-1)
        result[canonical(word)] = (mu, used)
    return result


def gram_by_size(q, s):
    """Coefficients grouped by the number of blocks of the common refinement."""
    a, b = refinements(q), refinements(s)
    if len(a) > len(b):
        a, b = b, a
    result = [0]*(len(q)+1)
    for p, (mu, r) in a.items():
        if p in b:
            result[r] += mu*b[p][0]
    return result


def mul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            c[i+j] += v*w
    return c


@cache
def weight(k, r):
    c = [1]
    for i in range(1, k-r+1):
        c = mul(c, [i, 1])
    return c


PHI = {1:(-1,1), 2:(1,1), 3:(1,1,1), 5:(1,1,1,1,1),
       9:(1,0,0,1,0,0,1), 10:(1,-1,1,-1,1)}


@cache
def root_powers(d):
    phi = PHI[d]
    row = [1]+[0]*(len(phi)-2)
    powers = []
    for _ in range(d):
        powers.append(row)
        row = [v-row[-1]*u for v,u in zip([0]+row[:-1],phi[:-1])]
    assert row == powers[0]
    return powers


def strip(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def entry(q, s):
    """(N)_k times the two-leg obstruction in the moment-coordinate basis."""
    k = len(q)
    result = [0]*(k+3)
    for permuted, factor in ((s, [1]), (flip(s), [k*k-3*k+1, 2*k-3, 1])):
        for r, coeff in enumerate(gram_by_size(q,permuted)):
            if coeff:
                for j, c in enumerate(mul(weight(k,r),factor)):
                    result[j] += coeff*c
    return result


def orbit_entries(orbit):
    # These are independent copies of the entries so the refinement dictionaries
    # can be discarded once this orbit has been processed.
    return [[entry(q,s) for s in orbit] for q in orbit]


def evaluate(p, x):
    n = 0
    for a in reversed(p):
        n = n*x + a
    return n


def fourier_value(matrix, d):
    """Evaluate the Hermitian form on the orbit vector y[R^a q]=zeta_d^a."""
    powers = root_powers(d)
    width = len(matrix[0][0])
    result = [[0]*width for _ in powers[0]]
    for i, row in enumerate(matrix):
        for j, p in enumerate(row):
            for out, t in zip(result, powers[(j-i)%d]):
                if t:
                    for h,c in enumerate(p):
                        out[h] += t*c
    return [strip(p) for p in result]


def nonnegative_roots(polys):
    """Find all simultaneous integer zeros x>=0 by a sign bound and a finite check."""
    components = [p for p in polys if p]
    if not components:
        return None, None
    p = min(components, key=len)
    sign = 1 if p[-1] > 0 else -1
    start = 0
    while True:
        values = [sign*evaluate(p, start+i) for i in range(len(p))]
        firsts = []
        while values:
            firsts.append(values[0])
            values = [b-a for a,b in zip(values,values[1:])]
        if firsts[0] > 0 and min(firsts) >= 0:
            break
        start = max(1,2*start)
    return [x for x in range(start) if all(evaluate(c,x)==0 for c in components)], start


def inspect(k):
    indices = harmonic_indices(k)
    orbs = orbits(indices)
    dimensions = [sum(len(o)*j % k == 0 for o in orbs) for j in range(k)]
    print(f'k={k}, indices={len(indices)}, orbit lengths={dict(sorted(Counter(map(len,orbs)).items()))}')
    print(f'  blocks={dict(sorted(Counter(max(q)+1 for q in indices).items()))}, dimensions={dimensions}',flush=True)
    failures, tails, classes = [], [], Counter()
    for orbit in orbs:
        matrix = orbit_entries(orbit)
        for d in PHI:
            if len(orbit) % d:
                continue
            polys = fourier_value(matrix,d)
            roots, start = nonnegative_roots(polys)
            classes[d] += 1
            if roots is None or roots:
                failures.append((''.join(map(str,orbit[0])), d, roots))
            if start is not None:
                tails.append(start)
            if len(orbit) == 1:
                print('  single index', ''.join(map(str,orbit[0])), 'coefficients in N-k',polys[0])
        refinements.cache_clear()
    print('  orbit / character-order pairs', sorted(classes.items()),'total',sum(classes.values()))
    print('  largest sign-test starting x',max(tails),'unresolved',failures,flush=True)
    return dimensions, classes, failures


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    counts, classes, failures = inspect(9)
    assert not failures
    assert sum(classes.values()) == 106
    assert sum(counts) == 307
