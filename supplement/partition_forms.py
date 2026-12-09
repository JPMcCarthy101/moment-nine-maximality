"""Exact orbit coordinates and planar quadratic forms. Only NumPy is required."""
from collections import Counter
from functools import cache
from itertools import combinations
from math import factorial, prod
from operator import itemgetter

import numpy as np


@cache
def partitions(n):
    if n == 0:
        return [()]
    return [p + (a,) for p in partitions(n-1)
            for a in range(max(p, default=-1)+2)]


def canonical(word):
    names = {}
    return tuple(names.setdefault(a, len(names)) for a in word)


def rotate(p):
    return canonical(p[1:]+p[:1])


def proper(p):
    return all(a != p[i-1] for i, a in enumerate(p))


def crossing(p):
    return any(p[a] == p[c] and p[b] == p[d] and p[a] != p[b]
               for a,b,c,d in combinations(range(len(p)), 4))


@cache
def seeds(n):
    return [p for p in partitions(n) if proper(p) and min(Counter(p).values()) > 1]


def mobius(p, q):
    image = {}
    for a, b in zip(p, q):
        if image.setdefault(a, b) != b:
            return 0
    return prod((-1)**(r-1)*factorial(r-1) for r in Counter(image.values()).values())


@cache
def cyclo(n):
    modulus = {4:(1,0,1), 7:(1,1,1,1,1,1,1), 8:(1,0,0,0,1)}[n]
    m = len(modulus)-1
    powers = [np.eye(m, dtype=np.int64)[0]]
    for _ in range(2*n):
        v = powers[-1]
        powers.append(np.r_[0,v[:-1]] - v[-1]*np.array(modulus[:-1]))
    return np.array(powers)


def field_rank_mod(matrix, prime=1009):
    a = np.array(np.asarray(matrix, dtype=object) % prime, dtype=np.int64)
    rank = 0
    for j in range(a.shape[1]):
        nz = np.flatnonzero(a[rank:,j])
        if len(nz) == 0:
            continue
        i = rank + nz[0]
        a[[rank,i]] = a[[i,rank]]
        a[rank] = a[rank]*pow(int(a[rank,j]), -1, prime) % prime
        a[rank+1:] = (a[rank+1:]-a[rank+1:,j,None]*a[rank]) % prime
        rank += 1
        if rank == len(a):
            break
    return rank


def root_mod(n):
    p = 1009
    u = next(u for u in range(1,p) if pow(u,n,p) == 1 and
             all(pow(u,t,p) != 1 for t in range(1,n)))
    return np.array([pow(u,t,p) for t in range(cyclo(n).shape[1])], dtype=object)


@cache
def inversion_matrix(k):
    return np.array([[mobius(p,q) for q in seeds(k)] for p in partitions(k)],
                    dtype=np.int64)


def read_basis(k, j, description):
    n, phase, d = (description[u] for u in ('ring_order','phase','dimension'))
    h = seeds(k)
    powers = cyclo(n)
    m = powers.shape[1]
    b = np.zeros((len(h), d, m), dtype=np.int64)
    for row, col, value in description['entries']:
        assert 0 <= row < len(h) and 0 <= col < d and len(value) == m
        assert all(abs(int(t)) < 2**31 for t in value)
        b[row,col] = value
    perm = [h.index(rotate(q)) for q in h]
    assert m*int(np.abs(b).max())*int(np.abs(powers).max()) < 2**63-1
    assert np.array_equal(b[perm], b @ powers[phase:phase+m])
    if j != 1:
        reverse = [h.index(canonical(q[::-1])) for q in h]
        assert np.array_equal(b[reverse], b @ powers[(-np.arange(m)) % n])
    unseen = set(h)
    dimension = 0
    while unseen:
        q = next(iter(unseen))
        period = 0
        while q in unseen:
            unseen.remove(q)
            period += 1
            q = rotate(q)
        dimension += int((period*j) % k == 0)
    assert dimension == d == field_rank_mod(b.astype(object) @ root_mod(n))
    # Establish the bound before the fixed-width dot product, including all
    # partial signed sums. The later polynomial arithmetic is arbitrary precision.
    inverse = inversion_matrix(k)
    bound = len(h)*int(np.abs(inverse).max())*int(np.abs(b).max())
    assert bound < 2**63-1
    orbit_values = inverse @ b.reshape(len(h), -1)
    return orbit_values.reshape(-1,d,m), n


# Boundary words go around both input discs and the output in their displayed order.
WIRING = {
    'seven':  ('abcdef',   'ijkl', 'abcijkl',  'lkjidef'),
    'fusion': ('abcdeft',  'ijkl', 'abcijklt', 'tlkjidef'),
    'square': ('abcdefgh', 'ijkl', 'abcdijkl', 'lkjiefgh'),
    'tips':   ('abcsdeft', 'ijk',  'abcsijkt', 'tkjisdef'),
}


def extend(prefix, n, colors):
    if n == 0:
        yield prefix, colors
    else:
        for color in range(colors+1):
            yield from extend(prefix+(color,), n-1, max(colors,color+1))


@cache
def assignment_groups(mode):
    output, internal, left, right = WIRING[mode]
    symbols = output + internal
    n = len(output)
    index = {p:i for i,p in enumerate(partitions(len(left)))}
    left_indices = tuple(map(symbols.index, left))
    right_indices = tuple(map(symbols.index, right))
    take_left, take_right = itemgetter(*left_indices), itemgetter(*right_indices)
    adjacent = {tuple(sorted((word[i-1],a))) for word in (left_indices,right_indices)
                for i,a in enumerate(word)}
    external_checks = [(a,b) for a,b in adjacent if b < n]
    remaining_checks = [(a,b) for a,b in adjacent if b >= n]
    records = []
    for row,p in enumerate(partitions(n)):
        if any(p[a] == p[b] for a,b in external_checks):
            continue
        colors = max(p)+1
        for word,total in extend(p,len(internal),colors):
            if any(word[a] == word[b] for a,b in remaining_checks):
                continue
            l, r = canonical(take_left(word)), canonical(take_right(word))
            records.append((row, max(l)+1, max(r)+1, total-colors, index[l], index[r]))
    rows = np.array(records, dtype=np.int32)
    order = np.lexsort(tuple(rows[:,i] for i in (3,2,1,0)))
    rows = rows[order]
    edge = np.r_[0,1+np.flatnonzero(np.any(rows[1:,:4]!=rows[:-1,:4], axis=1)),len(rows)]
    return rows, edge


def polymul(a,b):
    c = [0]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,w in enumerate(b):
            c[i+j] += v*w
    return c


def falling_poly(offset, length):
    c = [1]
    for j in range(length):
        c = polymul(c, [offset-j,1])
    return c


@cache
def weight(k, used, r, s, fresh):
    return np.array(polymul(polymul(falling_poly(k-r,k-r), falling_poly(k-s,k-s)),
                            falling_poly(k-used,fresh)), dtype=object)


def build_forms(mode, values, n):
    """Returns twice the symmetric matrices in upper-triangle order, over Z[zeta][x]."""
    output, _, left, _ = WIRING[mode]
    k, d, m = len(left), values.shape[1], values.shape[2]
    ps = partitions(len(output))
    upper = np.triu_indices(d)
    powers = cyclo(n)
    multiplication = np.array([powers[i+j] for i in range(m) for j in range(m)])
    raw = np.zeros((len(ps),len(upper[0]),m,2*k+1),dtype=object)
    events, edge = assignment_groups(mode)
    # The only integer dot products below use machine words. Check a bound on
    # every intermediate sum. Polynomial coefficients thereafter use Python ints.
    bound = 2*len(events)*int(np.abs(values).max())**2*m*m*int(np.abs(multiplication).max())
    assert bound < 2**63-1
    for lo,hi in zip(edge,edge[1:]):
        row,r,s,fresh = map(int,events[lo,:4])
        w = weight(k,max(ps[row])+1,r,s,fresh)
        assert len(w) <= raw.shape[-1]
        lval = values[events[lo:hi,4]].reshape(-1,d*m)
        rval = values[events[lo:hi,5]].reshape(-1,d*m)
        products = (lval.T@rval).reshape(d,m,d,m).transpose(0,2,1,3)
        sym = products[upper]+products[upper[1],upper[0]]
        coefficients = sym.reshape(len(upper[0]),m*m)@multiplication
        raw[row,:,:,:len(w)] += coefficients[:,:,None]*w

    targets = seeds(8) if mode in ('square','tips') else [p for p in ps if crossing(p)]
    answer = np.zeros((len(targets),*raw.shape[1:]),dtype=object)
    for t,q in enumerate(targets):
        for i,p in enumerate(ps):
            if max(p) >= max(q):
                mu = mobius(p,q)
                if mu:
                    answer[t] += mu*raw[i]
    if mode in ('square','tips'):
        answer = answer - answer[[targets.index(rotate(q)) for q in targets]]
    return answer
