"""Exact four-leg reduced-operator test at individual parameters."""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import prod
from pathlib import Path
import json
import numpy as np
from higher_moments import canonical, harmonic_indices, partitions, refinements, rotate
from nine_collisions import positive_lower_bound


def falling(N,r):
    return prod(range(N-r+1,N+1))


@cache
def projection_column(N, pattern):
    """Compute P_4 e_pattern on orbits of the stabilizer of the given colours."""
    b = max(pattern)+1
    words = [()]
    for _ in range(4):
        words = [w+(t,) for w in words for t in range(max(b,max(w,default=-1)+1)+1)]
    words = [w for w in words if max(w)<N]
    ids = {w:i for i,w in enumerate(words)}
    def fixed_canonical(w):
        names = {i:i for i in range(b)}
        return tuple(names.setdefault(a,len(names)) for a in w)
    operators = []
    for j in range(4):
        groups = []
        for w in words:
            others = w[:j]+w[j+1:]
            seen = sorted(set(range(b))|set(others))
            def replacement(z):
                return ids[fixed_canonical(w[:j]+(z,)+w[j+1:])]
            new_id = replacement(N+8) if len(seen)<N else replacement(seen[0])
            groups.append(([replacement(z) for z in seen],new_id,N-len(seen)))
        width = max(len(g[0]) for g in groups)+1
        index = np.zeros((len(words),width),dtype=int)
        multiplicity = np.zeros_like(index)
        for i,(seen,new,count) in enumerate(groups):
            index[i,:len(seen)] = seen
            multiplicity[i,:len(seen)] = 1
            index[i,-1],multiplicity[i,-1] = new,count
        operators.append((index,multiplicity))
        if j<3:
            operators.append(np.array([w[j]==w[j+1] for w in words]))
    def apply(j,x):
        op = operators[j-1]
        if isinstance(op,tuple):
            index,multiplicity = op
            return (x[index]*multiplicity).sum(1)*Fraction(1,N)
        return x*op
    # Produce a proposed projection column. Whatever the multipliers, the
    # correction to the input lies in the sum of the seven operator ranges.
    multipliers = [None,Fraction(1)]
    for j in range(2,8):
        multipliers.append(1/(1-multipliers[-1]/N))
    def project(n,x):
        if n==1:
            return x
        z = project(n-1,x)
        return z-multipliers[n-1]*project(n-1,apply(n-1,z))
    v = np.zeros(len(words),dtype=object)
    v[ids[pattern]] = 1
    z = project(8,v)
    # Membership in all seven kernels makes z the exact orthogonal projection.
    assert all(not np.any(apply(j,z)) for j in range(1,8))
    return dict(zip(words,z))


def traces(N, rows):
    proper = [p for p in partitions(4) if all(a!=b for a,b in zip(p,p[1:]))]
    columns = {p:projection_column(N,p) for p in proper}
    dimension = sum(falling(N,max(p)+1)*col[p] for p,col in columns.items())
    assert dimension > 0 and dimension.denominator==1
    return sum(c*falling(N,1+max(max(p),max(w)))*columns[p][w]
               for p,w,c in rows)/dimension


def replacements(w, b, used, N):
    """Realize the new local symbols relative to the full word's existing colours."""
    n = max(0,max(w)+1-b)
    def extend(chosen,colors):
        if len(chosen)==n:
            seq = tuple(a if a<b else chosen[a-b] for a in w)
            yield seq, falling(N-used,colors-used)
            return
        for a in range(b,colors+1):
            if a not in chosen and a < N:
                yield from extend(chosen+[a],max(colors,a+1))
    return extend([],used)


def local_matrix(N, descriptions):
    rows = [(tuple(map(int,p)),tuple(map(int,w)),c) for p,w,c in descriptions]
    assert all(canonical(p+w)==p+w and len(p)==len(w)==4 for p,w,_ in rows)
    mean = traces(N,rows)
    indices = harmonic_indices(9)
    entries = defaultdict(list)
    for j,q in enumerate(indices):
        for p,(mu,_) in refinements(q).items():
            entries[p].append((j,mu))
    entries = {p:(np.array([j for j,mu in row]),np.array([mu for j,mu in row],dtype=object))
               for p,row in entries.items()}
    by_prefix = defaultdict(list)
    for p,w,c in rows:
        by_prefix[p].append((w,c))
    d = len(indices)
    gram = np.zeros((d,d),dtype=object)
    local = np.zeros_like(gram)
    for p,(i,a) in entries.items():
        used = max(p)+1
        if used>N:
            continue
        gram[np.ix_(i,i)] += falling(N-used,min(N,9)-used)*np.outer(a,a)
        right = defaultdict(int)
        b = max(p[:4])+1
        for w,c in by_prefix[p[:4]]:
            for replacement,count in replacements(w,b,used,N):
                q = canonical(replacement+p[4:])
                if q in entries and max(q)<N:
                    right[q] += c*count
        for q,c in right.items():
            if c:
                j,beta = entries[q]
                r = max(q)+1
                local[np.ix_(i,j)] += c*falling(N-r,min(N,9)-r)*np.outer(a,beta)
    return mean.denominator*local-mean.numerator*gram, mean.denominator


def verify_parameter(N, descriptions):
    local, _ = local_matrix(N,descriptions)
    form = local+local.T
    indices = harmonic_indices(9)
    ids = {p:i for i,p in enumerate(indices)}
    permutation = np.array([ids[rotate(p)] for p in indices])
    total = np.zeros_like(form)
    for _ in range(9):
        total += form
        form = form[np.ix_(permutation,permutation)]
    assert positive_lower_bound(total),N
    print(f'N={N}: exact four-leg combination, all 307 pivots positive',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    data = json.loads(Path(__file__).with_name('four_leg_weights.json').read_text())
    assert set(data) == {'11','12','13'}
    for parameter, description in sorted(data.items(),key=lambda kv:int(kv[0])):
        verify_parameter(int(parameter),description)
