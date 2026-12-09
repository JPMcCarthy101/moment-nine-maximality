"""The eight-point two-endpoint contraction of two nine-point vectors."""
from collections import Counter
from functools import cache
from itertools import combinations,product
from math import prod
import numpy as np
from higher_moments import canonical, harmonic_indices, refinements
from verify import kernel


def crossing_tests(N):
    discrete=tuple(range(8))
    tests=[]
    for i,j,k,l in combinations(range(8),4):
        def word(pairs):
            p=list(discrete)
            for a,b in pairs:p[b]=p[a]
            return canonical(p)
        q=word([(i,k),(j,l)])
        tests.append({q:1,word([(i,k)]):-1,word([(j,l)]):-1,discrete:1})
    patterns=sorted({p for test in tests for p in test})
    coeff=np.array([[f.get(p,0) for p in patterns] for f in tests],dtype=np.int64)
    missing=[i for i,p in enumerate(patterns) if max(p)>=N]
    if missing:
        exact=kernel(coeff[:,missing].T)
        assert max(abs(x) for x in exact.flat)*len(tests)<2**62
        null=exact.astype(np.int64)
        assert not np.any(null.T@coeff[:,missing])
        coeff=null.T@coeff
    keep=[i for i,p in enumerate(patterns) if max(p)<N]
    return [patterns[i] for i in keep],coeff[:,keep]


@cache
def input_rows(N):
    h=harmonic_indices(9)
    rows={}
    assert prod(range(1,10))**2<2**63
    for j,q in enumerate(h):
        for p,(mu,r) in refinements(q).items():
            if r>N:continue
            if p not in rows:rows[p]=np.zeros(len(h),dtype=np.int64)
            rows[p][j]=mu*prod(range(N-min(N,9)+1,N-r+1))
    return rows


@cache
def events(N):
    rows=input_rows(N);ids={p:i for i,p in enumerate(rows)}
    patterns,tests=crossing_tests(N)
    result=[]
    internal=list(product(range(N),repeat=4))
    internal=[w for w in internal if all(a!=b for a,b in zip(w,w[1:]))]
    for p in patterns:
        left=p[:5]
        right=(p[0],p[7],p[6],p[5],p[4])
        counts=Counter()
        if all(z[i]!=z[i+1] for z in (left,right) for i in range(4)):
            for tail in internal:
                if tail[0]==p[4] or tail[-1]==p[0]:continue
                a=ids.get(canonical(left+tail))
                b=ids.get(canonical(right+tail))
                if a is not None and b is not None:counts[a,b]+=1
        result.append(tuple(np.array(v,dtype=int) for v in zip(*[(a,b,n) for (a,b),n in counts.items()]))
                      if counts else (np.array([],int),)*3)
    return tests,result


def endpoint_matrix(N,weights):
    """Exact integer numerator. Divide by (N)_min(N,9) to match local_matrix."""
    tests,groups=events(N)
    coefficients=np.asarray(weights,dtype=object)@tests
    values=list(input_rows(N).values())
    sparse=[(i,v[i].astype(object)) for v in values for i in [np.flatnonzero(v)]]
    d=len(values[0]);out=np.zeros((d,d),dtype=object)
    combined=Counter()
    for w,(left,right,mults) in zip(coefficients,groups):
        if w:
            for a,b,c in zip(left,right,mults):combined[int(a),int(b)]+=int(w)*int(c)
    for (a,b),c in combined.items():
        x,v=sparse[a];y,u=sparse[b]
        if c:out[np.ix_(x,y)] += c*np.outer(v,u)
    return out
