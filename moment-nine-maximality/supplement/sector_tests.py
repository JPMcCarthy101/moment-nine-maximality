"""Exact enclosures for single-endpoint output tests at N=6."""
from collections import Counter
from functools import cache
from itertools import product
from math import factorial
import numpy as np
from higher_moments import canonical,harmonic_indices,refinements,rotate
from endpoint_forms import input_rows


@cache
def single_endpoint_data():
    N=6
    indices=harmonic_indices(9)
    rows=input_rows(N)
    patterns=list(rows)
    ordinal={p:i for i,p in enumerate(patterns)}
    sparse=[]; norm=[]; input_mobius=[]
    for p,u in rows.items():
        i=np.flatnonzero(u)
        v=u[i].astype(object)
        sparse.append((i,v))
        norm.append(sum(abs(int(t)) for t in v))
        input_mobius.append(u//factorial(N-max(p)-1))
    missing={}
    for j,q in enumerate(indices):
        for p,(mu,r) in refinements(q).items():
            if r>N:
                if p not in missing:
                    missing[p]=np.zeros(len(indices),dtype=np.int64)
                missing[p][j]=mu
    groups=[];bounds=[]
    tails=[w for w in product(range(N),repeat=4) if all(a!=b for a,b in zip(w,w[1:]))]
    for p in patterns:
        left=p[:5];right=(p[0],p[8],p[7],p[6],p[5])
        counts=Counter()
        for w in tails:
            if w[0] in (p[4],p[5]) or w[-1]==p[0]:
                continue
            a=ordinal.get(canonical(left+w));b=ordinal.get(canonical(right+w))
            if a is not None and b is not None:
                counts[a,b]+=1
        groups.append(counts)
        bounds.append(sum(n*norm[a]*norm[b] for (a,b),n in counts.items()))
    return indices,sparse,np.array(input_mobius,dtype=object),np.array(list(missing.values()),dtype=object),groups,bounds


def measurement(vectors,component,root_values):
    """Integral approximation after multiplication by the common root scale.

    The error is bounded in the sum of the absolute matrix entries.
    """
    indices,sparse,mobius,missing,groups,bounds=single_endpoint_data()
    ids={p:i for i,p in enumerate(indices)}
    perm=[ids[rotate(p)] for p in indices]
    coefficients=np.zeros(len(groups),dtype=object)
    errors=np.zeros_like(coefficients)
    for record in vectors:
        ph=record[0]
        assert ph in (2,4)
        t=np.array(record[component],dtype=object)
        assert len(t)==len(indices) and not np.any(missing@t)
        for a in range(9):
            q=mobius@t
            coefficients+=root_values[(a*ph)%9][0]*q
            errors+=128*abs(q)
            t=t[perm]
    combined=Counter()
    for w,g in zip(coefficients,groups):
        if w:
            for pair,n in g.items():
                combined[pair]+=int(w)*n
    H=np.zeros((len(indices),len(indices)),dtype=object)
    for (a,b),w in combined.items():
        if w:
            i,x=sparse[a];j,y=sparse[b]
            H[np.ix_(i,j)]+=w*np.outer(x,y)
    return H,sum(int(x)*y for x,y in zip(errors,bounds))
