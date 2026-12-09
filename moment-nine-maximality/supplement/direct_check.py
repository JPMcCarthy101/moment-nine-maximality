"""Independent fixed-N check. Literally sum the internal labels for four nonzero tests."""
from functools import cache
from itertools import product
from math import prod
from verify import DATA, symmetric, value
from partition_forms import WIRING, build_forms, canonical, crossing, mobius, np, partitions, read_basis, rotate, seeds


def direct(mode,p,values,N):
    output, internal, left, right = WIRING[mode]
    positions = {a:i for i,a in enumerate(output+internal)}
    left_word = [positions[a] for a in left]
    right_word = [positions[a] for a in right]
    real = imag = 0
    for q in product(range(N),repeat=len(internal)):
        word = p+q
        a,b = values[canonical(tuple(word[i] for i in left_word))]
        c,d = values[canonical(tuple(word[i] for i in right_word))]
        real += a*c-b*d
        imag += a*d+b*c
    return real,imag


def check(mode,N):
    k = len(WIRING[mode][2]); nout=len(WIRING[mode][0])
    D,n = read_basis(k,0,DATA['bases'][f'{k}/0'])
    u = np.array([(-1)**i*(i+1) for i in range(D.shape[1])],dtype=object)
    v = {}
    for p,co in zip(partitions(k),D):
        r=max(p)+1
        scalar=prod(range(N-k+1,N-r+1))
        v[p]=tuple(map(int,scalar*(u@co.astype(object))))
    cached=cache(lambda p:direct(mode,p,v,N))
    def row(q):
        x=y=0
        for p in partitions(nout):
            mu=mobius(p,q)
            if mu:
                a,b=cached(p);x+=mu*a;y+=mu*b
        return np.array([x,y],dtype=object)
    extra=mode in ('square','tips')
    qs=seeds(8) if extra else [q for q in partitions(nout) if crossing(q)]
    matrices=value(build_forms(mode,D,n),N-k)
    # Select a nonzero coordinate with few refinements, then evaluate it directly.
    for t in sorted(range(len(qs)),key=lambda i:-max(qs[i])):
        computed=np.array([u@symmetric(a)@u for a in matrices[t].T],dtype=object)
        if np.any(computed):
            q=qs[t];actual=row(q)
            if extra:
                actual-=row(rotate(q))
            assert np.array_equal(2*actual,computed)
            print(mode,N,q,tuple(map(int,actual)),flush=True)
            return
    raise AssertionError('no nonzero test coordinate')


if __name__=='__main__':
    for mode,N in [('seven',7),('fusion',8),('square',8),('tips',9)]:
        check(mode,N)
