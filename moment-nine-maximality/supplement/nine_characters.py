"""Verify character-wise four-leg forms using integer enclosures of ninth roots."""
from pathlib import Path
from math import isqrt, lcm
import json
import numpy as np
from higher_moments import canonical, harmonic_indices, orbits, refinements
from four_legs import local_matrix
from nine_collisions import positive_lower_bound

SCALE = 2**100


def root_powers():
    """Approximate exp(2*pi*i*t/9), component units 1/SCALE, error <=128 units."""
    D = SCALE
    lo,hi = 3*D//4,4*D//5+1
    def f(t):
        return 8*t**3-6*t*D*D+D**3
    assert f(lo)<0<f(hi)
    while hi-lo>1:
        m = (lo+hi)//2
        if f(m)<0:
            lo=m
        else:
            hi=m
    c,s=lo,isqrt(D*D-lo*lo)
    a,b=D,0
    roots=[]
    for _ in range(9):
        roots.append((a,b))
        a,b=(a*c-b*s)//D,(a*s+b*c)//D
    return roots


def real_basis(j):
    h=harmonic_indices(9)
    ids={p:i for i,p in enumerate(h)}
    rev=np.array([ids[canonical(p[::-1])] for p in h])
    t=root_powers()
    used=set()
    real=[];imag=[]
    for orbit in orbits(h):
        if orbit[0] in used or len(orbit)*j%9:
            continue
        reverse=[canonical(p[::-1]) for p in orbit]
        same=reverse[0] in orbit
        used.update(orbit);used.update(reverse)
        x=np.zeros(len(h),dtype=object); y=np.zeros_like(x)
        for a,p in enumerate(orbit):
            x[ids[p]],y[ids[p]]=t[a*j%9]
        real.append(x+x[rev])
        imag.append(y-y[rev])
        if not same:
            real.append(-y-y[rev])
            imag.append(x-x[rev])
    return np.array(real,dtype=object).T,np.array(imag,dtype=object).T


def check(N,j,rows,extra=(),sectors=()):
    ra=[[p,w,a] for p,w,a,b in rows if a]
    rb=[[p,w,b] for p,w,a,b in rows if b]
    a,ma=local_matrix(N,ra)
    if rb:
        b,mb=local_matrix(N,rb)
    else:
        b,mb=np.zeros_like(a),1
    from math import prod
    normalizer=prod(range(N-min(N,9)+1,N+1))
    d=lcm(ma,mb,normalizer) if extra or sectors else lcm(ma,mb)
    a *= d//ma
    b *= d//mb
    if extra:
        from endpoint_forms import crossing_tests,endpoint_matrix
        count=len(crossing_tests(N)[1])
        for part,matrix in ((1,a),(2,b)):
            weights=[0]*count
            for row in extra:
                weights[row[0]]=row[part]
            if any(weights):
                matrix += (d//normalizer)*endpoint_matrix(N,weights)
    error=0
    if sectors:
        from sector_tests import measurement
        assert N==6 and j in (1,3)
        a*=SCALE
        b*=SCALE
        for component,matrix in ((1,a),(2,b)):
            h,bound=measurement(sectors,component,root_powers())
            matrix+=(d//normalizer)*h
            error+=(d//normalizer)*bound
    if N<9:
        # Admissible moment vectors vanish on every missing equality pattern.
        h=harmonic_indices(9)
        missing={}
        for col,q in enumerate(h):
            for p,(mu,r) in refinements(q).items():
                if r>N:
                    if p not in missing:
                        missing[p]=np.zeros(len(h),dtype=object)
                    missing[p][col]=mu
        penalty=sum(np.outer(v,v) for v in missing.values())
        a += (1+max(abs(t) for t in a.flat)+max(abs(t) for t in b.flat))*penalty*10**6
    x,y=real_basis(j)
    # The true basis has modulus at most 2 per entry. Each approximate
    # basis entry in the scaled coordinates has complex error at most 256.
    k=x.T@(a@x+b@y)+y.T@(a@y-b@x)
    k=k+k.T
    total=sum(abs(t) for t in a.flat)+sum(abs(t) for t in b.flat)
    delta=2*total*(4*SCALE*256+256**2)+8*SCALE**2*error
    k[np.diag_indices(len(k))] -= len(k)*delta
    assert positive_lower_bound(k),(N,j)
    print(f'N={N}, j={j}: exact positive form on the admissible J-real block',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    from coverage import check_coverage
    check_coverage()
    data=json.loads(Path(__file__).with_name('nine_character_weights.json').read_text())
    extra_path=Path(__file__).with_name('nine_endpoint_weights.json')
    extras=json.loads(extra_path.read_text())
    for label,rows in sorted(data.items(),key=lambda kv:tuple(map(int,kv[0].split('/')))):
        check(*map(int,label.split('/')),rows,extras.get(label,()))
    path=Path(__file__).with_name('remaining_six.json')
    final=json.loads(path.read_text())
    assert set(final)=={'1','3'}
    for j,item in sorted(final.items()):
        check(6,int(j),item['local'],item['ends'],item['vectors'])
