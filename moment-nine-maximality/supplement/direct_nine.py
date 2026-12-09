"""Literal nine-colour check of a non-self-adjoint four-leg matrix entry."""
from itertools import product
from math import factorial
from fractions import Fraction
import numpy as np
from four_legs import falling,local_matrix,traces
from higher_moments import canonical,harmonic_indices,refinements

def run():
    N=9
    h=harmonic_indices(9)
    real=np.array([(i*i+2*i+1)%13-6 for i in range(len(h))],dtype=object)
    imag=np.array([(3*i+i*i)%7-3 for i in range(len(h))],dtype=object)
    u={}
    for j,q in enumerate(h):
        for p,(mu,r) in refinements(q).items():
            a,b=u.get(p,(0,0))
            u[p]=a+mu*factorial(9-r)*real[j],b+mu*factorial(9-r)*imag[j]
    p,w=(0,1,2,0),(0,1,3,2)
    s=t=0
    for rest in product(range(N),repeat=5):
        a,b=u.get(canonical(p+rest),(0,0))
        c,d=u.get(canonical(w+rest),(0,0))
        s+=a*c+b*d
        t+=a*d-b*c
    assert s and t
    norm=sum(falling(N,max(q)+1)*(a*a+b*b) for q,(a,b) in u.items())
    T,den=local_matrix(9,[['0120','0132',1]])
    center=traces(N,[(p,w,1)])
    count=falling(9,4)
    assert (den*count*s-den*center*norm)==factorial(9)*(real@T@real+imag@T@imag)
    assert den*count*t==factorial(9)*(real@T@imag-imag@T@real)
    print(f'PASS. At one fixed exterior labelling the literal sums are {s} and {t}.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O.')
    run()
