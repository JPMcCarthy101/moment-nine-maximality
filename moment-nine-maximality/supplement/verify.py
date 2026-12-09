"""Run with python verify.py. No optimisation, floating-point tests or network access."""
from fractions import Fraction
from functools import reduce
from math import comb, factorial, gcd, isqrt, lcm
from pathlib import Path
import json

from partition_forms import (
    WIRING, build_forms, crossing, cyclo, field_rank_mod, mobius, np,
    partitions, read_basis, root_mod, rotate, seeds,
)

DATA = json.loads(Path(__file__).with_name('certificates.json').read_text())


def value(p,x):
    y = p[..., -1]
    for j in range(p.shape[-1]-2,-1,-1):
        y = x*y+p[...,j]
    return y


def local_coefficient(p, x, order):
    return sum(comb(j,order)*x**(j-order)*p[...,j] for j in range(order,p.shape[-1]))


def determinant(matrix):
    a = [list(map(int,row)) for row in matrix]
    sign, old = 1,1
    for k in range(len(a)-1):
        if a[k][k] == 0:
            pivot = next((i for i in range(k+1,len(a)) if a[i][k]),None)
            if pivot is None:
                return 0
            a[k],a[pivot] = a[pivot],a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k+1,len(a)):
            row = a[i]
            for j in range(k+1,len(a)):
                t = pivot*row[j]-row[k]*a[k][j]
                row[j],rem = divmod(t,old)
                assert rem == 0
        old = pivot
    return sign*a[-1][-1]


def dim(triangle):
    d = (isqrt(8*triangle+1)-1)//2
    assert d*(d+1)//2 == triangle
    return d


def symmetric(row):
    d = dim(len(row))
    i,j = np.triu_indices(d)
    a = np.empty((d,d),dtype=object)
    a[i,j],a[j,i] = row,row
    return a


def sylvester(a):
    assert all(determinant(a[:i,:i])>0 for i in range(1,len(a)+1))


def positive_differences(values):
    assert values[0] > 0
    while len(values):
        assert values[0] >= 0
        values = [b-a for a,b in zip(values,values[1:])]


def determinant_component(p, n, component):
    # det in the formal variable z has degree <= d*(m-1). Recover one coefficient
    # after reduction modulo Phi_n from values at the integers 0,...,D.
    d,m = p.shape[1:3]
    D = d*(m-1)
    powers = cyclo(n).astype(object)
    weights = []
    for t in range(D+1):
        a = np.eye(m,dtype=object)[0]
        for u in range(D+1):
            if u != t:
                a = a@powers[1:m+1]-u*a
        weights.append((-1)**(D-t)*comb(D,t)*a[component])
    monomials = np.array([[t**i for t in range(D+1)] for i in range(m)],dtype=object)
    evaluations = (p.transpose(0,1,3,2)@monomials).transpose(3,0,1,2)
    def at(x):
        total = sum(w*determinant(a) for w,a in zip(weights,value(evaluations,x)))
        y,rem = divmod(total,factorial(D))
        assert rem == 0
        return y
    return at


def check_minor(p, rows, n, component, start, sign):
    a = p[rows]
    bound = sum(int(np.flatnonzero(np.any(a[:,j]!=0,axis=(0,1)))[-1]) for j in range(a.shape[1]))
    at = determinant_component(a,n,component)
    assert all(at(x)!=0 for x in range(start))
    positive_differences([sign*at(x) for x in range(start,start+bound+1)])
    print(f'  full minor: field component {component}, bound {bound}, tail x >= {start}',flush=True)


def real_rows(p):
    return p.transpose(0,2,1,3).reshape(-1,p.shape[1],p.shape[3])


def combine(rows, weights):
    exponent = max(w[2] if len(w) == 3 else 0 for w in weights)
    degree = rows.shape[-1]-1
    a = np.zeros((rows.shape[1],degree+exponent+1),dtype=object)
    for term in weights:
        i,weight = term[:2]
        e = term[2] if len(term)==3 else 0
        for j in range(e+1):
            a[:,j:j+degree+1] += comb(e,j)*weight*rows[i]
    return a


def check_positive_family(rows, j):
    cert = DATA['uniform'][str(j)]
    start = cert['tail_start']
    tail = combine(rows,cert['tail_weights'])
    d = dim(len(tail))
    i,jj = np.triu_indices(d)
    for r in range(1,d+1):
        block = tail[(i<r)&(jj<r)]
        degree_bound = r*int(np.flatnonzero(np.any(block!=0,axis=0))[-1])
        positive_differences([determinant(symmetric(value(block,x)))
                              for x in range(start,start+degree_bound+1)])
    checked = set()
    for item in cert['finite']:
        a = combine(rows,item['weights'])
        for x in item['parameters']:
            sylvester(symmetric(value(a,x)))
            checked.add(x)
    assert checked == set(range(start))
    print(f'  j={j}: {d} positive leading minors on N >= {8+start}; all {start} smaller stable integers checked',flush=True)


def kernel(matrix):
    # RREF over Q. Each output column is multiplied by a positive common denominator.
    a = [[Fraction(int(x)) for x in row] for row in matrix]
    d = matrix.shape[1]
    pivots = []
    r = 0
    for j in range(d):
        t = next((i for i in range(r,len(a)) if a[i][j]),None)
        if t is None:
            continue
        a[r],a[t] = a[t],a[r]
        f = a[r][j]
        a[r] = [v/f for v in a[r]]
        for i in range(len(a)):
            if i != r and a[i][j]:
                factor = a[i][j]
                a[i] = [u-factor*v for u,v in zip(a[i],a[r])]
        pivots.append(j)
        r += 1
    result = []
    for j in range(d):
        if j in pivots:
            continue
        v = [Fraction(0)]*d
        v[j] = 1
        for i,t in enumerate(pivots):
            v[t] = -a[i][j]
        den = reduce(lcm,(x.denominator for x in v),1)
        result.append([int(x*den) for x in v])
    return np.array(result,dtype=object).T


def ambiguities(mode,N):
    out = len(WIRING[mode][0])
    missing = [p for p in partitions(out) if max(p)>=N]
    if mode in ('square','tips'):
        return np.array([[mobius(p,q)-mobius(p,rotate(q)) for p in missing] for q in seeds(8)],dtype=object)
    return np.array([[mobius(p,q) for p in missing] for q in partitions(out) if crossing(q)],dtype=object)


def missing_values(values,k,N):
    return values[[i for i,p in enumerate(partitions(k)) if max(p)>=N]]


def check_small_real(pieces, basis_values, j, N):
    cert = DATA['small'][f'{N}/{j}']
    rows = np.concatenate([real_rows(p) for mode,p in pieces])
    coefficients = np.zeros(len(rows),dtype=object)
    for i,w in cert['weights']:
        coefficients[i] = w
    offset = 0
    for mode,p in pieces:
        weights = coefficients[offset:offset+2*len(p)].reshape(-1,2)
        assert not np.any(weights.T@ambiguities(mode,N))
        offset += 2*len(p)
    assert offset == len(coefficients)
    D = missing_values(basis_values,8,N)
    K = kernel(D.transpose(0,2,1).reshape(-1,D.shape[1]))
    assert K.shape[1] == cert['dimension']
    Q = symmetric(coefficients@local_coefficient(rows,N-8,2))
    sylvester(K.T@Q@K)
    print(f'  N={N}, j={j}: positive on the physical {K.shape[1]}-dimensional block',flush=True)


def check_small_odd(p, basis_values, N):
    root = root_mod(8)
    F = local_coefficient(p,N-8,2)@root
    S = missing_values(basis_values,8,N)@root
    ambiguous = ambiguities('fusion',N)
    i,j = np.triu_indices(S.shape[1])
    linear = np.vstack([S[:,i]*(j==t)+S[:,j]*(i==t) for t in range(S.shape[1])])
    augmented = np.block([[F,ambiguous],[linear,np.zeros((len(linear),ambiguous.shape[1]),dtype=object)]])
    assert field_rank_mod(augmented) == augmented.shape[1]
    print(f'  N={N}, odd characters: augmented matrix has full column rank {augmented.shape[1]} mod 1009',flush=True)


def check_seven_six(p,D,j):
    C = missing_values(D,7,6)
    a = local_coefficient(p,-1,2)
    if j == 0:
        assert C.tolist() == [[[14,0],[14,0]]]
        restriction = a[:,0]-2*a[:,1]+a[:,2]
        assert restriction[0].tolist() == [13376,0]
    else:
        assert not np.any(C)
        assert field_rank_mod(a[:3]@root_mod(7)) == 3


def main():
    if not __debug__:
        raise RuntimeError('Verification needs assertions. Run without -O.')
    from coverage import check_coverage
    check_coverage()
    for k in (7,8):
        h=seeds(k)
        assert all(crossing(p) for p in h)
        print(f'{k} points: {len(h)} free coordinates',flush=True)
    # A zero physical combination supported on NC would give an orbital
    # completion supported on the missing patterns. Its crossing coefficients
    # would all vanish. Full column rank rules this out.
    assert sum(not crossing(q) for q in partitions(8)) == 1430
    for k,N in [(7,6),(8,7),(8,6)]:
        missing = [p for p in partitions(k) if max(p)>=N]
        a = np.array([[mobius(p,q) for p in missing] for q in partitions(k) if crossing(q)],dtype=object)
        assert field_rank_mod(a) == len(missing)
    print('Noncrossing dimensions verified in the exceptional cases.',flush=True)
    # Keep only one character's form matrices in memory at a time.
    for k,j in [(7,0),(7,1),(8,1),(8,2),(8,4),(8,0)]:
        print(f'Building k={k}, j={j}',flush=True)
        D,n = read_basis(k,j,DATA['bases'][f'{k}/{j}'])
        mode = 'seven' if k==7 else 'fusion'
        p = build_forms(mode,D,n)
        if k==7:
            check_minor(p,[0,1,2],n,0,4 if j==0 else 0,-1)
            check_seven_six(p,D,j)
            continue
        if j==1:
            check_minor(p,DATA['odd_minor'],n,1,1,-1)
            for N in (7,6):
                check_small_odd(p,D,N)
            continue
        pieces = [(mode,p)]
        if j==0:
            W = symmetric(np.array(DATA['dual'],dtype=object))
            sylvester(W)
            i,ii = np.triu_indices(len(W))
            assert not np.any(real_rows(p)[:,:,0]@(W[i,ii]*np.where(i==ii,1,2)))
            print('  seven-output map alone: exact positive definite trace obstruction at N=8',flush=True)
            for mode in ('square','tips'):
                pieces.append((mode,build_forms(mode,D,n)))
        check_positive_family(np.concatenate([real_rows(z) for _,z in pieces]),j)
        for N in (7,6):
            check_small_real(pieces,D,j,N)
    print('PASS. All stated exact checks completed.',flush=True)


if __name__ == '__main__':
    main()
