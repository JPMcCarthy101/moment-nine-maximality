"""Exact checks for the new manuscript examples and exceptional input dimensions.

These are targeted interface checks, not a second implementation of every proof.
"""
from collections import Counter
from fractions import Fraction
from math import factorial
import numpy as np
from audit_additional import set_partitions, relabel, lattice_mu, admissible_indices
from four_legs import falling, projection_column
from partition_forms import read_basis, seeds, mobius
from verify import DATA, kernel
from endpoint_forms import crossing_tests


def example_inversions():
    # p=0101: two crossing pairs; assign formal coefficient 1 to this partition.
    q = (0,1,0,1)
    ps = set_partitions(4)
    values = {p:int(lattice_mu(q,p)!=0) for p in ps}
    for p in ps:
        c = sum(lattice_mu(r,p)*values[r] for r in ps)
        assert c == int(p==q)
    N=6
    moments = {p:sum(falling(N,max(r)+1)*values[r] for r in ps
                     if lattice_mu(p,r)!=0) for p in ps}
    for p in ps:
        b = sum(lattice_mu(p,r)*moments[r] for r in ps)
        assert b == falling(N,max(p)+1)*values[p]
    assert moments[q]==N*N and moments[(0,1,2,3)]==N*N
    print('Both lattice inversions: all 15 four-point patterns; crossing-vector example.')


def seven_colour_example():
    h=admissible_indices(8)
    discrete=tuple(range(8))
    types=Counter()
    for q in h:
        sizes=tuple(sorted(Counter(q).values()))
        types[(sizes,lattice_mu(discrete,q))]+=1
    assert types=={((4,4),36):1,((2,2,4),-6):6,((2,3,3),-4):28,((2,2,2,2),1):31}
    q1=tuple(map(int,'01012345'));q2=tuple(map(int,'01202345'))
    row={p:lattice_mu(p,q1)-lattice_mu(p,q2) for p in set_partitions(8)}
    assert row[discrete]==0 and row[q1]==1 and row[q2]==-1
    assert all(max(p)<7 for p,c in row.items() if c)
    assert sum(c!=0 for c in row.values())==6
    print('N=7, degree 8: relation coefficients 36,-6,-4,1; six-term intrinsic output test.')
    for N in (6,7):
        dims=[]
        for j in (0,2,4):
            v,n=read_basis(8,j,DATA['bases'][f'8/{j}'])
            d=np.array([v[i] for i,p in enumerate(set_partitions(8)) if max(p)>=N],dtype=object)
            K=kernel(d.transpose(0,2,1).reshape(-1,d.shape[1]))
            dims.append(K.shape[1])
        assert dims==([11,8,10] if N==6 else [13,10,12])
        print('N=',N,'physical real block dimensions j=0,2,4:',dims)


def projection_traces():
    proper=[p for p in set_partitions(4) if all(a!=b for a,b in zip(p,p[1:]))]
    assert proper==[(0,1,0,1),(0,1,0,2),(0,1,2,0),(0,1,2,1),(0,1,2,3)]
    for N in range(6,14):
        cols={p:projection_column(N,p) for p in proper}
        d=sum(falling(N,max(p)+1)*cols[p][p] for p in proper)
        assert d==N**4-7*N**3+15*N*N-10*N+1
        # Orthogonal projection: diagonal equals the squared norm of the column.
        for p,col in cols.items():
            b=max(p)+1
            norm=sum(falling(N-b,max(0,max(w)+1-b))*c*c for w,c in col.items())
            assert norm==col[p]
        print(f'N={N}: all five P4 columns have correct norm and trace {d}.')
    for N,count,patterns in [(6,50,70),(7,69,90),(8,70,91)]:
        p,t=crossing_tests(N)
        assert t.shape==(count,patterns) and len(p)==patterns
    print('Eight-output quotient tests: dimensions 50,69,70 at N=6,7,8.')


def main():
    if not __debug__:raise RuntimeError('Run without -O.')
    example_inversions()
    seven_colour_example()
    projection_traces()
    print('PASS. Revision examples and projection interface checks completed.')

if __name__=='__main__':main()
