"""Reconstruct the three polynomials of the level-seven worked example."""
from partition_forms import build_forms, crossing, partitions, read_basis
from verify import DATA

A = [19188,45232,37576,15595,3622,480,34,1]
B = [3672,2743,733,81,3]
C = [620,12924,16100,8483,2370,368,30,1]


def add(a,b):
    return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]


def mul(a,b):
    result=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            result[i+j] += x*y
    return result


def check():
    D,n=read_basis(7,0,DATA['bases']['7/0'])
    forms=build_forms('seven',D,n)
    rows=[''.join(map(str,p)) for p in partitions(6) if crossing(p)]
    difference=forms[rows.index('010101')]-forms[rows.index('000101')]
    assert not difference[:,1,:].any()
    for row,expected in zip(difference[:,0,:],[add(A,B),[-x for x in B],add(C,B)]):
        exp=mul([4,8,4],expected)
        assert list(row)==exp+[0]*(len(row)-len(exp))
    print('PASS. Three level-seven polynomials agree coefficient by coefficient.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    check()
