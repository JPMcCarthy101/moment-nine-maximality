"""Reconstruct the worked six-point, character-one certificate and its exact margin.

The principal constructors are shared with the proof verifier. Literal index
counts and the recorded numerical interfaces are additionally checked here.
"""
from pathlib import Path
from math import lcm, factorial
from itertools import product
import argparse
import json
import numpy as np
from higher_moments import harmonic_indices, canonical, rotate, refinements
from four_legs import local_matrix
from endpoint_forms import crossing_tests, endpoint_matrix, input_rows
from sector_tests import measurement, single_endpoint_data
from nine_characters import real_basis, root_powers, SCALE
from nine_collisions import positive_lower_bound


def construct():
    item=json.loads(Path(__file__).with_name('remaining_six.json').read_text())['1']
    assert (len(item['local']),len(item['ends']))==(61,17)
    assert [v[0] for v in item['vectors']]==[2,4]
    h=harmonic_indices(9); ids={p:i for i,p in enumerate(h)}
    indices,sparse,mobius,missing,groups,bounds=single_endpoint_data()
    assert h==indices and missing.shape==(274,307)
    for record in item['vectors']:
        for t in record[1:]: assert len(t)==307 and not np.any(missing@np.array(t,dtype=object))
    rows=input_rows(6); patterns=list(rows)
    p=h[0]; index=patterns.index(p)
    a=tuple(map(int,'010102012')); b=tuple(map(int,'010121021'))
    left=p[:5]; right=(p[0],p[8],p[7],p[6],p[5])
    literal=[w for w in product(range(6),repeat=4)
             if canonical(left+w)==a and canonical(right+w)==b]
    assert literal==[(2,0,1,2)]
    assert groups[index][patterns.index(a),patterns.index(b)]==1
    assert ids[a]==2 and ids[b]==14
    assert np.flatnonzero(rows[a]).tolist()==[2] and int(rows[a][2])==6
    assert np.flatnonzero(rows[b]).tolist()==[14] and int(rows[b][14])==6
    test_weights=[[v[0],int(mobius[index]@v[1]),int(mobius[index]@v[2])] for v in item['vectors']]
    # The first endpoint row is an actual intrinsic functional; record its terms.
    output_patterns,tests=crossing_tests(6)
    intrinsic0=[[''.join(map(str,p)),int(c)] for p,c in zip(output_patterns,tests[0]) if c]
    ra=[[p,w,a] for p,w,a,b in item['local'] if a]
    rb=[[p,w,b] for p,w,a,b in item['local'] if b]
    A,ma=local_matrix(6,ra);B,mb=local_matrix(6,rb)
    s=factorial(6);d=lcm(ma,mb,s)
    A*=d//ma;B*=d//mb
    for part,matrix in ((1,A),(2,B)):
        weights=[0]*len(tests)
        for row in item['ends']:weights[row[0]]=row[part]
        matrix+=(d//s)*endpoint_matrix(6,weights)
    A*=SCALE;B*=SCALE
    output_error=0; component_errors=[]
    for part,matrix in ((1,A),(2,B)):
        H,E=measurement(item['vectors'],part,root_powers())
        matrix+=(d//s)*H;output_error+=(d//s)*E;component_errors.append(int(E))
    penalty_coefficient=(1+max(abs(t) for t in A.flat)+max(abs(t) for t in B.flat))*10**6
    A+=penalty_coefficient*(missing.T@missing)
    X,Y=real_basis(1);assert X.shape==Y.shape==(307,33)
    K=X.T@(A@X+B@Y)+Y.T@(A@Y-B@X);K=K+K.T
    M=sum(abs(t) for t in A.flat)+sum(abs(t) for t in B.flat)
    delta_basis=2*M*(4*SCALE*256+256**2)
    delta_output=8*SCALE**2*output_error
    delta=delta_basis+delta_output
    lower=K.copy();lower[np.diag_indices(33)]-=33*delta
    assert positive_lower_bound(lower)
    # A deliberately conservative exact positive margin for the unscaled form.
    scale=SCALE**3*d*s
    lower_margin=lower.copy();lower_margin[np.diag_indices(33)]-=scale
    assert positive_lower_bound(lower_margin)
    # Record every rounded Schur pivot for the stronger assertion lower > scale I.
    Z=lower_margin*2**24;pivots=[]
    while len(Z)>1:
        pivot=int(Z[0,0]);assert pivot>0;pivots.append(pivot)
        c=Z[1:,0];m=len(c)
        Z=Z[1:,1:]-(np.outer(c,c)+pivot-1)//pivot
        Z[np.diag_indices(m)]-=m
    pivots.append(int(Z[0,0]));assert pivots[-1]>0
    return {'character':1,'ambient_dimension':307,'real_basis_dimension':33,
            'missing_nonzero_rows':274,'local_rows':61,'endpoint_rows':17,'test_vectors':4,
            's':s,'local_denominators':[int(ma),int(mb)],'common_denominator':int(d),
            'root_scale':SCALE,'exact_form_scale':int(scale),'penalty_coefficient':int(penalty_coefficient),
            'M':int(M),'component_output_errors':component_errors,'output_error':int(output_error),
            'delta_basis':int(delta_basis),'delta_output':int(delta_output),'delta':int(delta),
            'first_local_row':item['local'][0],'first_endpoint_row':item['ends'][0],
            'first_intrinsic_endpoint_test':intrinsic0,
            'literal_entry':{'output':''.join(map(str,p)),'left_pattern':''.join(map(str,a)),
                            'right_pattern':''.join(map(str,b)),'internal_word':[2,0,1,2],
                            'moment_indices':[2,14],'multiplicity':1,'scaled_input_product':36,
                            'test_weights_at_zero_rotation':test_weights,
                            'real_frequency_two_contribution':36*test_weights[0][1]},
            'lower_matrix':[[int(t) for t in row] for row in lower],
            'margin_schur_pivots':pivots,'certified_unscaled_margin':1}


def main():
    if not __debug__:raise RuntimeError('Run without -O.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write-report',type=Path)
    args=parser.parse_args();report=construct()
    if args.write_report:
        args.write_report.write_text(json.dumps(report,indent=2)+'\n')
    else:
        expected=json.loads(Path(__file__).with_name('six_point_example.json').read_text())
        assert report==expected,'Worked example differs from its recorded exact data.'
    print('Six-point character one: 61 local rows, 17 endpoint rows, four physical tests.')
    for key in ['local_denominators','common_denominator','first_intrinsic_endpoint_test','literal_entry','penalty_coefficient','M','output_error','delta_basis','delta_output']:
        print(key,report[key])
    print('All 33 lower Schur pivots for L - D^3 d s I are positive.')
    print('PASS. The exact combined real form has the certified lower bound H > I on its ambient real basis.')

if __name__=='__main__':main()
