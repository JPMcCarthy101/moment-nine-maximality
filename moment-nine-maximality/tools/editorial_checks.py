"""Repository adaptation of the r5 notation checks; original script is archived unchanged."""
if not __debug__:
    raise RuntimeError('Run without -O: assertions are part of these checks.')
from pathlib import Path
import hashlib,json,itertools
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
manifest=json.loads((ROOT/'records/historical-r4/source_data_manifest.json').read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert all(sha(ROOT/p)==v for p,v in manifest['files'].items())
assert manifest['identity_sha256']=='4fbd4ab448247070b429896a28f9ca67097d31f9dbd34fd2f6bd040f208be734'
print('All 25 r4 source/data files match the retained identity.')
receipt=json.loads((ROOT/'records/historical-r4/summary.json').read_text())
assert receipt['success'] and len(receipt['stages'])==12
assert all(sha(ROOT/'records/historical-r4'/s['log'])==s['log_sha256'] for s in receipt['stages'])
print('All 12 original execution-log hashes match; original run date retained.')
# T_r moves the last tensor position to the first, so on entry arrays it
# reads the first input index last. Its inverse has the opposite convention.
def tr(a):return np.transpose(a,axes=(a.ndim-1,)+tuple(range(a.ndim-1)))
def left(a):return np.transpose(a,axes=tuple(range(1,a.ndim))+(0,))
def reflect(a):return np.conjugate(np.transpose(a,axes=tuple(reversed(range(a.ndim)))))
for k in range(2,11):
 a=(np.arange(2**k).reshape((2,)*k)+1j*np.arange(2**k-1,-1,-1).reshape((2,)*k)).astype(complex)
 assert np.array_equal(left(tr(a)),a)
 assert np.array_equal(reflect(left(a)),tr(reflect(a)))
 # M_{k,1}=M_{1,2}T_r has output t,x. D has output x,t.
 m=np.empty((2,)*(k-1),dtype=complex);d=np.empty_like(m)
 for word in itertools.product(range(2),repeat=k-1):
  t,*x=word;m[word]=a[(t,*x,t)]
  *x,t=word;d[word]=a[(t,*x,t)]
 assert np.array_equal(left(m),d)
print('Rotation, conjugate reflection and D=T_{r^-1}M_{k,1} identities checked at k=2,...,10.')
# Entry-level partition action: xi_{r^-1 q}=T_{r^-1}xi_q; thus the dual
# coordinate at r^-1 q equals <xi_q,T_r v> (linear second variable).
q=(0,1,0,1,2)
xi=np.empty((3,)*len(q),dtype=complex)
for i in itertools.product(range(3),repeat=len(q)):
 xi[i]=all(i[a]==i[b] for a in range(len(q)) for b in range(len(q)) if q[a]==q[b])
v=np.arange(3**len(q)).reshape(xi.shape)*(1+2j)
assert np.vdot(left(xi),v)==np.vdot(xi,tr(v))
print('Moment-coordinate rotation convention checked on an explicit five-leg partition tensor.')
six=json.loads((ROOT/'supplement/six_point_example.json').read_text())
assert six['s']==720 and six['common_denominator']==360344880
assert six['common_denominator']//six['s']==500479
assert six['root_scale']==2**100
assert six['exact_form_scale']==(2**100)**3*360344880*720
print('Worked-example scaling table matches the exact r4 record.')
print('PASS. Editorial interface checks completed; no new full execution claimed.')
