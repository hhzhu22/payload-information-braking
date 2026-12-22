"""Validate the paired E1 timing counts, with optional extraction from the project."""
from pathlib import Path
import csv, sys
import numpy as np
assert __debug__
home=Path(__file__).resolve().parent
db=home/'E1_pairs.npz'
ids=np.arange(2400)
if len(sys.argv)>1:
    repo=Path(sys.argv[1]).resolve()
    with np.load(repo/'W370/raw/B.npz') as b:
        L=b['L']
        assert np.array_equal(b['ramp'],[1,4]) and b['values'].shape==(2400,2,27,9)
        assert list(b['fields'])[:5]==['fail','score','qpeak','vpeak','v153']
        def at(k):
            take=b['steps']==np.broadcast_to(k,(2400,))[:,None]
            assert np.all(take.sum(1)==1)
            return b['values'][ids,:,take.argmax(1),:5]
        fixed=b['ref'][:,:5]
        at149=at(149)
        atL=at(L)
        at48=at(48)
    with open(repo/'W359/E1.csv',encoding='utf-8-sig',newline='') as f:
        origin=[r for r in csv.DictReader(f) if r['name'] in ('Fixed1','W339')]
    selected=[r for r in origin if r['name']=='W339']
    assert [int(r['i']) for r in selected]==list(ids)
    assert all(float(r['fail'])==0 and int(r['valid'])==1 for r in selected)
    ref=[r for r in origin if r['name']=='Fixed1']
    assert [int(r['i']) for r in ref]==list(ids)
    for j,k in enumerate(('fail','score','qpeak','vpeak','v153')):
        assert np.allclose([float(r[k]) for r in ref],fixed[:,j],atol=1.e-10,rtol=0)
    with np.load(repo/'W372/timing/B_full.npz') as t:
        assert np.array_equal(t['L'],L) and np.array_equal(t['ref'][:,:5],fixed)
    print('PASS W359/E1.csv, W370/raw/B.npz and W372/timing/B_full.npz input checks')
    d=dict(ids=ids,L=L,fixed=fixed,at149=at149,atL=atL,at48=at48)
    if db.exists():
        with np.load(db) as old:
            for k,v in d.items(): assert np.array_equal(old[k],v),k
    else: np.savez_compressed(db,**d)
with np.load(db) as z:
    assert np.array_equal(z['ids'],ids)
    L=z['L']
    s=z['at149'][:,0]
    fixed=z['fixed']
    last=z['atL']
    early=z['at48'][:,0]
    assert np.array_equal(np.bincount(L-148),[894,574,932])
    for k in ('fixed','at149','atL','at48'):
        v=z[k]
        assert np.isfinite(v).all()
        assert np.array_equal(v[...,0],v[...,1]>1)
        assert np.array_equal(v[...,0],v[...,3]>.5)
        assert (v[...,4]<=v[...,3]).all()
def counts(v):
    failed=v[:,0].astype(bool)
    over=v[:,4]>.5
    assert np.all(~over|failed)
    return tuple(map(int,(over.sum(),failed.sum(),(failed&~over).sum())))
def compare(v,x):
    old=v[:,0].astype(bool)
    new=x[:,0].astype(bool)
    return int((new&~old).sum()),int((old&~new).sum())
mask=L<149
assert np.array_equal(s[mask,4],fixed[mask,4])
assert np.all(s[~mask,4]!=fixed[~mask,4])
assert counts(fixed[mask])==(437,443,6)
assert counts(s[mask])==(437,884,447)
assert compare(fixed[mask],s[mask])==(441,0)
assert counts(s[~mask])==(1439,1494,55)
assert compare(fixed[~mask],s[~mask])==(876,0)
for group,tag in [(mask,'L<149'),(~mask,'L>=149')]:
    print(tag,int(group.sum()),'histories, direct switch at 149 ms')
    print('Over at 153 ms, full-window failures, late only:',counts(fixed[group]),'->',counts(s[group]))
    print('Added, recovered:',compare(fixed[group],s[group]))
print('Direct switch at 48 ms, added and recovered vs fixed:',compare(fixed,early))
assert compare(fixed,early)==(0,1060)
assert int(early[:,0].sum())==1
low=last[:,1,4]<last[:,0,4]
high=last[:,1,3]>last[:,0,3]
assert np.array_equal(last[:,0,0],last[:,1,0])
joint=last[:,0,0]==1
assert (int(low.sum()),int((low&high).sum()),int(joint.sum()),int((~joint).sum()),int((low&~joint).sum()))==(2399,1915,2379,21,20)
assert int(((last[:,0,4]>.5)&(last[:,1,4]<=.5)&joint).sum())==334
print('At L, four ticks vs direct: 2399 lower deadline speeds, 1915 of these have higher holding peak.')
print('2379 common failures, 21 common passes. Of those 21, 20 lower deadline speeds; IDs without lower speed:',ids[~low].tolist())
print('PASS paired E1 tests')

