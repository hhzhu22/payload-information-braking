"""Offline checks for the submission tables, phase bounds and paired experiments."""
import csv, gzip, hashlib, sys, subprocess
from pathlib import Path
from collections import defaultdict
import numpy as np
ROOT=Path(__file__).resolve().parent
VER=ROOT/'verification'
def digest(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def manifest():
    entries=(ROOT/'SHA256SUMS.txt').read_text('utf8').splitlines()
    for row in entries:
        h,n=row.split('  ',1)
        p=(ROOT/n).resolve()
        assert p.is_relative_to(ROOT) and digest(p)==h,n
    print('SHA-256 matches for',len(entries),'files.',flush=True)
def read(e):
    out=defaultdict(list)
    with gzip.open(VER/f'simpackage/reference/E{e}.csv.gz','rt') as f:
        for r in csv.DictReader(f):out[r['name']].append(r)
    return out
def results():
    g=read(1)
    for k,n in [('Fixed1',1061),('FixedCal',702),('Bit1',37),('Bit2',0)]:
        assert len(g[k])==2400 and sum(int(r['fail']) for r in g[k])==n
        print(k,n,'/ 2400 failures')
    pair=[(a,b) for a,b in zip(g['Fixed1'],g['T149']) if float(b['effective'])==0]
    assert len(pair)==894
    assert all(a['seed']==b['seed'] and float(a['v153'])==float(b['v153']) for a,b in pair)
    for j,target in enumerate([(437,6,443),(437,447,884)]):
        v=[x[j] for x in pair]
        nums=(sum(float(a['v153'])>.5 for a in v),sum(int(float(a['late'])) for a in v),sum(int(a['fail']) for a in v))
        assert nums==target,nums
        print('Table 3: deadline / late / full',nums)
    assert sum(a['fail']=='1' and b['fail']=='0' for a,b in pair)==0
    g=read(2)
    def col(rows,name):
        return np.array([float(r[name]) for r in rows])
    base=g['W339'];seeds=[r['seed'] for r in base]
    assert len(set(seeds))==3600
    ref=col(base,'vpeak')
    for n,expected in [('W339',(0,0,.2511,.3862,0)),('Predict',(0,36,.2536,.4754,964)),('RNMPC',(0,45,.2572,.4775,891))]:
        x=g[n]
        assert [r['seed'] for r in x]==seeds
        mask=col(x,'corner').astype(bool)
        assert mask.sum()==1800
        pk=col(x,'vpeak')
        failed=col(x,'fail').astype(bool)
        vals=tuple(int(failed[q].sum()) for q in (~mask,mask))+tuple(round(float(np.quantile(pk[q],.95,method='linear')),4) for q in (~mask,mask))+(int((pk<ref).sum()),)
        assert vals==expected,(n,vals)
        print(n,'interior/endpoint failures, P95 (mrad/s), lower than Selector',vals)
    a=np.loadtxt(ROOT/'MATLAB/plot/patch0.csv',delimiter=',')
    assert a.shape==(17,17) and int(a.sum())==307 and np.count_nonzero(a)==152
    print('Fig. 10: 307 failures among 34,680 evaluations at 152 of 289 settings.')
    import json
    from decimal import Decimal
    d=json.loads((VER/'auditbase/summary.json').read_text('utf8'))
    assert Decimal('1.04')-Decimal(d['refined_at_309_ms'])==Decimal('0.052792')
    print('Theorem 1: gap between certified bounds = 0.052792')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    manifest()
    results()
    sys.stdout.flush()
    if '--quick' not in sys.argv:
        subprocess.run([sys.executable,'-B','verify21.py','--source',str(ROOT)],cwd=VER,check=True)
    print('PASS. These checks read archived records. See README.md for fresh integration.')
