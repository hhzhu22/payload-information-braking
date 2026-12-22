"""Audit the fixed paired velocity-report experiments. NumPy is the only third-party dependency."""
from pathlib import Path
import argparse, csv, gzip, hashlib, json, sys, io, os, subprocess
import numpy as np

if not __debug__: raise RuntimeError("Use Python without -O. The checks use assertions.")
ROOT=Path(__file__).resolve().parent
S=ROOT/'W359'
CAL=ROOT/'W358'
REF=ROOT/'reference'
FREEZE=json.loads((S/'freeze.json').read_text())
digest=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()

def frozen():
    lock=json.loads((CAL/'lock.json').read_text())
    for folder,register in ((S,FREEZE),(CAL,lock)):
        for name,expected in register['hashes'].items():
            assert digest(folder/name)==expected,("frozen file",name)
    assert digest(CAL/'calibration.csv')==lock['calibration']
    print("W359 and W358 frozen input hashes agree.",flush=True)
    for name,params in lock['params'].items():
        with np.load(CAL/(name+'_cal.npz')) as z:
            losses=z['results'][:,:,0]
            assert losses.shape==(12,24)
            pick=min((int((x>1).sum()),float(np.log1p(x).mean()),float(x.max()),j) for j,x in enumerate(losses))
            assert np.array_equal(z['params'][pick[-1]],params)
            print("Calibration",name,"index (zero-based)",pick[-1],"failures",pick[0])
    with np.load(S/'fixed.npz') as z:
        loss=z['loss']
        assert loss.shape==(24,9)
        j=min(range(9),key=lambda k:(sum(loss[:,k]>1),np.log1p(loss[:,k]).mean(),max(loss[:,k]),k))
        assert j==6 and z['choice']==.6+.1*j

def check_native(e,raw):
    """Compare exact scalar records, including selected four-substep refinements.
    Omit only frequency and two timing counters. Re-evaluate E2 speeds and E4 windows."""
    n=FREEZE['N'][e-1]
    keys=FREEZE['variants'][e-1]
    rms=np.load(REF/'rms2.npy').reshape(3600,-1)
    with np.load(REF/'q4.npz') as f:
        q=f['q420'].reshape(2400,-1)
        q1=f['first'].reshape(2400,-1)
    scanned=0
    with gzip.open(REF/f'E{e}.csv.gz','rt',encoding='ascii') as ref:
        for k in range(0,n,12):
            p=raw/f'E{e}_{k:04d}.csv'
            rows=p.read_text('ascii').splitlines()
            assert len(rows)==1+12*len(keys)*(2 if e==3 else 1)
            assert rows[0].split(',')[32:35]==['hzMHz','miss','missAll']
            assert len(rows[0].split(','))==42
            for h,line in enumerate(rows[int(k>0):]):
                fields=line.split(',')
                found=fields[:32]+fields[35:]
                expected=ref.readline().strip().split(',')
                if found!=expected:
                    idx=next((i for i,(x,y) in enumerate(zip(found,expected)) if x!=y),None)
                    raise ValueError((p.name,h,"non-timing field index",idx,found,expected))
            scanned+=len(rows)-1
            with np.load(p.with_suffix('.npz')) as z:
                if e==2:
                    rr=np.stack([z['z5_'+name] for name in keys],axis=1).astype(float)
                    assert np.all(rr[:,:,:12,:2]==rr[:,:1,:12,:2])
                    v=rr[:,:,153:,1]
                    assert np.array_equal(np.sqrt((v**2).mean(2)),rms[k:k+12])
                    pk=np.maximum(v.max(2),np.sqrt(rr[:,:,153:,2].max(2)/1000))
                    vt=np.array([float(row.split(',')[20]) for row in rows[1:]]).reshape(pk.shape)
                    assert abs(pk-vt).max()<3e-7
                elif e==4:
                    a=np.stack([z['z5_'+name][:,:420,:] for name in keys],axis=1)
                    assert np.array_equal(np.maximum(a[:,:,153:,0].max(2),np.sqrt(a[:,:,153:,3].max(2))),q[k:k+12])
                    assert np.array_equal(a[:,:,:,4].max(2),q1[k:k+12])
                elif e==3:
                    assert np.array_equal(z['u5'],z['u3'])
                elif e==1:
                    assert np.array_equal(z['z5_SetID'][:,:154,:2],z['z5_Freeze153'][:,:154,:2])
                    assert np.array_equal(z['z5_T200'][:,:154,:2],z['z5_Fixed1'][:,:154,:2])
        assert ref.read()==''
    print(f"E{e} exact replay match {scanned} rows, all 39 non-timing fields per row.",flush=True)

def experiment(e,raw=None):
    n=FREEZE['N'][e-1]
    keys=FREEZE['variants'][e-1]
    arms=[5,3] if e==3 else [5]
    if raw: check_native(e,raw)
    with gzip.open(REF/f'E{e}.csv.gz','rt',encoding='ascii') as f:
        rd=csv.reader(f)
        names=next(rd)
        values=np.array(list(rd))
    assert values.shape==(n*len(arms)*len(keys),39)
    named=values[:,names.index('name')].reshape(n,len(arms),len(keys))
    assert np.all(named==np.array(keys))
    table={col:values[:,j].astype(float).reshape(n,len(arms),len(keys)) for j,col in enumerate(names) if col!='name'}
    assert np.all(table['e']==e)
    assert np.all(table['arm']==np.array(arms)[None,:,None])
    assert np.all(table['i']==np.arange(n)[:,None,None])
    assert np.all(table['seed']==FREEZE['seeds'][e-1]+table['i'])
    for k in ('age','corner','m','transfer','angle','speed','cx','cy','cz','n'):
        assert np.all(table[k]==table[k][:,:1,:1]),k
    assert np.all(table['age']==table['i']%6)
    assert np.all(table['corner']==(table['i']%12>=6))
    assert np.all(table['n']==np.where((e==4)&((table['i']//12)%20==0),12000,420))
    valid=table['valid']==1
    fail=table['fail']==1
    refused=table['status']==-2
    assert np.array_equal(~valid,refused)
    assert np.array_equal(table['score']>1,fail)
    assert np.all(fail[refused]) and np.all(np.isnan(table['vpeak'][refused]))
    assert np.all(refused<=((e==3)&(named=='Direct')))
    assert refused.sum()==(3996 if e==3 else 0)
    assert np.all(table['late'][valid]==((table['v153'][valid]<=.5)&(table['vpeak'][valid]>.5)))
    fine=np.isfinite(table['fine'])
    assert fine.sum()==[1087,766,495,587][e-1]
    assert np.array_equal(table['fine'][fine]>1,fail[fine])
    print(f"E{e} attempts {fail.size}, trajectories {valid.sum()}, rejections {refused.sum()}, refinements {fine.sum()} (including {(fine&refused).sum()} refusals), changed classifications 0.")
    def col(key,field='fail',arm=5):
        return table[field][:,arms.index(arm),keys.index(key)]
    if e==1:
        print("Table 3: reception and 149 ms switch")
        for k,v in zip(('Fixed1','FixedCal','Bit1','Bit2','W339','Single','TrueM'),(1061,702,37,0,0,0,0)):
            print(k,int(sum(col(k))))
            assert col(k).sum()==v
        base=col('Fixed1')
        assert int(sum(base>col('T48')))==1060 and sum(col('T48'))==1
        assert int(sum(col('T122')>base))==1309
        for b,expect in [(1,(1506,1506,1439,1494,876,0)),(0,(894,0,437,884,441,0))]:
            a=col('T149','effective')==b
            x=base[a];y=col('T149')[a]
            pre=col('Fixed1','v153')[a];post=col('T149','v153')[a]
            items=list(map(int,[a.sum(),sum(pre!=post),sum(post>.5),y.sum(),sum(y>x),sum(y<x)]))
            assert tuple(items)==expect,items
            print("effective",b,"n, changed, already over, failed, added, recovered",*items)
            if b==0:
                assert np.array_equal(pre,post)
                late=[int(col(k,'late')[a].sum()) for k in ['Fixed1','T149']]
                assert (x.sum(),y.sum(),*late)==(443,884,6,447)
                print("ineffective at T: prior vs switch failures 443 -> 884; late only",*late)
        a=col('Freeze153');b=col('SetID')
        assert (a.sum(),b.sum(),sum(b>a),sum(a>b))==(294,629,335,0)
        print('SetID frozen vs updated 294 -> 629, 335 new failures, 0 recoveries')
    if e==2:
        print("Table 4: law, failed, late, P95, median speed RMS, median holding TV, median command RMS")
        assert np.all(table['meas']==table['meas'][:,:,:1])
        assert table['fallback'].sum()==0 and table['empty'].sum()==0
        rms=np.load(REF/'rms2.npy').reshape(n,-1)
        expect={
            'W339':'0 0 0.3694 0.1028 7.04 46.847','Predict':'36 30 0.4490 0.1417 36.93 46.698',
            'RNMPC':'45 35 0.4517 0.1424 36.88 46.716','DOB':'297 279 0.5354 0.1370 27.96 46.718',
            'Adapt':'476 391 0.5724 0.1570 30.40 46.722','SetID':'906 814 1.0850 0.1527 29.92 46.721',
            'CT':'2043 638 1.6875 0.3382 58.10 46.712'}
        for k,line in expect.items():
            z='%d %d %.4f %.4f %.2f %.3f'%(col(k).sum(),col(k,'late').sum(),np.percentile(col(k,'vpeak'),95),np.median(rms[:,keys.index(k)]),np.median(col(k,'tailTV')),np.median(np.sqrt(col(k,'energy')/.420)))
            print(k,z)
            assert z==line
        rng=np.random.default_rng(35911)
        for key in keys[1:]:
            # Historical block bootstrap draws in frozen variant order.
            ix=rng.integers(0,n//12,(3000,n//12))
            if key not in ('Predict','RNMPC'): continue
            diff=col(key,'vpeak')-col('W339','vpeak')
            lower=int(sum(diff<0))
            stats=[]
            for values in (100*(col(key)-col('W339')),diff):
                bootstrap=values.reshape(-1,12).sum(1)[ix].sum(1)/n
                stats.extend((values.mean(),*np.quantile(bootstrap,[.025,.975])))
            z='%d %.2f %.2f %.2f %.4f %.4f %.4f'%(lower,*stats)
            print(key,'lower peak count, excess failure pp [CI], excess peak [CI]',z)
            assert z=={'Predict':'964 1.00 0.69 1.33 0.0308 0.0297 0.0319','RNMPC':'891 1.25 0.89 1.61 0.0327 0.0316 0.0338'}[key]
        assert int(sum((col('Predict')==1)&(col('RNMPC')==1)))==32
        print('E2 common predictive failures 32. Ablation failures (NoJoint, MassOnly, BothOff)',*[int(sum(col(k))) for k in ('NoJoint','MassOnly','BothOff')])
    if e==3:
        print("Table 5: rate factors .95, 1, 1.05 first UR5e then UR3e (refusals/trajectory failures)")
        expect={'Direct':'804/0 0/0 792/0 804/0 804/0 792/0','CalArm':'0/0 0/0 0/0 0/1 0/1 0/4','TrueArm':'0/0 0/0 0/0 0/1 0/0 0/3','PredictArm':'0/19 0/8 0/11 0/17 0/11 0/10','DOBArm':'0/61 0/63 0/70 0/56 0/57 0/64'}
        for k in expect:
            pairs=[]
            for arm in arms:
                for speed,count in zip((.95,1.,1.05),(804,804,792)):
                    mask=col(k,'speed',arm)==speed
                    assert mask.sum()==count
                    refusals=int(sum(col(k,'status',arm)[mask]==-2))
                    pairs.append(f"{refusals}/{int(col(k,'fail',arm)[mask].sum())-refusals}")
            print(k,*pairs)
            assert ' '.join(pairs)==expect[k]
    if e==4:
        print("Table 6: 420 ms failures, then long-subset 420 ms vs 12 s")
        z=np.load(REF/'q4.npz')
        long=col('W339','n')==12000
        assert long.sum()==120
        for k,wanted in {'W339':(0,0,0),'Q2':(0,),'V2':(850,),'Dist2':(133,),'Joint1.5':(402,),'Joint2':(1038,56,56),'Predict':(24,1,13),'Joint2Predict':(1202,57,72)}.items():
            j=keys.index(k)
            assert np.max(z['q420'].reshape(n,-1)[:,j])<1
            assert np.max(z['first'].reshape(n,-1)[:,j])<0
            # Torque paths are within the frozen actuator limits in these branches.
            early=col(k,'vmax420')>.5
            end=col(k)>0
            assert np.array_equal(end[~long],early[~long])
            assert np.all(end[long]>=early[long])
            vals=(int(early.sum()),int(early[long].sum()),int(end[long].sum()))[:len(wanted)]
            print(k,*vals)
            assert vals==wanted
    print(f"E{e} PASS",flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--raw",type=Path,help="fresh W359/raw containing native replay")
    ap.add_argument("--only",type=int,nargs='+',choices=[1,2,3,4],default=[1,2,3,4])
    args=ap.parse_args()
    frozen()
    for number in args.only:experiment(number,args.raw)
    print("All requested checks passed.")

