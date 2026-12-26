from pathlib import Path
import csv,ctypes as ct,json,gzip
import numpy as np
from scipy.stats import binomtest,t
from supervisor import dump
folder=Path('results/sensitivity')
spec=json.loads(Path(__file__).with_name('scenarios.json').read_text())
columns='ok exit last_outside_s observed_s peak_T peak_J IAE ISE I1 I2 violations losses T_end'.split()
keys='jump spike burst feedT feedC tau_j tau_s rate nt nc bias ua kin delay lag jitter loss predict estimate smooth'.split()
call=ct.CDLL('./build/libbatch.so').batch
arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
call.argtypes=[ct.c_int,ct.c_int,ct.c_double,arr,arr,arr,ct.c_int]
call.restype=None
def run(z,draws,m,beta=.025,parts=48):
    config={'burst':1,'rate':1e6,**spec['base'],**z}
    assert not set(config)-set(keys)
    assert config.get('delay',0)<13.5517*(1-config.get('jitter',0))
    out=np.empty((len(draws),len(columns)))
    call(len(draws),m,beta,np.array([config.get(k,0.) for k in keys]),draws,out,parts)
    assert np.all(np.isfinite(np.delete(out,2,axis=1))) and np.max(out[:,10])==0 and np.max(out[:,5])<=5.00001
    return out
def tune():
    draws=np.random.default_rng(spec['tuning_seed']).uniform(-1,1,(spec['tuning_trials'],408))
    rows=[]
    for beta in spec['beta_candidates']:
        rates=[run(spec['scenarios'][s],draws,4,beta)[:,0].mean() for s in ('jump','spike','joint','feedT')]
        rows.append(dict(beta=beta,score=np.mean(rates),jump=rates[0],spike=rates[1],joint=rates[2],feedT=rates[3]))
    dump(folder/'tuning.csv',rows)
    return max(rows,key=lambda r:r['score'])['beta']
def ci(x):
    if len(x)<2:return [np.nan]*3
    center=x.mean();d=t.ppf(.975,len(x)-1)*x.std(ddof=1)/np.sqrt(len(x))
    return [center,center-d,center+d]
def analyze(data,retuned=False):
    rows=[]
    for name,(h,q,p,r,o) in data.items():
        orig=q
        if retuned:q=o
        for target,other in [('Huber',h),('Physical',p),('Tuned',r)]+([('Matched',orig)] if retuned else []):
            ok=(other[:,0]+q[:,0])==2
            wins,losses=[int((q[:,0]-other[:,0]==i).sum()) for i in (1,-1)]
            l1,h1=binomtest(wins,len(h)).proportion_ci(.975)
            l2,h2=binomtest(losses,len(h)).proportion_ci(.975)
            row=dict(case=name,reference=target,n=len(h),M=int(sum(q[:,0])),R=int(sum(other[:,0])),
              M_exit=int(sum(q[:,1])),R_exit=int(sum(other[:,1])),wins=wins,losses=losses,
              diff=(wins-losses)/len(h),low=l1-h2,high=h1-l2,both=int(ok.sum()))
            for i in (2,4,5,6,7,8,9):
                diff=q[ok,i]-other[ok,i]
                row.update({columns[i]+'_'+k:v for k,v in zip(['diff','lo','hi'],ci(diff))})
                row[columns[i]+'_higher']=int(sum(diff>1e-9))
            row['both_lower']=int(np.all(q[ok,8:10]<other[ok,8:10]-1e-9,axis=1).sum())
            rows.append(row)
    dump(folder/('retuned.csv' if retuned else 'paired.csv'),rows)
if __name__=='__main__':
    folder.mkdir(exist_ok=True)
    b=tune()
    draws=np.random.default_rng(spec['seed']).uniform(-1,1,(spec['trials'],408))
    data={};checks=[]
    with gzip.open(folder/'raw.csv.gz','wt',newline='') as f:
        w=csv.writer(f);w.writerow(['scenario','method','trial',*columns])
        for name,z in spec['scenarios'].items():
            data[name]=[]
            for label,m,beta in [('Huber',1,.025),('Matched',2,.025),('Physical',4,.025),('Tuned',4,b),('Retuned',6,.025)]:
                res=run(z,draws,m,beta)
                w.writerows((name,label,i,*r) for i,r in enumerate(res))
                data[name].append(res)
                rec=run(z,draws[:100],m,beta,96)
                checks.append(dict(case=name,method=label,return_diff=sum(rec[:,0]!=res[:100,0]),
                    exit_diff=sum(rec[:,1]!=res[:100,1]),T_diff_complete=np.abs(rec[:,12]-res[:100,12])[rec[:,1]+res[:100,1]==0].max(initial=0.)))
            print(name,[int(sum(t[:,0])) for t in data[name]],flush=True)
    dump(folder/'convergence.csv',checks)
    analyze(data)
    analyze(data,True)
