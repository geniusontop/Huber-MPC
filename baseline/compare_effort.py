"""Compare complete 100-sample runs, conditional on success for both paired controllers."""
from reactor import out,writer
import csv
from statistics import mean
def read(name):
    with (out/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def run():
    pairs=read('paired_trials')
    tests=read('validation_trials')
    summary=[]
    for suite in ('broad','selected'):
        for sc in ('spike','jump','pulse','double'):
            if suite=='selected' and sc=='double':continue
            if suite=='broad':
                a,b=[[t for t in pairs if t['scenario']==sc and t['law']==w] for w in ['Huber','Matched']]
                assert len(a)==len(b)==1000 and all(x['trial']==y['trial'] and x['amplitude']==y['amplitude'] for x,y in zip(a,b))
                joint=[[float(q[k+'_until_stop']) for k in ['ia_u','iu2'] for q in (x,y)] for x,y in zip(a,b) if x['success']==y['success']=='1']
            else:
                sub=[r for r in tests if r['scenario']==sc and float(r['clock'])==1.]
                assert len(sub)==1000
                joint=[[float(r[q+'_'+k]) for k in ['ia_u','iu2'] for q in ('H','M')] for r in sub if r['H_ok']==r['M_ok']=='1']
            cols=list(zip(*joint))
            means=list(map(mean,cols))
            summary.append([suite,sc,len(joint),*means,*[100*(1-means[j+1]/means[j]) for j in [0,2]],
                *[sum(t[j+1]>t[j]+1.e-9 for t in joint) for j in [0,2]]])
            print(*summary[-1])
    writer('jacket_effort.csv',['suite','event','both_returned','H_int_abs','M_int_abs','H_int_sq','M_int_sq',
            'pct_abs_saved','pct_sq_saved','matched_higher_abs','matched_higher_sq'],summary)
if __name__=='__main__':run()
