"""Follow-up on one-period-old measurements. Uses new draws and unchanged controller gains."""
from screen import *
design=json.loads(Path(__file__).with_name('age.json').read_text())
draws=np.random.default_rng(design['seed']).uniform(-1,1,(design['trials'],408))
def pair(case,test,label,base,focal):
    n=len(base)
    common=(base[:,0]+focal[:,0])==2
    wins,losses=[int(sum(focal[:,0]-base[:,0]==i)) for i in (1,-1)]
    l,h=binomtest(wins,n).proportion_ci(.975)
    a,b=binomtest(losses,n).proportion_ci(.975)
    row=dict(case=case,test=test,reference=label,n=n,success=int(sum(focal[:,0])),original=int(sum(base[:,0])),
             wins=wins,losses=losses,diff=(wins-losses)/n,low=l-b,high=h-a,both=int(sum(common)))
    gap=focal[common]-base[common]
    for i in (4,6,7,8,9):
        row.update({columns[i]+'_'+key:v for key,v in zip(['diff','lo','hi'],ci(gap[:,i]))})
    row['both_lower']=int(sum(np.all(gap[:,8:10]<-1e-9,axis=1)))
    row['any_higher']=int(sum(np.any(gap[:,8:10]>1e-9,axis=1)))
    return row
if __name__=='__main__':
    pairs=[]
    b=max(csv.DictReader((folder/'tuning.csv').open()),key=lambda r:float(r['score']))
    with gzip.open(folder/'age_trials.csv.gz','wt',newline='') as f:
        w=csv.writer(f);w.writerow(['case','method','predict','trial',*columns])
        for case,z in design['scenarios'].items():
            saved={}
            for label,m,beta in [('Huber',1,.025),('Matched',2,.025),('Physical',4,.025),('Tuned',4,float(b['beta'])),('Retuned',6,.025)]:
                raw,corrected=[run(dict(z,lag=1,predict=pred),draws,m,beta) for pred in (0,1)]
                for p,v in enumerate([raw,corrected]):
                    w.writerows((case,label,p,i,*r) for i,r in enumerate(v))
                saved[label]=corrected
                row=pair(case,'predict-minus-stale',label,raw,corrected);pairs.append(row)
                print(case,label,row['original'],row['success'],flush=True)
            for target in ('Matched','Retuned'):
                for label,v in saved.items():
                    if target!=label:pairs.append(pair(case,target+'-predicted',label,v,saved[target]))
    dump(folder/'age_pairs.csv',pairs)
