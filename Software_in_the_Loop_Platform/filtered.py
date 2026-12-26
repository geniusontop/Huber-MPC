"""Fixed four-sample smoothing follow-up on previously specified cases and a fresh seed."""
from age import pair
from screen import *
design=json.loads(Path(__file__).with_name('bias.json').read_text())
draws=np.random.default_rng(9716348).uniform(-1,1,(design['trials'],408))
pairs=[]
b=max(csv.DictReader((folder/'tuning.csv').open()),key=lambda r:float(r['score']))
with gzip.open(folder/'filtered_trials.csv.gz','wt',newline='') as f:
    w=csv.writer(f);w.writerow(['case','method','rule','trial',*columns])
    for case,z in design['scenarios'].items():
        config={**spec['scenarios'][case],**z}
        saved={}
        for label,m,beta in [('Huber',1,.025),('Matched',2,.025),('Physical',4,.025),('Tuned',4,float(b['beta'])),('Retuned',6,.025)]:
            raw,immediate,smooth=[run(dict(config,estimate=cap,smooth=s),draws,m,beta)
                                   for cap,s in [(0,0),(design['bound'],0),(design['bound'],.25)]]
            for p,v in zip(['none','immediate','filtered'],[raw,immediate,smooth]):
                assert v[:,5].max() <= (5 if m==4 else .334225/.6625555695203866)+1e-9
                w.writerows((case,label,p,i,*r) for i,r in enumerate(v))
            saved[label]=smooth
            pairs.extend([pair(case,'filtered-minus-raw',label,raw,smooth),
                          pair(case,'filtered-minus-immediate',label,immediate,smooth)])
            print(case,label,*[int(r[:,0].sum()) for r in [raw,immediate,smooth]],flush=True)
        for target in ('Matched','Retuned'):
            for label,v in saved.items():
                if target!=label:pairs.append(pair(case,target+'-filtered',label,v,saved[target]))
dump(folder/'filtered_pairs.csv',pairs)
