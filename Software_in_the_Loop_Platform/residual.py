"""Independent sensitivity follow-up. No gain tuning with this seed."""
from age import pair
from screen import *
design=json.loads(Path(__file__).with_name('bias.json').read_text())
draws=np.random.default_rng(design['seed']).uniform(-1,1,(design['trials'],408))
bound=design['bound']
assert 0<bound<.334225
pairs=[]
b=max(csv.DictReader((folder/'tuning.csv').open()),key=lambda r:float(r['score']))
with gzip.open(folder/'residual_trials.csv.gz','wt',newline='') as f:
    w=csv.writer(f);w.writerow(['case','method','estimate','trial',*columns])
    for case,z in design['scenarios'].items():
        assert case in spec['scenarios']
        config={**spec['scenarios'][case],**z}
        saved={}
        for label,m,beta in [('Huber',1,.025),('Matched',2,.025),('Physical',4,.025),('Tuned',4,float(b['beta'])),('Retuned',6,.025)]:
            raw,corrected=[run(dict(config,estimate=cap),draws,m,beta) for cap in (0,bound)]
            for p,v in enumerate([raw,corrected]):
                assert v[:,5].max() <= (5 if m==4 else .334225/.6625555695203866)+1e-9
                w.writerows((case,label,p,i,*r) for i,r in enumerate(v))
            saved[label]=corrected
            row=pair(case,'cancel-minus-raw',label,raw,corrected);pairs.append(row)
            print(case,label,row['original'],row['success'],flush=True)
        for target in ('Matched','Retuned'):
            for label,v in saved.items():
                if target!=label:pairs.append(pair(case,target+'-corrected',label,v,saved[target]))
dump(folder/'residual_pairs.csv',pairs)
