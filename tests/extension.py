"""Independent FMI checks for aged samples and residual cancellation."""
from screen import *
from reactor import make_law,command,L,b
from supervisor import Reactor,TS,CS,DT
rows=[]
tuned=float(max(csv.DictReader((folder/'tuning.csv').open()),key=lambda r:float(r['score']))['beta'])
for labelseed,seed in [('age',3824917),('residual',7543218),('filtered',9716348)]:
    cases=json.loads(Path('Software_in_the_Loop_Platform',('age' if labelseed=='age' else 'bias')+'.json').read_text())['scenarios']
    draws=np.random.default_rng(seed).uniform(-1,1,(3,408))
    for case,v in cases.items():
        z={**spec['base'],**({} if labelseed=='age' else spec['scenarios'][case]),**v}
        if labelseed=='age':z.update(lag=1,predict=1)
        else:z.update(estimate=.1671125,smooth=.25 if labelseed=='filtered' else 1.)
        for m,beta,label in [(1,.025,'Huber'),(2,.025,'Matched'),(4,.025,'Physical'),(4,tuned,'Tuned'),(6,.025,'Retuned')]:
            ref=run(z,draws,m,beta)
            law=make_law(beta=beta)
            for i,d in enumerate(draws):
                prev=old=est=streak=0;hit=False
                with Reactor(T=TS+z['jump']*d[0],tau_j=z.get('tau_j',0),tau_s=z.get('tau_s',0),rate=z.get('rate',1e6),
                             ua=1+z.get('ua',0)*d[3],kin=1+z.get('kin',0)*d[4],tol=1e-12) as plant:
                    w=plant.read()
                    for k,q in enumerate(d[8:].reshape(100,4)):
                        dt=DT*(1+z.get('jitter',0)*q[2])
                        obs=w['T_m']-TS+L*(w['c_m']-CS+z.get('nc',0)*q[1])+z.get('nt',0)*q[0]+z.get('bias',0)*d[2]+(0 if k else z.get('spike',0)*d[1])
                        y=obs
                        if k:
                            predicted=old*1.9+b*prev
                            if labelseed=='age':y=predicted
                            else:
                                innovation=max(-.1671125,min(.1671125,y-predicted))
                                est=(1-z['smooth'])*est+z['smooth']*innovation
                        old=obs
                        raw=-(1.9-1/1.9)*y if m==6 else b*command(y,label,law)
                        cap=(5*b if m==4 else .334225)-abs(est)
                        cmd=(max(-cap,min(cap,raw))-est)/b
                        if (1+q[3])/2<z.get('loss',0):cmd=prev
                        delay=z.get('delay',0)
                        for dur,applied in [(delay,prev),(dt-delay,cmd)]:
                            n=int(np.ceil(48*dur/dt))
                            for _ in range(n):
                                w=plant.step(applied,dur/n,0 if k else z.get('feedT',0)*d[5],0 if k else z.get('feedC',0)*d[6])
                                if abs(w['T']-TS)>=5:hit=True;break
                            if hit:break
                        if hit:break
                        prev=cmd
                        streak=streak+1 if abs(w['T']-TS)<=.1 and abs(w['c']-CS)<=.001 else 0
                rows.append(dict(experiment=labelseed,case=case,method=label,id=i,T_diff=abs(w['T']-ref[i,-1]),
                     agree=int(hit==ref[i,1] and (not hit and streak>=10)==ref[i,0])))
dump(folder/'followup_fmi.csv',rows)
print('Follow-up agreements',sum(r['agree'] for r in rows),'of',len(rows))
