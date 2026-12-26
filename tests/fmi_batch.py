"""Additional, small FMI replay of preselected MC cases; compare endpoint flags."""
import math
from screen import spec,run
import numpy as np
from supervisor import Reactor,CS,TS,DT,dump
from reactor import command,L
out=[]
draws=np.random.default_rng(spec['seed']).uniform(-1,1,(4,408))
for name,z in spec['scenarios'].items():
    cfg={**spec['base'],**z}
    for i,law in zip([1,2,4,6],['Huber','Matched','Physical','Retuned']):
        ref=run(z,draws,i)
        for idx,d in enumerate(draws):
            prev=0;streak=0;hit=False;old=0
            with Reactor(T=TS+cfg['jump']*d[0],ua=1+z.get('ua',0)*d[3],kin=1+z.get('kin',0)*d[4],
                         tau_s=z.get('tau_s',0),tau_j=z.get('tau_j',0),rate=z.get('rate',1e6),tol=1e-12) as plant:
                v=plant.read()
                for k,q in enumerate(d[8:].reshape(100,4)):
                    delta=DT*(1+z.get('jitter',0)*q[2])
                    err=(z.get('spike',0)*d[1] if k<z.get('burst',1) else 0)+z.get('bias',0)*d[2]+z.get('nt',0)*q[0]
                    y=v['T_m']-TS+L*(v['c_m']-CS+z.get('nc',0)*q[1])+err
                    sensed=old if k and z.get('lag') else y
                    u=command(sensed,law) if i!=6 else -np.clip((1.9-1/1.9)*sensed,-.334225,.334225)/.6625555695203866
                    if (1+q[3])/2<z.get('loss',0):u=prev
                    old=y
                    delay=z.get('delay',0)
                    for dur,cmd in [(delay,prev),(delta-delay,u)]:
                        n=math.ceil(48*dur/delta)
                        for j in range(n):
                            v=plant.step(cmd,dur/n,0 if k else z.get('feedT',0)*d[5],0 if k else z.get('feedC',0)*d[6])
                            if abs(v['T']-TS)>=5:hit=True;break
                        if hit:break
                    if hit:break
                    prev=u
                    streak=streak+1 if abs(v['T']-TS)<=.1 and abs(v['c']-CS)<=.001 else 0
            out.append(dict(case=name,trial=idx,law=law,match=int((streak>=10 and not hit)==ref[idx,0] and hit==ref[idx,1]),T_diff=abs(v['T']-ref[idx,12])))
dump('results/sensitivity/fmi_subset.csv',out)
print('FMI subset',sum(r['match'] for r in out),len(out),max(r['T_diff'] for r in out))
