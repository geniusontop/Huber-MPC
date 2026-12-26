from pathlib import Path
import subprocess,sys,json,math,numpy as np
from Software_in_the_Loop_Platform.supervisor import Lab,TS
from scalar import scalar_data,correction,direct_scalar
from reactor import b,command
rng=np.random.default_rng(761)
cases=[];answers=[];direct=[]
for a,beta,n,d,U in [(1.9,.025,4,1.,5*b),(1.9,.025,4,.231/.334225,5*b),(2.,2.,2,1.,6.),(1.9,.025,4,1.,.26)]:
    lines,K,M,rh,rq=scalar_data(a,beta,n,d,U)
    pts=[float(y*d) for y,k,h in lines]+[M/K,U/K,rh,rq,3.]
    pts.extend((U-d*h)/k for y,k,h in lines if k and U>d*h)
    points=np.unique([s*(x+dy) for x in pts for dy in (-1e-10,0.,1e-10) for s in (1,-1)])
    for i,z in enumerate([*points,*rng.uniform(-6,6,300),-1.e6,1.e6]):
        for mode in range(6):
            quad=mode>=2
            bound=float(M if mode in (2,5) else U)
            expected=-np.clip(K*z,-bound,bound) if quad else -correction(z,lines,d,U)
            if i<len(points)+35 and abs(z)<10 and mode in (1,2,4):
                raw,res=direct_scalar(a,beta,n,d,bound,z,quad)
                direct.append(abs(expected-raw))
            if U==5*b and d==1.:
                assert abs(b*command(z,['Huber','Huber','Matched','Physical','Physical','Matched'][mode])-expected)<1e-12
            cases.append(f'{mode} {a} {beta} {n} {d} {U} {z}\n')
            answers.append(expected)
out=subprocess.check_output(['build/controller','test'],input=''.join(cases),text=True)
errors=abs(np.array(answers)-np.fromstring(out,sep=' ')).reshape(-1,6)
assert errors.max()<2e-9 and max(direct)<2e-6
with Lab() as lab:
    lab.reset()
    r=lab.step(0,1,event='spike',amp=1.)
    assert r['status']=='ok' and abs(r['cmd']+.5044482536641268)<1e-10
    lab.sock.settimeout(.5)
    def probe(seq):
        lab.sock.send(f'M1 {seq} 1 2 {TS} .5'.encode())
        return lab.sock.recv(512).decode().split()[-1]
    assert probe(0)=='duplicate' and probe(-1)=='stale'
    drop=lab.step(1,2,loss=1.)
    assert drop['status']=='dropped' and r['cmd']==drop['cmd']
    assert lab.step(2,2)['gap']==1
    assert lab.step(3,2,timeout=0.)['status']=='timeout'
    assert lab.step(4,2)['status']=='ok'
    def trajectory():
        lab.reset(tau_j=2.,tau_s=1.)
        return [lab.step(i,2,event='spike',amp=-.4,noise=.005,delay=.35,loss=.01,jitter=.03)['T_end'] for i in range(60)]
    assert trajectory()==trajectory()
report=dict(commands=len(answers),max_abs_error_by_mode=errors.max(axis=0).tolist(),independent_scipy=len(direct),max_direct_error=float(max(direct)))
print(report);Path('results/commands.json').write_text(json.dumps(report,indent=2)+'\n')
# Retuning is independent of the original local gain. Test its one-move realization.
x=np.r_[np.linspace(-.5,.5,2001),-1e6,1e6]
inputs=''.join(f'6 1.9 .025 4 1 {5*b} {v}\n' for v in x)
u=np.fromstring(subprocess.check_output(['build/controller','test'],text=True,input=inputs),sep=' ')
assert np.allclose(u,np.clip(-(1.9-1/1.9)*x,-.334225,.334225),rtol=0,atol=1e-14)
for z,v in zip(x[::40],u[::40]):
    raw,_=direct_scalar(1.9,1.9**2-1,1,1.,.334225,z,quadratic=True)
    assert abs(v-raw)<1e-7
with Lab() as lab:
    def check_prediction(enabled):
        lab.reset(T=TS+.25)
        return [lab.step(k,6,lag=1,predict=enabled,amp=.25) for k in range(100)]
    stale,forecast=check_prediction(False),check_prediction(True)
    for k in range(1,100):
        row=forecast[k];p=forecast[k-1]
        z=1.9*(row['Tm']-TS+43.361222047957554*(row['cm']-.498885472298941))+b*p['cmd']
        assert abs(row['cmd']-np.clip(-(1.9-1/1.9)*z,-.334225,.334225)/b)<1e-12
    assert forecast[-1]['streak']>=10 and stale[-1]['streak']<10
