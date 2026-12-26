"""Nonlinear CSTR simulations. All times in min, all temperatures in K.
Literature parameters from J.C. Kantor, CBE 30338, Sec. 2.7, Example 2.5 of SEMD.
The tolerances and control experiments are study choices. Not plant settings.
"""
from pathlib import Path
import csv, json
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scalar import scalar_data
from scipy.stats import binomtest
base=Path(__file__).parent
out=base/'data'
out.mkdir(exist_ok=True)
E=72750/8.314
h=50000/(1000*.239)
heat=50000/(100*1000*.239)
def rate(t): return 7.2e10*np.exp(-E/t)
def thermal(t):
    k=rate(t)
    return 350-t+h*k/(1+k)+heat*(300-t)
roots=np.array([brentq(thermal,*z) for z in [(320.,330.),(345.,355.),(365.,375.)]])
ts=roots[1]
cs=1/(1+rate(ts))
k=rate(ts)
s=k*cs*E/ts**2
Ac=np.array([[-1-k,-s],[h*k,-1-heat+h*s]])
Bc=np.array([0.,heat])
vals,vecs=np.linalg.eig(Ac.T)
mu=max(vals)
ell=vecs[:,np.argmax(vals)]/vecs[1,np.argmax(vals)]
L=ell[0]
a=1.9
dt=np.log(a)/mu
b=heat*(a-1)/mu
N=4
beta=.025
limit=5.
periods=100
band=5.
Ad=expm(Ac*dt)
Bd=np.linalg.solve(Ac,(Ad-np.eye(2))@Bc)
assert abs(thermal(ts))<1.e-10 and np.allclose(ell@Ad,a*ell) and np.allclose(ell@Bd,b)
labels=['Huber','Matched','Physical']
def make_law(delta=1.,beta=beta,n=N,mult=a):
    coeff=heat*(mult-1)/mu
    p,K,M,RH,RQ=scalar_data(mult,beta,n,delta,coeff*limit)
    k=np.array([float(v[1]) for v in p])
    d=np.array([float(v[2])*delta for v in p])
    return dict(b=coeff,dt=np.log(mult)/mu,k=k,d=d,K=float(K),M=float(M),RH=float(RH),RQ=float(RQ))
base_law=make_law()
def command(z,which,law=base_law):
    e=np.abs(z)
    if which=='Huber':
        g=law['k'][0]*e
        for u,v in zip(law['k'][1:],law['d'][1:]): g=np.minimum(g,u*e+v)
        g=np.minimum(g,limit*law['b'])
    else:
        g=np.minimum(law['K']*e, law['M'] if which=='Matched' else limit*law['b'])
    return -np.sign(z)*g/law['b']

def rhs(c,t,u,f):
    r=c*rate(t)
    return (1.-c-r,350.+f-t+h*r+heat*(300.+u-t))

def propagate(c,t,u,f,step):
    c1,t1=rhs(c,t,u,f)
    c2,t2=rhs(c+step*.5*c1,t+step*.5*t1,u,f)
    c3,t3=rhs(c+step*.5*c2,t+step*.5*t2,u,f)
    c4,t4=rhs(c+step*c3,t+step*t3,u,f)
    return c+step*(c1+2*c2+2*c3+c4)/6,t+step*(t1+2*t2+2*t3+t4)/6

def simulate(which,scenario,amplitudes,law=base_law,substeps=24,noise=None,full=False):
    """A run terminates at its first substep outside the diagnostic band.
    spike, double and pulse start at equilibrium. jump changes true T initially.
    pulse changes feed temperature during the first interval.
    """
    amp=np.atleast_1d(amplitudes).astype(float)
    c=np.full(amp.shape,cs)
    t=np.full(amp.shape,ts)
    if scenario=='jump':t+=amp
    assert scenario in ('spike','double','jump','pulse')
    dt0=law['dt']
    ds=dt0/substeps
    nbad={'spike':1,'double':2,'jump':0,'pulse':0}[scenario]
    hit=np.full(amp.shape,np.nan)
    peak=np.abs(t-ts)
    use=np.zeros(amp.shape)
    square=np.zeros(amp.shape)
    count=np.zeros(amp.shape,dtype=int)
    tracks=[]
    for j in range(periods):
        live=np.flatnonzero(np.isnan(hit))
        if not len(live):break
        z=L*(c[live]-cs)+t[live]-ts
        sensed=z+(amp[live] if j<nbad else 0.)
        if noise is not None:sensed+=noise[j,live]
        u=command(sensed,which,law)
        assert np.max(np.abs(u))<=limit+1e-10
        if full:
            tracks.extend([[int(i),j,j*dt0,c[i],t[i],z[m],sensed[m],u[m]] for m,i in enumerate(live)])
        f=amp[live] if (scenario=='pulse' and j==0) else np.zeros(len(live))
        for part in range(substeps):
            if not len(live):break
            c[live],t[live]=propagate(c[live],t[live],u,f,ds)
            use[live]+=ds*np.abs(u)
            square[live]+=ds*u*u
            mag=np.abs(t[live]-ts)
            peak[live]=np.maximum(peak[live],mag)
            exited=mag>=band
            if exited.any():
                hit[live[exited]]=j*dt0+(part+1)*ds
                if full:
                    tracks.extend([[int(i),j+(part+1)/substeps,hit[i],c[i],t[i],L*(c[i]-cs)+t[i]-ts,np.nan,np.nan] for i in live[exited]])
                live=live[~exited]
                u=u[~exited]
                f=f[~exited]
        on=(np.abs(t[live]-ts)<=.1)&(np.abs(c[live]-cs)<=.001)
        count[live]=np.where(on,count[live]+1,0)
    if full:
        tracks.extend([[int(i),periods,periods*dt0,c[i],t[i],L*(c[i]-cs)+t[i]-ts,np.nan,np.nan] for i in np.flatnonzero(np.isnan(hit))])
    assert np.all(np.isfinite(t)) and np.all(c>0)
    return dict(exit_time=hit,peak=peak,ia_u=use,iu2=square,final_c=c,final_t=t,
                success=(count>=10)&np.isnan(hit),tracks=tracks)
def writer(name,head,rows):
    with (out/name).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(head);w.writerows(rows)

def metadata():
    props=dict(roots=roots.tolist(),T=ts,c=cs,Ac=Ac.tolist(),Bc=Bc.tolist(),ell=ell.tolist(),
        eigenvalues=vals.tolist(),dt=dt,dt_s=dt*60,Ad=Ad.tolist(),Bd=Bd.tolist(),b=b,
        primary={k:v for k,v in base_law.items() if k not in ('k','d')},jacket_cap=base_law['M']/b)
    (out/'plant.json').write_text(json.dumps(props,indent=2)+'\n')
    print(json.dumps(props,indent=2))
def pilot():
    amps=[-1.,1.]
    rows=[]; tr=[]
    for s in ['spike','jump','pulse','double']:
        for which in labels:
            res=simulate(which,s,amps,full=True)
            for i,amp in enumerate(amps):
                rows.append([s,amp,which,res['success'][i],res['exit_time'][i],res['peak'][i],res['final_t'][i]-ts,res['final_c'][i]-cs,res['ia_u'][i]])
            tr.extend([[s,amps[m[0]],which,*m[1:]] for m in res['tracks']])
    writer('reactor_cases.csv',['scenario','amplitude','law','returned','first_band_exit_min','peak_abs_T_error_K_until_stop','final_T_error_K','final_c_error_mol_L','integral_abs_coolant_deviation_K_min_until_stop'],rows)
    writer('reactor_trajectories.csv',['scenario','amplitude','law','sample','time_min','c','T','mode','sensed','coolant_offset'],tr)
    for row in rows:print(*row[:3],*['%.6g'%v for v in row[3:]])
if __name__=='__main__':metadata();pilot()
