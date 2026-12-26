"""Exact scalar cap formula and its use as a design rule on the nonlinear reactor."""
import numpy as np
import json
from reactor import base_law, make_law, heat, b, a, out, writer, simulate, ts, labels
from fractions import Fraction as F
from scalar import scalar_data, facets, correction
def S(x,n):return sum(x**i for i in range(n))
def peak(s,K,V,W,X,X0,d,h,U):
    t=s-K
    noise=W+K*V
    assert 0<t<1 and d>=1 and X>X0>=V and s>1
    if t**d*X+noise*S(t,d)>X0:
        raise ValueError('Even the unsaturated gain cannot meet this deadline')
    pieces=[ W+(s**j*X-(X0-noise*S(t,d-j))/t**(d-j))/S(s,j) for j in range(1,d+1)]
    lo=max(pieces)
    hi=min(U,(X-s**h*X0)/S(s,h)-W)
    return lo,hi,pieces.index(lo)+1
def radius(s,K,V,W,x,d,M):
    for _ in range(d):x=s*x+W-min(M,K*(x-V))
    return x
def verify():
    results={}
    # Exact rational checks for the two-bad-sample design and the sizing example
    for i,(aa,bb,n,v,w,eta,x,x0,d,h) in enumerate([('1.2','.09',5,'.004','.004','.01','.5','.05',14,2),
                 ('1.9','.025',4,'0','0','0','.25','.01',60,1)]):
        aa,bb,v,w,eta,x,x0=map(F,[aa,bb,v,w,eta,x,x0])
        K=facets(aa,bb,n)[0][1]
        s=aa+eta
        lo,hi,j=peak(s,K,v,w,x,x0,d,h,F(1))
        assert lo<hi and radius(s,K,v,w,x,d,lo)==x0 and radius(s,K,v,w,x,d,lo-F(1,10**10))>x0
        assert s**h*x0+S(s,h)*(hi+w)==x
        results[str(i)]=dict(min_cap=float(lo),max_cap=float(hi),j=j,return_at_max=float(radius(s,K,v,w,x,d,hi)))
    rng=np.random.default_rng(88919)
    num=0; worst=0
    # Independent one-dimensional bisection on the propagated worst-case radius.
    for _ in range(3000):
        s=rng.uniform(1.01,1.95);K=s-rng.uniform(.10,.96)
        X=rng.uniform(.25,1.5);X0=X*rng.uniform(.04,.5)
        v,w=rng.uniform(0.,.005,size=2)
        d=int(rng.integers(3,26))
        try:lo,hi,j=peak(s,K,v,w,X,X0,d,1,10.)
        except ValueError:continue
        l,r=0.,K*X
        # Stop the recurrence after reaching the target. If feasible, X0 is invariant.
        for i in range(55):
            m=(l+r)/2
            if radius(s,K,v,w,X,d,m)<=X0:r=m
            else:l=m
        worst=max(worst,abs(lo-r));num+=1
    assert worst<1.e-10
    results['random']={'count':num,'max_error':worst}
    (out/'peak.json').write_text(json.dumps(results,indent=2)+'\n')
    print(results,flush=True)
def application():
    configs=[(.25,.01,60),(.35,.01,65),(.36,.005,75),(.30,.01,55),(.25,.005,70),(.25,.005,60)]
    runs=[];summary=[]
    for case,(X,X0,d) in enumerate(configs):
        lo,hi,j=peak(a,base_law['K'],0.,0.,X,X0,d,1,5*b)
        for cap_key,M in [('minimum',lo),('maximum',hi)]:
            law=make_law(M/base_law['M'])
            assert abs(law['M']-M)<1.e-12
            for sc,amp in [('spike',1.),('jump',X),('pulse',X*heat/b)]:
                grid=np.linspace(-amp,amp,201)
                for lab in labels:
                    if lab=='Physical' and cap_key=='minimum':continue
                    res=simulate(lab,sc,grid,law,full=True)
                    mode_max=np.zeros(len(grid))
                    command_max=np.zeros(len(grid))
                    reached=np.full(len(grid),np.nan)
                    # For a pulse or bad measurement, start the d-step clock after interval zero.
                    offset=int(sc!='jump')
                    for i,k,t,c,T,z,sensed,u in res['tracks']:
                        if k>=offset and k<=d+offset:mode_max[i]=max(mode_max[i],abs(z))
                        if np.isfinite(u):command_max[i]=max(command_max[i],abs(u))
                        if k==d+offset:reached[i]=abs(z)
                    passes=(mode_max<=X+1.e-10)&(reached<=X0+1.e-10)
                    summary.append([case,X,X0,d,cap_key,M,lab,sc,sum(res['success']),sum(passes),max(command_max)])
                    if case==0:
                        print(*summary[-1],flush=True)
                        for i,val in enumerate(grid):
                            runs.append([cap_key,M,lab,sc,val,int(res['success'][i]),int(passes[i]),mode_max[i],reached[i],command_max[i]])
    writer('design_summary.csv',['case','X','X0','d','endpoint','M_for_pair','law','event','return_at_100','mode_test','max_jacket_offset'],summary)
    writer('design_detail.csv',['endpoint','M_for_pair','law','event','amplitude','return_at_100','mode_test','max_mode_until_d_or_stop','abs_mode_at_deadline','max_jacket_offset'],runs)
if __name__=='__main__':
    verify()
    application()
