"""Reproduce the scalar Huber MPC calculations, plus independent direct solves.
Start with python run_all.py from the project root. See README.md.
The script writes CSV and JSON files to the current working directory.
"""
from fractions import Fraction as F
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

def facets(a, beta, N):
    """Uncapped positive command magnitude for delta=1, ordered by left endpoint.
    Entries are (left endpoint, slope, intercept). Fraction inputs give exact output.
    The Huber derivative adds a kink at the successor state 1, at most one per step.
    """
    p = [(F(0), F(0), F(0))]
    for _ in range(N):
        new = []
        for j, (start,k,d) in enumerate(p):
            starts = [start]
            if start < 1 and (j+1 == len(p) or p[j+1][0] > 1):
                starts.append(F(1))
            for y in starts:
                v = a*k + (beta if y < 1 else 0)
                w = a*d + (beta if y >= 1 else 0)
                new.append((((1+v)*y+w)/a, a*v/(1+v), w/(1+v)))
        p = new
    assert len(p) <= N+1
    return p

def scalar_data(a, beta, N, delta, U):
    p = facets(a,beta,N)
    K = p[0][1]
    assert p[-1][1] == 0
    M = min(U, delta*p[-1][2])
    if K <= a-1:
        return p, K, M, F(0), F(0)
    RH = min([U/(a-1)] + [d*delta/(a-1-k) for _,k,d in p if k < a-1])
    return p, K, M, RH, M/(a-1)

def correction(x,p,delta,U):
    v = min([U] + [k*abs(x)+d*delta for _,k,d in p])
    return -v if x < 0 else v

def threshold_interval(a,b,N,U,X,V,W,eta,X0):
    """For one arbitrary reading from |x|<=X0 and ordinary invariance on [-X,X]."""
    assert 0 <= V < X and 0 <= X0 <= X
    p = facets(a,b,N)
    T = (a+eta-1)*X+W
    H = X-(a+eta)*X0-W
    if min(U,p[0][1]*(X-V)) < T or H <= 0:
        return None
    lo = max([F(0)]+[(T-k*(X-V))/d for _,k,d in p if d>0])
    hi = H/p[-1][2] if H<U else float('inf')
    return T,H,lo,hi,lo<=hi

def direct_scalar(a,b,N,delta,U,x,quadratic=False):
    """Solve the original control sequence problem, with no Bellman reduction."""
    i = np.arange(N)
    G = np.tril(a**(i[:,None]-i[None,:]))
    f = x*a**(i+1)
    def obj(u):
        y = f + G@u
        s = y if quadratic else np.clip(y,-delta,delta)
        return float(b*s@(y-0.5*s)+0.5*u@u), u+b*G.T@s
    # Convex and strongly convex in the input sequence due to its unit input weight.
    res = minimize(obj,np.zeros(N),jac=True,method='L-BFGS-B',
                   bounds=[(-U,U)]*N,options={'gtol':1.e-11,'ftol':1.e-15,'maxiter':1500,'maxls':60})
    u = res.x
    err = np.linalg.norm(u-np.clip(u-obj(u)[1],-U,U),np.inf)
    if err>2e-6:
        raise RuntimeError((res.message,err,a,b,N,delta,U,x))
    return u[0],err

def write_csv(path,header,rows):
    with open(path,'w',newline='',encoding='utf-8') as f:
        out=csv.writer(f)
        out.writerow(header)
        out.writerows(rows)

def demo():
    a,b,N,delta,U=F(19,10),F(1,40),4,F(1),F(1)
    p,K,M,RH,RQ=scalar_data(a,b,N,delta,U)
    assert RH < M < RQ
    print('Reference facets (left endpoint, slope, intercept)')
    for row in p: print(*row)
    write_csv('facets.csv',['left','slope','intercept'],p)
    x=z=F(0)
    rows=[]
    maxerr=0
    for t in range(61):
        y=F(-1) if t==0 else x
        v=F(-1) if t==0 else z
        h=-correction(y,p,delta,U)
        q=-max(-M,min(M,K*v))
        rows.append([t,float(x),float(z),float(h),float(q)])
        if t<=9:
            for arg,cap,u,quad in [(y,U,h,False),(v,M,q,True)]:
                raw,err=direct_scalar(float(a),float(b),N,1.,float(cap),float(arg),quad)
                maxerr=max(maxerr,abs(raw-float(u)))
        x=a*x+h
        z=a*z+q
    write_csv('single_spike.csv',['time','state_H','state_Q','input_H','input_Q'],rows)
    assert maxerr < 2.e-6
    print('First 10 steps, t, x_H, x_Q, u_H, u_Q')
    for row in rows[:10]:print(*row)
    return dict(local_gain=float(K),first_move_cap=float(M),RH=float(RH),RQ=float(RQ),
                relative_radius_loss=float(1-RH/RQ),RH_exact=str(RH),RQ_exact=str(RQ),
                check_first_10_steps_error=float(maxerr),x10_H=rows[10][1],x10_Q=rows[10][2])

def grid():
    # All inputs here are rational, including decimal values. No tolerance defines a tie.
    weights=sorted([F(1)]+[F(m,2*10**j) for m in (2,3,4,5,6,8,10,12,14,16,18) for j in range(1,6)])
    rows=[]
    for i in range(11,20):
        a=F(i,10)
        for N in range(1,11):
            for b in weights:
                p,K,M,RH,RQ=scalar_data(a,b,N,F(1),float('inf'))
                assert M == b*sum(a**j for j in range(N))
                assert RH <= RQ
                ok = K>a-1
                if ok:
                    assert M<RQ
                    assert a*RH-correction(RH,p,F(1),float('inf'))==RH
                rows.append([float(a),N,float(b),float(K),float(M),float(RH),float(RQ),
                             int(ok),int(ok and RH<RQ),int(ok and RH<=M<RQ)])
    write_csv('parameter_grid.csv',['a','N','beta','K','M','RH','RQ','locally_stable',
                                    'smaller_RH','spike_can_defeat_H_only'],rows)
    return dict(total=len(rows),stable=sum(row[-3] for row in rows),smaller=sum(row[-2] for row in rows),
                single_spike_separations=sum(row[-1] for row in rows),
                by_a={str(i/10):[sum(r[j] for r in rows if r[0]==i/10) for j in (-3,-2,-1)]
                      for i in range(11,20)})

def independent_checks():
    rng=np.random.default_rng(713)
    errors, residuals=[],[]
    for _ in range(300):
        a=float(rng.uniform(1.01,1.95))
        b=float(10**rng.uniform(-2.5,0.1))
        N=int(rng.integers(1,7))
        d=float(rng.uniform(.15,2.0))
        U=float(10**rng.uniform(-1.2,.4))
        x=float(rng.uniform(-1.75,1.75))
        p,K,M,_,_=scalar_data(a,b,N,d,U)
        for quad in [False,True]:
            cap = M if quad else U
            formula = -np.clip(K*x,-M,M) if quad else -correction(x,p,d,U)
            direct,err = direct_scalar(a,b,N,d,float(cap),x,quad)
            errors.append(abs(direct-float(formula)))
            residuals.append(err)
    assert max(errors)<2.e-6
    return dict(solves=len(errors),max_abs_first_move_error=float(max(errors)),
                max_projected_gradient=float(max(residuals)))

def design():
    res=[]
    for X0 in [F('0.05'),F('0.10')]:
        T,H,lo,hi,ok=threshold_interval(F('1.5'),F('.025'),5,F(1),F('.5'),
                                       F('.02'),F('.01'),F('.03'),X0)
        res.append(dict(X0=float(X0),required=float(T),ceiling=float(H),
                        min_delta=float(lo),max_delta=float(hi),feasible=ok))
    return res

if __name__=='__main__':
    summary=dict(demo=demo(),design=design(),checks=independent_checks(),grid=grid())
    data=json.dumps(summary,indent=2)
    Path('results.json').write_text(data+'\n',encoding='utf-8')
    print(data)
