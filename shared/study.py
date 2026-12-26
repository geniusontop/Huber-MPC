"""Two equally unstable coordinates with a single input budget. No baseline imports."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = os.environ['MKL_NUM_THREADS'] = '1'
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, LinearConstraint

A, N, P = 1.9, 4, 0.5
CASES = [(0.025, 1.5), (0.025, 1.), (0.08, 1.), (0.08, 0.5), (0.08, 0.75)]
TOL = 1e-8
GRID = 200
OUT = Path(__file__).resolve().parent/'data'
times = np.arange(N)
F = A**(times + 1)
G = np.tril(A**(times[:, None]-times))
RADIUS = P/(A-1)
TRAFO = np.array([[1.,1.],[1.,-1.]])


def project(u):
    # In 2D the 1-norm equals max(|u1+u2|, |u1-u2|).
    # The two transformed axes are orthogonal, with scale sqrt(2).
    return (np.clip(u.reshape(-1, 2) @ TRAFO, -P, P) @ (TRAFO*.5)).reshape(u.shape)


class Problem:
    def __init__(self, beta, delta):
        self.beta, self.delta = beta, delta
        self.alpha = 2/(2+beta*np.linalg.norm(G,2)**2)
        p = np.linalg.solve(np.eye(N)+beta*G.T@G, beta*G.T@F)
        self.K = float(p[0])
        self.rho = A-self.K
        assert A-1<self.K<=A-1/A
        self.linear = min(delta/np.max(abs(F-G@p)), P/np.max(abs(p)))
        self.iterations = 0
        self.residual = 0.

    def solve(self, x):
        # Variables are the signed corrections v=-u, dimension batch x N x 2.
        y0 = F[None, :, None]*x[:, None, :]
        v = np.zeros_like(y0)
        for i in range(400):
            y = y0 - G@v
            g = v - self.beta*(G.T@np.clip(y,-self.delta,self.delta))
            nxt = project(v-self.alpha*g)
            res = abs(nxt-v).max()/self.alpha
            if res<1e-13:
                self.iterations = max(self.iterations,i+1)
                self.residual = max(self.residual,float(res))
                return v, y
            v = nxt
        raise ArithmeticError('Insufficient projected-gradient accuracy')


def trial(pr, x0, huber):
    n = len(x0)
    x = x0.copy()
    l1 = np.zeros(n)
    l2 = np.zeros(n)
    status = np.full(n, 'unresolved', dtype='<U10')
    steps = np.zeros(n,dtype=int)
    active, future, nonlinear, dual, dual_now = np.zeros((5,n),dtype=bool)
    actions = []
    local = pr.linear if huber else P/pr.K
    for _ in range(100):
        radius = abs(x).sum(axis=1)
        todo = status=='unresolved'
        returned = todo & (radius < local-1e-12)
        outside = todo & (radius > RADIUS+1e-12)
        status[returned], status[outside] = 'returned', 'outside'
        l1[returned] += pr.K * radius[returned] / (1-pr.rho)
        l2[returned] += pr.K**2 * (x[returned]**2).sum(axis=1) / (1-pr.rho**2)
        todo = status=='unresolved'
        if not todo.any():
            break
        if huber:
            plan, pred = pr.solve(x[todo])
            future[todo] |= (abs(plan[:,1:]).sum(axis=2)>=P-1e-10).any(axis=1)
            multiplier = abs(plan-pr.beta*(G.T@np.clip(pred,-pr.delta,pr.delta))).max(axis=2)
            dual[todo] |= (multiplier[:,1:]>1e-9).any(axis=1)
            dual_now[todo] |= multiplier[:,0]>1e-9
            nonlinear[todo] |= (abs(pred)>pr.delta+1e-10).any(axis=(1,2))
            v = plan[:,0]
        else:
            v = project(pr.K*x[todo])
        assert (abs(v).sum(axis=1)<=P+1e-12).all()
        active[todo] |= abs(v).sum(axis=1)>=P-1e-10
        l1[todo] += abs(v).sum(axis=1)
        l2[todo] += (v**2).sum(axis=1)
        steps[todo] += 1
        # Continue all returned paths geometrically for paired prefix checks.
        applied = np.zeros_like(x)
        applied[todo] = v
        recovered = status=='returned'
        applied[recovered] = pr.K*x[recovered]
        actions.append(applied)
        x = A*x-applied
        x[status=='outside'] = 0.
    l1[status!='returned'] = l2[status!='returned'] = np.nan
    # One more local move identifies any tail mismatch.
    actions.append(pr.K*x)
    assert (dual<=future).all() and (dual_now<=active).all()
    return dict(status=status, steps=steps, hit=active, future=future, nonlinear=nonlinear,
                dual_future=dual, dual_now=dual_now,
                J1=l1,J2=l2), np.stack(actions)


def check(pr, x):
    # Independent direct state recursion, finite-difference SLSQP, four
    # signed linear inequalities per stage. Full states and signs tested.
    rng = np.random.default_rng(1947)
    tests = np.vstack([x[rng.integers(len(x),size=16)],rng.uniform(-1,1,(16,2)),
                       [[.277,.277],[.35,.205],[.555,0],[0.,0.]]])
    lp = np.kron(np.eye(N), np.array([[1,1],[1,-1],[-1,1],[-1,-1]]))
    bounds = LinearConstraint(lp, -np.inf, P)
    err = 0.
    for z,plan in zip(tests,pr.solve(tests)[0]):
        def objective(u):
            cost = .5*(u@u)
            w = z
            for v in u.reshape(-1,2):
                w = A*w-v
                cost += pr.beta*np.sum(w**2-np.maximum(abs(w)-pr.delta,0)**2)/2
            return cost
        r = minimize(objective,np.zeros(N*2),constraints=[bounds],method='SLSQP',
                     jac='3-point',options=dict(ftol=1e-13, maxiter=300))
        assert r.success, r.message
        err = max(float(abs(plan.ravel()-r.x).max()),err)
    assert err<1e-6
    return err


def summarize(beta,delta,x,writer):
    pr = Problem(beta,delta)
    h,u = trial(pr,x,True)
    q,v = trial(pr,x,False)
    ok = h['status']=='returned'
    assert np.all(q['status']=='returned')
    # Extend the shorter action log with the exact common decay ratio.
    def extend(y, size):
        n = size-len(y)
        return np.concatenate([y, y[-1:]*pr.rho**np.arange(1,n+1)[:,None,None]])
    size = max(len(u),len(v))
    u,v = extend(u,size)[:,ok],extend(v,size)[:,ok]
    diff = abs(u-v).max(axis=(0,2))
    bigger = (abs(v).sum(axis=2)-abs(u).sum(axis=2)).cumsum(axis=0).max(axis=0)
    bigger2 = ((v**2-u**2).sum(axis=2)).cumsum(axis=0).max(axis=0)
    fields = {f'{group}_{key}':data for group,d in [('H',h),('Q',q)] for key,data in d.items()}
    for k,data in [('max_action_gap',diff),('max_prefix_Q_minus_H_abs',bigger),
                   ('max_prefix_Q_minus_H_sq',bigger2)]:
        fields[k] = np.full(len(ok),np.nan)
        fields[k][ok] = data
    if (beta,delta)==CASES[0]:
        writer.writerow(['beta','delta','x','y',*fields])
    for i,(a,b) in enumerate(x):
        writer.writerow([beta,delta,a,b,*[data[i] for data in fields.values()]])
    count = lambda a:int(np.count_nonzero(a))
    d1,d2 = (h[k][ok]-q[k][ok] for k in ['J1','J2'])
    both = ok & h['hit'] & q['hit']
    stat = dict(beta=beta,delta=delta,K=pr.K,linear_limit=float(pr.linear),
                total=len(ok),H_returns=count(ok),H_outside=count(h['status']=='outside'),
                H_unresolved=count(h['status']=='unresolved'),Q_returns=count(q['status']=='returned'),
                H_max_steps=int(h['steps'].max()),Q_max_steps=int(q['steps'].max()),
                common_H_hits=count(ok & h['hit']),common_Q_hits=count(ok & q['hit']),
                common_both_hit=count(both),common_future_H=count(ok & h['future']),
                active_future_dual=count(ok & h['dual_future']),
                active_dual=count(ok & h['dual_now']),
                different_and_future=count((diff>TOL)&h['future'][ok]),
                strict_J2_and_future=count((d2>TOL)&h['future'][ok]),
                common_nonlinear=count(ok & h['nonlinear']),
                future_and_nonlinear=count(ok & h['nonlinear'] & h['future']),
                different=count(diff>TOL),strict_J1=count(d1>TOL),strict_J2=count(d2>TOL),
                strict_both=count((d1>TOL)&(d2>TOL)),
                strict_both_and_hit=count((d1>TOL)&(d2>TOL)&both[ok]),
                strict_both_and_future=count((d1>TOL)&(d2>TOL)&h['future'][ok]),
                J1_mean_H=float(h['J1'][ok].mean()),J1_mean_Q=float(q['J1'][ok].mean()),
                J2_mean_H=float(h['J2'][ok].mean()),J2_mean_Q=float(q['J2'][ok].mean()),
                min_J1_diff=float(d1.min()),min_J2_diff=float(d2.min()),
                max_J1_diff=float(d1.max()),max_J2_diff=float(d2.max()),
                any_Q_higher_abs_prefix=count(bigger>TOL),any_Q_higher_sq_prefix=count(bigger2>TOL),
                different_first=count(abs(u[0]-v[0]).max(axis=1)>TOL),
                Q_higher_abs_first=count((abs(v[0])-abs(u[0])).sum(axis=1)>TOL),
                Q_higher_sq_first=count((v[0]**2-u[0]**2).sum(axis=1)>TOL),
                slsqp_max_abs_plan_error=check(pr,x),max_iterations=pr.iterations,
                max_residual=pr.residual)
    print(json.dumps(stat,indent=2),flush=True)
    assert d1.min()>=-TOL and d2.min()>=-TOL
    assert np.all((d2>TOL)==(diff>TOL))
    return stat


def rational_tie():
    """Exact two-stage certificate of equal l1 effort with unequal allocations."""
    from fractions import Fraction as R
    a,b,d,p = R(3,2), R(2,5), R(11,20), R(1,2)
    x = [R(67,100),R(8,100)]
    k = a*b/(1+b)
    slope = b+a*k
    gain = a*slope/(1+slope)
    t = a-gain
    assert a-1<gain<=a-1/a
    h = [R(5699,12050), R(163,6025)]
    q = [R(27221,57200), R(1379,57200)]
    assert min(q)>0 and sum(q)==p and gain*x[0]-q[0]==gain*x[1]-q[1]>0
    assert min(h)>0 and sum(h)==p
    y = [a*w-v for w,v in zip(x,h)]
    tail_plan = [min(k*w,b*d) for w in y]
    assert sum(tail_plan)<p
    for w,v,c in zip(y,h,tail_plan):
        assert c==b*min(a*w-c,d)
        assert b*min(w,d)+a*c-v==R(421,6025)
    def effort(v):
        w = [a*z-u for z,u in zip(x,v)]
        # Both successor states have feasible linear plans through both stages.
        assert gain*sum(w)<p and k*t*sum(w)<p
        assert max(w)*t<d and max(w)*t*(a-k)<d
        return (sum(v)+gain*sum(w)/(1-t),
                sum(u*u for u in v)+gain**2*sum(z*z for z in w)/(1-t*t))
    eh,eq = effort(h),effort(q)
    assert eh[0]==eq[0]==R(1399,608) and eh[1]>eq[1]
    (OUT/'tie.json').write_text(json.dumps(dict(K=str(gain),J1=str(eh[0]),
                J2_H=str(eh[1]),J2_Q=str(eq[1])),indent=2)+'\n')


def main():
    max_i = int(np.floor(RADIUS*GRID))
    x = np.array([(i,j) for i in range(max_i+1) for j in range(max_i+1-i)])/GRID
    OUT.mkdir(exist_ok=True)
    rational_tie()
    with (OUT/'grid.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        stats = [summarize(b,d,x,writer) for b,d in CASES]
    (OUT/'summary.json').write_text(json.dumps(stats,indent=2)+'\n')


if __name__=='__main__':
    main()
