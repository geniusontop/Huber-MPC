"""Independent objective, projection, integration and paired-summary checks."""
from study import P, KINDS, OUT, metrics, perturbations, simulate, describe
import json, csv
import numpy as np
from scipy.optimize import minimize
from scipy.integrate import solve_ivp
from plant import X0, U0, U_SCALE, STEP, LOW, HIGH, rhs, integrate, linear
from control import A, B, C, K, N, G, DELTA, Z, Policy, project


def test():
    rng = np.random.default_rng(P['verification_seed'])
    np.testing.assert_allclose(X0, [2.14, 1.09, 114.2, 112.9], atol=.05)
    assert np.linalg.matrix_rank(G[:, :2]) == 2 and abs(np.linalg.eigvals(A)).max()<1
    assert abs(np.linalg.eigvals(A-B@K)).max()<1
    x = rng.normal(size=(100,4))*[.3,.3,10,10]
    small = 1e-7*x
    for name in ['Huber', 'Quadratic','Projected']:
        np.testing.assert_allclose(Policy(name).solve(small)[:, :2], -small@K.T, atol=1e-10)
    y = -x@K.T
    p = project(y)
    assert ((y-p)@Z.T - ((y-p)*p).sum(axis=1,keepdims=True)).max()<1e-10
    np.testing.assert_allclose(Policy('Projected').solve(-Z@np.linalg.pinv(K.T)), np.clip(Z, LOW,HIGH))
    # Validate the branch scaling by recomputing a shared-move objective
    # directly from the three affine predictors at random feasible decisions.
    sc = Policy('Scenario')
    branch_rng = np.random.default_rng(P['verification_seed']+1)
    for z in x[:12]:
        for scaled in (branch_rng.uniform(sc.low, sc.high), sc.solve(z[None, :])[0]):
            expected = 0.
            assert ((sc.low<=scaled)&(scaled<=sc.high)).all()
            for j, (a, b, c) in enumerate(map(linear, range(3))):
                w = z
                tails = scaled[2:].reshape(3, N-1, 2)[j]*np.sqrt(3)
                for v in np.vstack([scaled[:2], tails]):
                    w = a@w+b@v+c
                    expected += (np.sum((C@w)**2)+np.sum(v**2))/6
            y0 = sc.f@z + sc.g@scaled + sc.drift
            np.testing.assert_allclose((y0@y0+scaled@scaled)/2,expected,atol=1e-11)
    # Estimate the one-step Jacobian through a separate adaptive integration.
    def flow(dr):
        u = U0+dr[4:]*U_SCALE
        return solve_ivp(lambda t, w: rhs(w,u), [0.,STEP], X0+dr[:4],
                         method='DOP853',rtol=1e-12,atol=1e-13).y[:, -1]
    fd = np.column_stack([(flow(e)-flow(-e))/(2e-4) for e in np.eye(6)*1e-4])
    np.testing.assert_allclose(fd, np.column_stack((A,B)), atol=1e-7)
    err = 0.
    for name in ['Huber','Quadratic']:
        plans = Policy(name).solve(x[:12])
        for z, plan in zip(x, plans):
            def obj(u):
                w = z
                val = u@u/2
                for v in u.reshape(-1,2):
                    w = A@w+B@v
                    q = abs(C@w)
                    val += (q@q-(np.maximum(q-DELTA,0)**2).sum())/2 if name=='Huber' else q@q/2
                return val
            ref = minimize(obj, np.zeros(2*N), method='L-BFGS-B', jac='3-point',
                           bounds=list(zip(LOW,HIGH))*N, options=dict(ftol=1e-15,gtol=1e-10))
            err = max(err, abs(plan-ref.x).max())
    assert err<1e-5
    ie = 0.
    for case in range(3):
        for z in x[:8]:
            v = rng.uniform(LOW,HIGH)
            ref = solve_ivp(lambda t,w: rhs(w,U0+v*U_SCALE,115.,case), [0.,STEP],
                            X0+z,method='DOP853',rtol=1e-12,atol=1e-13).y[:, -1]
            ie = max(ie, abs(ref-integrate(X0+z,v,115.,case)).max())
    assert ie<1e-4
    print('Maximum absolute plan and one-step state discrepancies',err,ie)
    s = json.loads((OUT/'summary.json').read_text())
    with (OUT/'trials.csv').open() as f:
        rows = csv.DictReader(f)
        for name in ('Initial','Spike','Joint0','Joint1','Joint2'):
            for method in KINDS:
                stats = s[name][method]
                block = [next(rows) for _ in range(stats['total'])]
                assert all(r['experiment']==name and r['control']==method and int(r['id'])==j
                           for j,r in enumerate(block))
                m = {k:np.array([float(r[k]) for r in block]) for k in rows.fieldnames[8:]}
                if method=='Huber':
                    h = m
                for k, val in describe(h,m,name in ('Initial','Spike')).items():
                    if val is not None:
                        np.testing.assert_allclose(val, stats[k],atol=1e-8)
        assert next(rows,None) is None
    for name in ('Joint0','Joint1','Joint2'):
        inputs = perturbations(name, count=40)
        for method in KINDS:
            a = Policy(method, 8 if method=='Tuned' else N)
            v,w = simulate(a,inputs)
            v2,w2 = simulate(a,inputs,nsub=16)
            np.testing.assert_allclose(v,v2,atol=1e-4)
            np.testing.assert_array_equal(metrics(v,w)['success'],metrics(v2,w2)['success'])
    print('Four-state benchmark verification passed')

if __name__=='__main__':
    test()
