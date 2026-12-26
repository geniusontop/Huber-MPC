"""Construct states realizing prescribed points of a two-input Huber MPC command image."""
import csv,json
from multi import A,B,C,r,N,F,G,D,Q,R
import numpy as np
from scipy.optimize import minimize
from pathlib import Path
out=Path(__file__).parent/'data'
def test():
    rng=np.random.default_rng(8731)
    rows=[]
    tail=G[:,2:]
    samples=rng.uniform(-1.,1.,(150,len(D)))*D*Q
    for bname,box in [('free',np.array([np.inf,np.inf])),('box',np.array([.36,.33]))]:
        bound=np.tile(box,N)
        for i,seed in enumerate(samples):
            p=F.T@seed
            u=np.clip(-(B.T@p)/r,-box,box)
            def neg(s):
                v=np.clip(-(tail.T@s)/R[2:],-bound[2:],bound[2:])
                return (.5*s@(s/Q)-s@(tail@v)-.5*v@(R[2:]*v),s/Q-tail@v)
            sol=minimize(neg,seed,method='SLSQP',jac=True,
               bounds=list(zip(-Q*D,Q*D)),constraints=[dict(type='eq',fun=lambda s:F.T@s-p,jac=lambda s:F.T)],
               options={'ftol':1.e-14,'maxiter':250})
            assert sol.success and np.linalg.norm(F.T@sol.x-p,np.inf)<1.e-8
            y=sol.multipliers[:2]
            x=np.linalg.solve(A,y-B@u)
            f=F@A@x
            def primal(z):
                obs=f+G@z
                score=np.clip(obs,-D,D)
                return (float((Q*score)@(obs-.5*score)+.5*(R*z)@z),R*z+G.T@(Q*score))
            prim=minimize(primal,np.zeros(2*N),jac=True,method='L-BFGS-B',
                          bounds=list(zip(-bound,bound)),options={'gtol':1.e-12,'ftol':1.e-15,'maxls':80})
            diff=np.linalg.norm(u-prim.x[:2],np.inf)
            residual=np.linalg.norm(prim.x-np.clip(prim.x-prim.jac,-bound,bound),np.inf)
            assert diff<2.e-6 and residual<2.e-6,(i,diff,residual)
            rows.append([bname,i,*p,*x,*u,*prim.x[:2],residual,diff])
    with (out/'inverse_tests.csv').open('w',newline='') as file:
        w=csv.writer(file);w.writerow(['constraints','id','p1','p2','x1','x2','desired1','desired2','actual1','actual2','optimality_residual','max_command_error']);w.writerows(rows)
    report={'checks':len(rows),'maxerr':float(max(z[-1] for z in rows)),'maxres':float(max(z[-2] for z in rows))}
    (out/'inverse.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)
def coupled():
    # Two unstable controlled coordinates, a coupled stable coordinate and three actuators.
    # D has orthonormal rows. The bound on D u is a rectangle and the third component
    # perpendicular to row(D) has its own bound. The unpenalized mode is Schur.
    from scalar import scalar_data,correction
    import scipy.linalg as la
    rng=np.random.default_rng(5580)
    T=np.array([[1.,.3,.2],[-.3,1.,.1],[.1,-.2,1.]])
    O=np.array([[1.,2.,2.],[2.,1.,-2.],[2.,-2.,1.]])/3
    assert np.allclose(O@O.T,np.eye(3))
    D0=O[:2]
    ca=np.array([1.9,1.5]);cb=np.array([.025,.15]);cd=np.array([1.,.4]);cu=np.array([.55,.21])
    Am=np.array([[ca[0],0.,0.],[0.,ca[1],0.],[.4,-.1,.65]])
    Bm=np.r_[D0,np.array([[.5,-.2,.3]])]
    A0,B0=np.linalg.solve(T,Am@T),np.linalg.solve(T,Bm)
    C0=T[:2];n=4
    E0=np.vstack([C0@np.linalg.matrix_power(A0,j+1) for j in range(n)])
    G0=np.block([[C0@np.linalg.matrix_power(A0,i-j)@B0@O.T if j<=i else np.zeros((2,3)) for j in range(n)] for i in range(n)])
    ds=np.tile(cd,n); qs=np.tile(cb,n); us=np.tile(np.r_[cu,.45],n)
    P=[scalar_data(ca[j],cb[j],n,cd[j],cu[j]) for j in range(2)]
    err=[]
    for x in rng.uniform(-1.,1.,(100,3)):
        modes=C0@x
        desired=-D0.T@np.array([float(correction(modes[j],P[j][0],cd[j],cu[j])) for j in range(2)])
        def obj(w):
            obs=E0@x+G0@w; clipped=np.clip(obs,-ds,ds)
            return float((qs*clipped)@(obs-.5*clipped)+.5*w@w),w+G0.T@(qs*clipped)
        sol=minimize(obj,np.zeros(3*n),jac=True,method='L-BFGS-B',bounds=list(zip(-us,us)),
                     options={'ftol':1.e-15,'gtol':1.e-12,'maxls':60})
        err.append(float(np.max(abs(desired-O.T@sol.x[:3]))))
    assert max(err)<1.e-6
    report=dict(solves=len(err),max_error=max(err),H=[float(u[3]) for u in P],matched=[float(u[4]) for u in P])
    print(report)
    (out/'modal.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':test();coupled()
