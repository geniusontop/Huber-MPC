"""Spot checks for the multivariable range identity in the research note.
Checks 24 support directions, both without input limits and with a box.
This validates a subset of the identity. The proof addresses all target points.
"""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import minimize

A=np.array([[1.2,.35],[-.15,.9]])
B=np.array([[1.,.15],[.2,.8]])
C=np.array([[1.,-.3],[.45,1.]])
r=np.array([1.,1.4])
q=np.array([.30,.24])
delta=np.array([.45,.65])
N=3
F=np.vstack([C@np.linalg.matrix_power(A,i) for i in range(N)])
G=np.block([[C@np.linalg.matrix_power(A,i-j)@B if j<=i else np.zeros_like(B)
             for j in range(N)] for i in range(N)])
D,Q,R=np.tile(delta,N),np.tile(q,N),np.tile(r,N)

def verify():
    rows=[]
    for box in (np.array([np.inf,np.inf]),np.array([.36,.33])):
        bound = np.tile(box,N)
        for angle in 2*np.pi*(np.arange(24)+.37)/24:
            direction=np.array([np.cos(angle),np.sin(angle)])
            # Vertex in direction d for the unconstrained zonotope.
            ray=-B@(direction/r)
            signs=np.sign(F@ray)
            p=F.T@(Q*D*signs)
            vertex=-(B.T@p)/r
            desired=np.clip(vertex,-box,box)
            for t in (8.,32.,128.,512.,2048.):
                x=np.linalg.solve(A,t*ray)
                f=F@A@x
                def fun(u):
                    y=f+G@u
                    s=np.clip(y,-D,D)
                    return (float((Q*s)@(y-.5*s)+.5*(R*u)@u), R*u+G.T@(Q*s))
                sol=minimize(fun,np.zeros(2*N),jac=True,method='L-BFGS-B',
                             bounds=list(zip(-bound,bound)),
                             options={'gtol':1.e-12,'ftol':1.e-15,'maxls':50})
                residual=np.linalg.norm(sol.x-np.clip(sol.x-sol.jac,-bound,bound),np.inf)
                if np.all((f+G@sol.x)*signs>D):
                    break
            else:
                raise ArithmeticError('Ray too short for this target')
            err=np.linalg.norm(desired-sol.x[:2],np.inf)
            assert residual<1.e-6 and err<1.e-6
            rows.append([err,residual])
    return dict(solves=len(rows),max_move_error=float(max(z[0] for z in rows)),
                max_projected_gradient=float(max(z[1] for z in rows)))
if __name__=='__main__':
    out=json.dumps(verify(),indent=2)
    Path('range_checks.json').write_text(out+'\n',encoding='utf-8')
    print(out)
