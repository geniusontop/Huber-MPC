"""Direct receding-horizon trajectory check, no modal feedback formula."""
import numpy as np
from scipy.optimize import minimize
import json
from pathlib import Path
T=np.array([[1,.3,.2],[-.3,1,.1],[.1,-.2,1]])
O=np.array([[1,2,2],[2,1,-2],[2,-2,1]])/3
A=np.linalg.solve(T,np.array([[1.9,0,0],[0,1.5,0],[.4,-.1,.65]])@T)
B=np.linalg.solve(T,np.vstack([O[:2],[.5,-.2,.3]]))
P=T[:2];N=4
F=np.vstack([P@np.linalg.matrix_power(A,k+1) for k in range(N)])
G=np.block([[P@np.linalg.matrix_power(A,k-j)@B@O.T if k>=j else np.zeros((2,3)) for j in range(N)] for k in range(N)])
q=np.tile([.025,.15],N)
data=json.loads((Path(__file__).resolve().parent/'data'/'modal_effort.json').read_text())
for label in ['Huber','Matched']:
 box=np.tile([.55 if label=='Huber' else .334225,.21,.45],N)
 initial=np.linalg.solve(T,[.28,.32,0.]);x=initial.copy()
 total=np.zeros(3)
 worst=0.
 for i in range(320):
  def objective(v):
   z=F@x+G@v
   d=np.tile([1,.4],N)
   m=np.clip(z,-d,d) if label=='Huber' else z
   return .5*(v@v)+(q*m)@(z-.5*m),v+G.T@(q*m)
  res=minimize(objective,np.zeros(3*N),jac=True,method='L-BFGS-B',bounds=list(zip(-box,box)),options={'maxls':70,'gtol':1.e-13,'ftol':1.e-24,'maxiter':1000})
  v=res.x
  worst=max(worst,np.max(np.abs(v-np.clip(v-res.jac,-box,box))))
  u=O.T@v[:3]
  x=A@x+B@u
  total+=u**2
 print(label, sum(total), 'residual',worst,'max actuator error',max(abs(total-data[label]['physical_squared_totals'])), 'end state',np.linalg.norm(x))
 assert max(abs(total-data[label]['physical_squared_totals']))<1e-7
