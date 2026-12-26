"""Sharp threshold checks, including the optional return deadline and two-mode lift."""
from pathlib import Path
import json
import csv
from fractions import Fraction as F
import numpy as np
from scalar import facets, correction, scalar_data, direct_scalar
out=Path(__file__).parent/'data'
def limits(a,beta,N,U,X,X0,eta,V,W,h):
    p=facets(a,beta,N)
    assert a-eta>=p[0][1] and X>V and X0<=X
    upper=a+eta
    T=(upper-1)*X+W
    cap=(X-upper**h*X0)/sum(upper**j for j in range(h))-W
    assert T<=min(U,p[0][1]*(X-V)) and cap>0
    lo=max([0]+[(T-k*(X-V))/d for _,k,d in p if d>0])
    hi=cap/p[-1][2] if cap<U else float('inf')
    return lo,hi,T,cap,p

def run():
    a,beta,N,U,X,X0,eta,V,W,h=F('1.2'),F('.09'),5,F(1),F('.5'),F('.05'),F('.01'),F('.004'),F('.004'),2
    lo,hi,T,H,p=limits(a,beta,N,U,X,X0,eta,V,W,h)
    assert lo<hi
    upper=a+eta
    def env(d,steps):
        x=float(X)
        for i in range(steps):
            x=float(upper)*x+float(W)-float(correction(x-float(V),p,d,U))
        return x
    bounds=[]
    for j in (12,13,14,15,16,20):
        if env(float(hi),j)>float(X0):
            bounds.append([j,None,float(hi)])
            continue
        low,high=float(lo),float(hi)
        for _ in range(60):
            m=(low+high)/2
            if env(m,j)>float(X0):low=m
            else:high=m
        bounds.append([j,high,float(hi)])
    rows=[]
    for d in np.linspace(.10,.36,261):
        peak=float(upper**h*X0+sum(upper**i for i in range(h))*(float(W)+min(1.,float(p[-1][2])*d)))
        # Only the segment above the target matters for this test.
        end=env(d,14)
        rows.append([d,env(d,1),peak,end,int(peak<=float(X) and env(d,1)<=float(X) and end<=float(X0))])
    with (out/'threshold_grid.csv').open('w',newline='') as file:
        wr=csv.writer(file);wr.writerow(['delta','one_good_from_X','two_bad_from_X0','fourteen_good_from_X','passes']);wr.writerows(rows)
    corner=[]
    for d in [.15,.18,.22,.25,.27,.29,.31]:
        for x in [X,-X]:
            for v in [-V,V]:
                for alpha in [a-eta,a+eta]:
                    for w in [-W,W]:
                        z=float(x+v)
                        u,_=direct_scalar(float(a),float(beta),N,d,float(U),z)
                        exact=float(alpha*x+w)-float(correction(z,p,d,U))
                        actual=float(alpha*x+w)+u
                        corner.append(abs(actual-exact))
                        assert abs(actual)<=env(d,1)+1e-7
    # A worst-case repeated block. Two arbitrary values induce the largest positive command.
    blocks=[]
    for d in (.22,.25,.27,.29):
        x=float(X0)
        for j in range(8):
            for m in range(16):
                z=-20. if m<2 else x-float(V)
                u=-float(correction(z,p,d,U))
                x=float(upper)*x+u+float(W)
                blocks.append([d,j+1,m+1,x,u])
    with (out/'deadline_traces.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['delta','block','sample','state','control']);w.writerows(blocks)
    obj=dict(lo=float(lo),hi=float(hi),T=float(T),H=float(H),K=float(p[0][1]),at_hi_direct=[env(float(hi),i) for i in [13,14]],
             deadlines=bounds,corner_solves=len(corner),corner_error=max(corner))
    (out/'certificate.json').write_text(json.dumps(obj,indent=2)+'\n')
    print(obj)
if __name__=='__main__':run()
