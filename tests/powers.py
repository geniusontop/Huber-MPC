"""Independent scalar optimization, power-effort comparison and exact reversal."""
from fractions import Fraction as F
from pathlib import Path
import json,math
import numpy as np
from scipy.optimize import brentq
from scalar import scalar_data,correction
def cost(a,g,x,p):
    # Positive decreasing trajectories. Geometric tail bounds checked by direct summation.
    v=0
    for i in range(5000):
        u=g(x)
        v+=u**p
        x=a*x-u
        if x<1e-14:return v
    raise ValueError('slow')
rows=[]
for a,beta,n in [(1.9,.025,4),(2.,2.,2),(1.5,.15,4)]:
    lines,k,m,h,q=scalar_data(a,beta,n,1.,100.)
    b=lines[1][0]
    assert b<m/k and b<h
    t=a-k
    critical=1-math.log(a)/math.log(t)
    for p in [1.25,1.5,2.,3.,4.,critical,critical+.2]:
        Q=lambda x:min(m,k*x)
        H=lambda x:correction(x,lines,1,m)
        xs=[b+(min(m/k,h)-b)*2.**(-i) for i in range(1,24)]+list(np.linspace(.001,h*.999,60))
        gaps=np.array([cost(a,H,x,p)-cost(a,Q,x,p) for x in xs])
        if p<=critical:assert min(gaps)>-1e-10
        else:assert min(gaps)<-1e-13
        # Independent capped minimum via a scalar multiplier and moment constraint.
        t0=a**(-1/(p-1))
        x=h*.9
        cap=lambda z:min(z,m)
        v=np.arange(2000,dtype=float)
        coeff=t0**v
        def moment(l):return np.dot(np.minimum(m,l*coeff),(1/a)**(v+1))-x
        right=m
        while moment(right)<0:right*=2
        l=brentq(moment,0,right)
        free=(np.minimum(m,l*coeff)**p).sum()
        actual=cost(a,lambda y:cap((a-t0)*y),x,p)
        assert abs(actual-free)<1.e-9
        rows.append([a,beta,n,p,critical,min(gaps),abs(actual-free)])
# Exact strict enlargement yet J_p reversal at a high power.
a=F('1.9')
pieces,k,m,rh,rq=scalar_data(a,F('.025'),4,F(1),F(1))
t=a-k
p=11
x=pieces[1][0]+F('0.0001')
u=correction(x,pieces,1,m)
assert rh<rq and a*t**(p-1)<1 and 0<t*x<a*x-u<pieces[1][0]
j_h=u**p+(k*(a*x-u))**p/(1-t**p)
j_q=(k*x)**p/(1-t**p)
assert j_h<j_q
print(x,float(j_h),float(j_q))
Path('results/powers.json').write_text(json.dumps(dict(columns=['a','beta','N','p','critical_p','min_gap','min_power_error'],tests=rows,x=str(x),p=p,gap=str(j_h-j_q)),indent=2)+'\n')
# Exact comparison at the independently retuned gain and finite-horizon lower bounds.
from fractions import Fraction as F
def total():
    a=F('1.9');x=F('.28');M=F('.334225');g=a-1/a
    sums=[0,0];states=[]
    while g*x>M:
        states.append(x)
        sums[0]+=M;sums[1]+=M*M
        x=a*x-M
    return sums[0]+g*x/(1-1/a),sums[1]+(g*x)**2/(1-1/a**2),len(states)
j1,j2,length=total()
assert j1<F('3.9285') and j2<F('.55204')
points=[]
for a in [F('1.1'),F('1.9'),F(6)]:
    for n in [1,2,4,8,16,32,64,128]:
        beta=(a-1)**2/(2*(a**n-1))
        bound=beta*a**(2*n)/(1+beta*((a**(2*n)-1)/(a*a-1)))
        K=0
        for i in range(n):K=a*(beta+a*K)/(1+beta+a*K)
        assert bound<=a*K<a*a-1
        points.append([float(a),n,float(bound),float(a*K),float(a*a-1-a*K)])
meta=dict(J1=str(j1),J2=str(j2),j1=float(j1),j2=float(j2),saturated=length,columns=['a','N','terminal_lower_bound','aK','gap'],limits=points)
Path('results/retuning.json').write_text(json.dumps(meta,indent=2)+'\n')
print(float(j1),float(j2),length)
