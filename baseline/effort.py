"""Independent scalar effort audit. The infinite linear tails are summed exactly in form."""
from fractions import Fraction as F
from pathlib import Path
from scalar import scalar_data, correction, write_csv
import json
out=Path(__file__).parent/'data'

def totals(a,p,M,x,matched):
    K=p[0][1]
    t=a-K
    sx=su=sq=0
    n=0
    # Both laws are K*x for x below this conservative common cutoff.
    end=min(p[1][0],M/K)
    while x>end:
        u=min(K*x,M) if matched else correction(x,p,1,M)
        sx+=x;su+=u;sq+=u*u
        y=a*x-u
        assert 0<=y<x and n<1000000
        x=y;n+=1
    sx+=x/(1-t)
    su+=K*x/(1-t)
    sq+=(K*x)**2/(1-t*t)
    return sx,su,sq

def run():
    a=F('1.9')
    p,K,M,rh,rq=scalar_data(a,F('.025'),4,F(1),F(1))
    demo={}
    for law in ['Huber','Matched']:
        x=F('.28')
        sx,su,sq=totals(a,p,M,x,law=='Matched')
        assert su==x+(a-1)*sx
        demo[law]=dict(sum_abs_x=float(sx),sum_abs_u=float(su),sum_sq_u=float(sq))
    demo['savings_percent']={v:float(100*(1-demo['Matched'][v]/demo['Huber'][v])) for v in demo['Huber']}
    rows=[]
    for i in range(1,10):
        for j in range(10):
            gap=10**(-i-j/10)
            x=float(rh)*(1-gap)
            pl=[tuple(map(float,t)) for t in p]
            row=[gap,x]
            for law in [False,True]:
                row+=list(totals(float(a),pl,float(M),x,law))
            rows.append(row)
    write_csv(out/'effort_boundary.csv',['relative_gap','initial_state','x1_H','u1_H','u2_H','x1_Q','u1_Q','u2_Q'],rows)
    grid=[]
    weights=sorted([F(1)]+[F(m,2*10**j) for m in (2,3,4,5,6,8,10,12,14,16,18) for j in range(1,6)])
    classified=0
    stable=0
    for i in range(11,20):
        a=F(i,10)
        for N in range(1,11):
            for beta in weights:
                p,K,M,rh,rq=scalar_data(a,beta,N,F(1),float('inf'))
                if M<=a-1:
                    assert K<a-1/a
                if K<=a-1:continue
                stable+=1
                assert (rh<rq)==(M<a-1)
                for U in (M/2,(a-1)*rh,(M+(a-1)*rh)/2,M,F(2)*M):
                    m=min(U,M)
                    hh=min(U/(a-1),rh)
                    qq=m/(a-1)
                    assert (hh<qq)==(M<a-1 and U>(a-1)*rh)
                    classified+=1
                if rh==rq:continue
                assert K<a-1/a
                pfloat=[tuple(map(float,t)) for t in p]
                for f in [.25,.5,.75,.9,.95,.99,.999]:
                    x=f*float(rh)
                    h=totals(float(a),pfloat,float(M),x,False)
                    q=totals(float(a),pfloat,float(M),x,True)
                    assert all(vi<=wi*(1.+1e-10)+1e-12 for vi,wi in zip(q,h))
                    assert all(abs(v[1]-x-(float(a)-1)*v[0])<1e-8*max(1,v[1]) for v in [h,q])
                    grid.append([float(a),N,float(beta),f,x,*h,*q])
    write_csv(out/'effort_grid.csv',['a','N','beta','fraction_RH','initial_state','x1_H','u1_H','u2_H','x1_Q','u1_Q','u2_Q'],grid)
    demo.update(stable=stable,cap_checks=classified,strict_parameters=len(grid)//7,effort_pairs=len(grid))
    (out/'effort.json').write_text(json.dumps(demo,indent=2)+'\n')
    print(demo)
if __name__=='__main__':run()
