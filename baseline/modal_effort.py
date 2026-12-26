"""Exact physical squared inputs for the three-state example, including the tail."""
from pathlib import Path
from fractions import Fraction as F
import json
from scalar import scalar_data, correction

a = [F('1.9'), F('1.5')]
b = [F('.025'), F('.15')]
d = [F(1), F('.4')]
U = [F('.55'), F('.21')]
initial = [F('.28'), F('.32')]
O = [[F(n, 3) for n in row] for row in [[1,2,2], [2,1,-2], [2,-2,1]]]
params = [scalar_data(a[i],b[i],4,d[i],U[i]) for i in range(2)]
K = [p[1] for p in params]
M = [p[2] for p in params]
for i in range(2):
    assert a[i]-1 < K[i] < a[i]-1/a[i] and initial[i]<params[i][3]
# Each column of the lift J is one row of O transposed.
def physical(c):
    return [-sum(O[i][r]*c[i] for i in range(2)) for r in range(3)]

def evaluate(matched):
    z = initial[:]
    energy = [F(0)]*3
    modal = [F(0)]*2
    n = 0
    while any(z[i] > min(params[i][0][1][0]*d[i], M[i]/K[i]) for i in range(2)):
        c = [min(K[i]*z[i],M[i]) if matched else correction(z[i],params[i][0],d[i],U[i])
             for i in range(2)]
        u = physical(c)
        for r in range(3):
            energy[r] += u[r]**2
        for i in range(2):
            modal[i] += c[i]**2
            z[i] = a[i]*z[i]-c[i]
        n += 1
        assert n < 1000
    # Each physical input on the tail is a sum of two exponentials.
    # Retain all cross terms before summing over the three actuators.
    t = [a[i]-K[i] for i in range(2)]
    for r in range(3):
        coef = [O[i][r]*K[i]*z[i] for i in range(2)]
        energy[r] += sum(coef[i]*coef[j]/(1-t[i]*t[j]) for i in range(2) for j in range(2))
    for i in range(2):
        modal[i] += (K[i]*z[i])**2/(1-t[i]**2)
    assert sum(energy)==sum(modal)
    return energy,n

if __name__=='__main__':
    res = {'initial_modes':list(map(float,initial)), 'gains':list(map(float,K)),
           'gain_bounds':[float(v-1/v) for v in a]}
    h,nh = evaluate(False)
    q,nq = evaluate(True)
    for label,e,n in [('Huber',h,nh), ('Matched',q,nq)]:
        res[label] = dict(prefix_length=n, physical_squared_totals=list(map(float,e)),
                          total=float(sum(e)), exact_total=str(sum(e)))
    assert sum(q)<sum(h)
    res['saving_percent']=float(100*(1-sum(q)/sum(h)))
    (Path(__file__).parent/'data'/'modal_effort.json').write_text(json.dumps(res,indent=2)+'\n')
    print(res['Huber']['total'],res['Matched']['total'],res['saving_percent'])
