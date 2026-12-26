"""Find exact witnesses for the necessity of the squared-effort gain condition."""
from fractions import Fraction as F
from pathlib import Path
from scalar import scalar_data, correction, write_csv


def witnesses():
    weights = sorted([F(1)] + [F(m, 2*10**j) for m in (2,3,4,5,6,8,10,12,14,16,18)
                                for j in range(1,6)])
    for i in range(11,20):
        a = F(i,10)
        for n in range(1,11):
            for beta in weights:
                law,k,m,rh,rq = scalar_data(a,beta,n,F(1),float('inf'))
                b = law[1][0]
                if k <= a-1/a or b >= m/k:
                    continue
                assert rh == rq and b < m/k < rh
                t = a-k
                for j in range(1,201):
                    x = b+(m/k-b)/(2**j)
                    h = correction(x,law,F(1),m)
                    q = k*x
                    yh, yq = a*x-h, a*x-q
                    if yh > b:
                        continue
                    assert 0 < yq < yh <= b
                    # After one move the two tails are geometric.
                    jh = h*h+(k*yh)**2/(1-t*t)
                    jq = q*q+(k*yq)**2/(1-t*t)
                    eps = q-h
                    assert jh-jq == (2*k*x*eps*(a*t-1)+eps**2*(1-t*t+k*k))/(1-t*t)
                    if jh < jq:
                        assert h+k*yh/(1-t)>q+k*yq/(1-t)
                        yield (float(a),n,float(beta),float(k),float(b),j,str(x),float(x),
                               float(jh),float(jq),float(jq-jh))
                        break
                else:
                    raise ArithmeticError((a,n,beta))


if __name__ == '__main__':
    out = Path(__file__).resolve().parent/'data'
    out.mkdir(exist_ok=True)
    rows = list(witnesses())
    write_csv(out/'sharpness.csv',
              ['a','N','beta','K','breakpoint','halvings','x_exact','x','J2_H','J2_Q','J2_Q_minus_H'],rows)
    print(len(rows),'equal-radius cases with higher squared effort under the matched law.')
