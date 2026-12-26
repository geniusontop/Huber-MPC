"""Two independent checks of the equal-radius example in Section 3.

The first check uses rational stationarity in the original two-move program.
The second solves the finite-horizon problems numerically at each sample.
"""
from fractions import Fraction as F
from pathlib import Path
import json
from scalar import correction, direct_scalar, scalar_data


def evaluate():
    a, beta, delta, bound, x = map(F, (2, 2, 1, 6, 3))
    pieces, gain, peak, rh, rq = scalar_data(a, beta, 2, delta, bound)
    assert (gain, peak, rh, rq) == (F(28, 17), 6, 6, 6)
    assert pieces[1][0] == F(17, 6) and gain > a - 1/a
    out = {'a':2, 'beta':2, 'delta':1, 'U':6, 'N':2, 'x0':3, 'K':str(gain),
           'R_H':int(rh), 'R_Q':int(rq), 'M':int(peak)}
    t = a - gain
    for label, quad, c in [('Huber', False, F(54,11)), ('Matched', True, F(84,17))]:
        # u0 = -c and u1 = -v are the first predicted input sequence.
        # v solves v=beta*y2. The final predicted state y2 is below delta.
        y1 = a*x-c
        v = beta*a*y1/(1+beta)
        y2 = a*y1-v
        assert 0 < y2 < delta and 0 < v < bound and 0 < c < bound
        grad1 = y1 if quad else min(y1, delta)
        assert c == beta*(grad1+a*y2) and v == beta*y2
        assert c == (min(peak,gain*x) if quad else correction(x,pieces,delta,bound))
        # On the common linear segment the closed-loop tail has ratio t.
        assert 0 < y1 < min(pieces[1][0]*delta, peak/gain) and 0 < t < 1
        j1 = c + gain*y1/(1-t)
        j2 = c*c + (gain*y1)**2/(1-t*t)
        assert j2 == (F(7056,253) if quad else F(850644,30613))
        # Validate the infinite-sum result by direct receding-horizon solves.
        state = float(x)
        total = 0.
        for step in range(40):
            u, residual = direct_scalar(2.,2.,2,1.,6.,state,quadratic=quad)
            if step == 0:
                assert abs(u+float(c)) < 1e-7
            total += u*u
            state = 2.*state + u
        assert abs(total-float(j2)) < 1e-6
        out[label] = {'first_correction':str(c), 'next_state':str(y1),
                      'J1':str(j1), 'J2':str(j2),'J2_decimal':float(j2)}
    assert F(out['Matched']['J2']) > F(out['Huber']['J2'])
    assert F(out['Matched']['J1']) < F(out['Huber']['J1'])
    return out


if __name__ == '__main__':
    dest = Path(__file__).resolve().parent/'data'
    dest.mkdir(exist_ok=True)
    result = evaluate()
    (dest/'equal_radii.json').write_text(json.dumps(result,indent=2)+'\n')
    print('The two exact costs agree with the direct receding-horizon solves.')
