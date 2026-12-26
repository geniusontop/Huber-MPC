"""Four-state benchmark in Chen, Kremling & Allgöwer (1995), Eq. 2. Hours, litres, kJ."""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import root

STEP = 20/3600
U0 = np.array([14.19, -1113.5])  # h^-1, kJ/h
U_SCALE = np.array([16., 4500.])
LOW = (np.array([3., -9000.])-U0)/U_SCALE
HIGH = (np.array([35., 0.])-U0)/U_SCALE
# Nominal and both stressed parameter sets from Tables 1 and 2
# Columns k10 = k20, k30, dH_AB, dH_BC, dH_AD
PARAMETERS = np.array([[1.287e12, 9.043e9, 4.2, -11., -41.85],
                       [1.327e12, 8.773e9, 6.56, -9.08, -40.44],
                       [1.247e12, 9.313e9, 1.84, -12.92, -43.26]])


def rhs(x, u, feed=104.9, case=0):
    a, b, t, tj = x.T
    d, q = u.T
    k, kp, hab, hbc, had = PARAMETERS[case]
    k12 = k*np.exp(-9758.3/(t+273.15))
    k3 = kp*np.exp(-8560/(t+273.15))
    r1, r2, r3 = k12*a, k12*b, k3*a**2
    heat = 4032*.215*(t-tj)
    return np.stack([d*(5.1-a)-r1-r3, r1-r2-d*b,
                     d*(feed-t)-(hab*r1+hbc*r2+had*r3+heat/10)/(.9342*3.01),
                     (q+heat)/(5.*2.)], axis=-1)


X0 = root(lambda x: rhs(x, U0), [2.14, 1.09, 114.2, 112.9], tol=1e-12).x
assert abs(rhs(X0, U0)).max() < 1e-9


def integrate(x, v, feed, case=0, n=8):
    """Zero-order hold, scaled input deviations v, absolute x and feed."""
    u = U0 + v*U_SCALE
    h = STEP/n
    for _ in range(n):
        k1 = rhs(x, u, feed, case)
        k2 = rhs(x + h*k1/2, u, feed, case)
        k3 = rhs(x + h*k2/2, u, feed, case)
        k4 = rhs(x + h*k3, u, feed, case)
        x = x + (h/6)*(k1 + 2*k2 + 2*k3 + k4)
    return x


def linear(case=0):
    """Sampled affine local model for state deviations, scaled input deviations."""
    z = np.r_[X0, np.zeros(2)]
    def f(y):
        return rhs(y[:4], U0+y[4:]*U_SCALE, case=case)
    aug = np.zeros((7, 7))
    for j, e in enumerate(np.eye(6)):
        aug[:4, j] = f(z+1e-20j*e).imag/1e-20
    aug[:4, -1] = f(z)
    zoh = expm(aug*STEP)[:4]
    return zoh[:, :4], zoh[:, 4:6], zoh[:, -1]
