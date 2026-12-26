"""Linear MPC and gain projection for the two-input, four-state example."""
import json
from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull

from plant import linear, LOW, HIGH


P = json.loads(Path(__file__).with_name('protocol.json').read_text())
N, DELTA = P['N'], P['delta']
C = np.eye(4)[[1, 2]]/np.array(P['output_scales'])[:, None]
A, B, _ = linear()


def condense(case, n=N):
    a, b, c = linear(case)
    h = np.zeros((4, 2*n))
    f = np.eye(4)
    drift = np.zeros(4)
    gseq, fseq, dseq = [], [], []
    for k in range(n):
        f, h, drift = a@f, a@h, a@drift+c
        h[:, 2*k:2*k+2] += b
        gseq.append(C@h)
        fseq.append(C@f)
        dseq.append(C@drift)
    return np.vstack(gseq), np.vstack(fseq), np.hstack(dseq)


def scenarios():
    # Three equal-probability branches with one shared move. Decision
    # vector consists of v0 followed by each branch tail divided by sqrt(3).
    # The stacked output residuals are also scaled by 1/sqrt(3).
    gseq, fseq, dseq = [], [], []
    j = 2*(N-1)
    for case in range(3):
        g, f, d = condense(case)
        gs = np.zeros((2*N, 2+3*j))
        gs[:, :2] = g[:, :2]/np.sqrt(3)
        gs[:, 2+j*case:2+j*(case+1)] = g[:, 2:]
        gseq.append(gs)
        fseq.append(f/np.sqrt(3))
        dseq.append(d/np.sqrt(3))
    return np.vstack(gseq), np.vstack(fseq), np.hstack(dseq)


G, F, _ = condense(0)
K = np.linalg.solve(np.eye(2*N) + G.T@G, G.T@F)[:2]
assert np.linalg.matrix_rank(K) == 2
assert np.linalg.matrix_rank(A) == 4
# Vertices of -G[:, :2].T [-delta,delta]^(2N), computed by repeated
# Minkowski addition of segments with intermediate convex-hull pruning.
Z = np.zeros((1, 2))
for g in DELTA*G[:, :2]:
    Z = np.vstack([Z+g, Z-g])
    if np.linalg.matrix_rank(Z) == 2:
        Z = Z[ConvexHull(Z).vertices]
hull = ConvexHull(Z)
unit = hull.equations[:, :2]
offset = hull.equations[:, 2]
edges = np.roll(Z, -1, axis=0)-Z
sq = (edges**2).sum(axis=1)


def project(x):
    """Euclidean projection onto the closed zonotope in scaled inputs."""
    outside = (x@unit.T + offset).max(axis=1)>0
    d = x[outside, None, :]-Z
    t = np.clip((d*edges).sum(axis=2)/sq, 0, 1)
    candidates = Z + t[..., None]*edges
    err = ((candidates-x[outside, None, :])**2).sum(axis=2)
    w = x.copy()
    w[outside] = candidates[np.arange(len(d)), err.argmin(axis=1)]
    return w


class Policy:
    def __init__(self, kind, n=N, r=1.):
        self.kind = kind
        self.iterations = 0
        self.max_residual = 0.
        self.r = r
        if kind == 'Tuned':
            self.g, self.f, _ = condense(0, n)
            self.drift = 0.
            scale = np.ones(n)
        elif kind == 'Scenario': 
            self.g, self.f, self.drift = scenarios()
            scale = np.r_[1, np.full(3*(N-1), 1/np.sqrt(3))]
        else:
            assert kind in ('Projected', 'Huber', 'Quadratic', 'Open')
            self.g, self.f, self.drift = G, F, 0.
            scale = np.ones(N)
        self.low, self.high = (np.kron(scale, bound) for bound in (LOW, HIGH))
        self.alpha = 2/(2*r+np.linalg.norm(self.g, 2)**2)
        self.delta = DELTA if kind == 'Huber' else np.inf

    def solve(self, x):
        """Input x is a batch of reported state deviations."""
        if self.kind == 'Open':
            return np.zeros((len(x), 2))
        if self.kind == 'Projected':
            return np.clip(project(-x@K.T), LOW, HIGH)
        b = x@self.f.T + self.drift
        u = np.zeros((len(x), len(self.low)))
        for k in range(250):
            y = b + u@self.g.T
            s = np.clip(y, -self.delta, self.delta)
            grad = self.r*u + s@self.g
            nxt = np.clip(u-self.alpha*grad, self.low, self.high)
            res = abs(nxt-u).max()/self.alpha
            if res < P['solver_fixed_point_tolerance']:
                self.iterations = max(self.iterations, k+1)
                self.max_residual = max(self.max_residual, float(res))
                return u
            u = nxt
        raise ArithmeticError('Projected gradient iteration missed tolerance')
