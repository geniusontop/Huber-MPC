"""Reproduce the four-state numerical experiments, with all trial-level outcomes."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = os.environ['MKL_NUM_THREADS'] = '1'
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta, t

from plant import X0, U_SCALE, LOW, HIGH, STEP, integrate
from control import A, B, P, K, N, Z, Policy

OUT = Path(__file__).resolve().parent / 'data'
KINDS = ('Huber', 'Projected', 'Quadratic', 'Scenario', 'Tuned', 'Open')


def perturbations(name, seed=None, count=None):
    steps = P['steps']
    if name in ('Initial', 'Spike'):
        b, t = np.meshgrid(*[np.linspace(-a, a, P['grid_width'])
                             for a in P['initial_B_T_span' if name == 'Initial' else 'spike_B_T_span']])
        shift = np.zeros((b.size, 4))
        shift[:, 1:3] = np.stack([b.ravel(), t.ravel()], axis=1)
        noise = np.zeros((steps, b.size, 4))
        initial = np.zeros_like(shift)
        if name == 'Initial':
            initial[:] = shift
        else:
            noise[0] = shift
        return initial, noise, np.full(b.size, 104.9), 0
    rng = np.random.default_rng(P['seed'] if seed is None else seed)
    n = count or P['trials_per_case']
    initial = np.zeros((n, 4))
    initial[:, 1:3] = rng.uniform(-1, 1, (n, 2))*P['initial_B_T_span']
    feed = rng.uniform(*P['feed_range'], size=n)
    noise = rng.uniform(-1, 1, (steps, n, 4))*P['measurement_noise_halfwidths']
    return initial, noise, feed, int(name[-1])


def simulate(policy, trials, nsub=8):
    initial, noise, feed, case = trials
    x = X0+initial
    states, actions = [initial], []
    for k, err in enumerate(noise):
        v = policy.solve(x-X0+err)[:, :2]
        assert np.all((v >= LOW) & (v <= HIGH))
        active = k < P['pulse_intervals']
        x = integrate(x, v, feed if active else 104.9, case if active else 0, nsub)
        assert np.isfinite(x).all() and (x[:, :2] > 0).all()
        states.append(x-X0)
        actions.append(v)
    return np.stack(states), np.stack(actions)


def metrics(x, v):
    e = x[1:, :, 1:3]
    outside = (abs(e)>P['tol_B_T']).any(axis=2)
    settle = np.where(outside, np.arange(1, len(e)+1)[:, None], 0).max(axis=0)+1
    ok = settle <= len(e) + 1 - P['tail_intervals']
    val = {'success': ok.astype(int),
           'settled_s': np.where(ok, settle*STEP*3600, np.nan),
           'L1': abs(v).sum(axis=(0, 2)),
           'L2sq': (v**2).sum(axis=(0, 2)),
           'stage_sum': ((e/P['output_scales'])**2 + v**2).sum(axis=(0, 2)),
           'peak_T_K': abs(x[:, :, 2]).max(axis=0),
           'peak_Tj_K': abs(x[:, :, 3]).max(axis=0),
           'peak_D_h_inv': abs(v[:, :, 0]).max(axis=0)*U_SCALE[0],
           'peak_Q_kJ_h': abs(v[:, :, 1]).max(axis=0)*U_SCALE[1],
           'saturated_steps': ((v<=LOW+1e-9)|(v>=HIGH-1e-9)).any(axis=2).sum(axis=0)}
    for i, label in enumerate(('B', 'T')):
        val['IAE_'+label] = abs(e[:, :, i]).sum(axis=0)*STEP*3600
        val['ISE_'+label] = (e[:, :, i]**2).sum(axis=0)*STEP*3600
    return val


def tune():
    rows = []
    for n in (4, 8):
        for r in (1., 4., 16.):
            controller = Policy('Tuned', n, r)
            score = []
            for j in range(3):
                inputs = perturbations('Joint'+str(j), seed=61013, count=60)
                x, u = simulate(controller, inputs)
                score.append(metrics(x, u)['stage_sum'].mean())
            rows.append(dict(n=n, r=r, validation_score=float(np.mean(score))))
    winner = min(rows, key=lambda x: x['validation_score'])
    return winner, rows


def difference(h, a):
    # Paired t interval for means. Exact binomial marginal intervals
    # with Bonferroni for gains/losses, including no discordant pairs.
    n = len(h['success'])
    wins = int(((h['success']==0)&(a['success']==1)).sum())
    losses = int(((h['success']==1)&(a['success']==0)).sum())
    def limits(k):
        return (0. if not k else beta.ppf(.0125, k, n+1-k),
                1. if k == n else beta.ppf(.9875, k+1, n-k))
    lo, hi = limits(wins)
    ll, ul = limits(losses)
    result = {'wins':wins, 'losses':losses, 'delta_return':(wins-losses)/n,
              'delta_return_95':[lo-ul,hi-ll]}
    for key in ('L1', 'L2sq', 'IAE_B', 'IAE_T', 'stage_sum'):
        d = a[key]-h[key]
        half = t.ppf(.975, n-1)*d.std(ddof=1)/np.sqrt(n)
        result[key+'_delta'] = d.mean()
        result[key+'_delta_95'] = [d.mean()-half,d.mean()+half]
    return result


def describe(h, m, grid):
    common = (h['success'] == 1) & (m['success'] == 1)
    row = dict(returns=int(m['success'].sum()), total=len(common), common=int(common.sum()))
    for k, value in m.items():
        if k == 'success':
            continue
        finite = value[np.isfinite(value)]
        row[k+'_mean'] = finite.mean() if finite.size else None
        row[k+'_max'] = finite.max().item() if finite.size else None
    for k in ('L1', 'L2sq'):
        d = m[k]-h[k]
        row['higher_'+k] = int((d>1e-8).sum())
        row['higher_common_'+k] = int((common & (d>1e-8)).sum())
        row['common_delta_'+k] = d[common].mean() if common.any() else None
    row['wins'] = int(((h['success']==0)&(m['success']==1)).sum())
    row['losses'] = int(((h['success']==1)&(m['success']==0)).sum())
    if not grid:
        row.update(difference(h, m))
    return row


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    winner, rows = tune()
    print('Tuning', rows, flush=True)
    summary = dict(tuning=rows, selection=winner, steady=X0.tolist(), gain=K.tolist(),
                   vertices=Z.tolist(), open_loop=np.linalg.eigvals(A).tolist(),
                   closed_loop=np.linalg.eigvals(A-B@K).tolist())
    policies = [Policy(k) if k != 'Tuned' else Policy(k, winner['n'], winner['r']) for k in KINDS]
    with (out/'trials.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        first = True
        for name in ('Initial', 'Spike', 'Joint0', 'Joint1', 'Joint2'):
            summary[name] = {}
            inputs = perturbations(name)
            for ctrl in policies:
                x, v = simulate(ctrl, inputs)
                m = metrics(x, v)
                if ctrl.kind == 'Huber':
                    h = m
                row = describe(h, m, name in ('Initial', 'Spike'))
                summary[name][ctrl.kind] = row
                print(name, ctrl.kind, row['returns'], row['L1_mean'], row['L2sq_mean'],
                      row['IAE_B_mean'], row['IAE_T_mean'], flush=True)
                if first:
                    writer.writerow(['experiment','control','id','B0_offset','T0_offset',
                                     'B0_error','T0_error','feed_C',*m])
                    first = False
                initial, noise, feed, case = inputs
                for j in range(len(initial)):
                    writer.writerow([name, ctrl.kind, j, *initial[j, 1:3], *noise[0, j, 1:3],
                                     feed[j], *[format(z[j], '.12g') for z in m.values()]])
    summary['solver'] = {c.kind:{'iterations': c.iterations,'max_residual':c.max_residual}
                         for c in policies if c.iterations}
    (out/'summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, default=OUT)
    main(parser.parse_args().out)
