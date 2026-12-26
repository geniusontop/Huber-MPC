"""Cross-solver comparison. Uses baseline feedback on each plant's own measurements."""
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import root
from scipy.integrate import solve_ivp
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'baseline'))
import reactor as rk
from . import Reactor, CS, TS, DT

DATA = ROOT / 'results' / 'openmodelica'
TOL = json.loads(Path(__file__).with_name('tolerances.json').read_text())
EVENTS = ('spike', 'jump', 'pulse', 'double')

def save(name, rows):
    with (DATA / (name + '.csv')).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def regression():
    # A fresh instance must forget the previous run. Check two interleaved
    # instances as well as the zero-time measurement and saturation interface.
    with Reactor() as a, Reactor(T=TS+.2,tau_j=2.,tau_s=1.,rate=.1) as b:
        before = b.read()
        for sign in [1,-1]:
            q = a.step(10*sign,0.,err_t=sign,err_c=sign*.01)
            assert q['T']==TS and q['c']==CS and q['jacket']==300.+5*sign
            assert q['T_m']==TS+sign and q['c_m']==CS+.01*sign
        a.step(.1)
        assert b.read()==before
        seq = [b.step(x) for x in (.2,-.1,.3)]
    with Reactor(T=TS+.2,tau_j=2.,tau_s=1.,rate=.1) as b:
        assert seq==[b.step(x) for x in (.2,-.1,.3)]

def field(x, u=0.):
    with Reactor(c=x[0], T=x[1]) as p:
        q = p.step(u, 0.)
    return 60.*np.array([q['cdot'], q['Tdot']])

def stationary():
    rows = []
    for estimate, t in zip([[.9, 325.], [.5, 350.], [.2, 370.]], rk.roots):
        eq = root(field, estimate, tol=1.e-12)
        assert np.max(np.abs(eq.fun)) < 1.e-9
        c = 1./(1.+rk.rate(t))
        with Reactor(T=t, c=c) as p:
            q = p.step(0., seconds=5*DT)
        rows.append(dict(T_rk=t, c_rk=c, T_om=eq.x[1], c_om=eq.x[0],
                         T_drift_5=q['T']-t, c_drift_5=q['c']-c))
    save('stationary', rows)
    x = np.array([CS, TS])
    dc, dT, du = [1.e-5, 0], [0, 1.e-4], 1.e-4
    A = np.column_stack([(field(x+d)-field(x-d))/(2*max(d)) for d in [dc, dT]])
    B = (field(x, du)-field(x, -du))/(2*du)
    D = expm(np.block([[A, B[:,None]], [np.zeros((1, 3))]]) * DT/60)
    matrices = {}
    for name, est, ref in [('A', A, rk.Ac), ('B', B, rk.Bc),
                           ('eig_A', np.sort(np.linalg.eigvals(A)), np.sort(rk.vals)),
                           ('Ad', D[:2,:2], rk.Ad), ('Bd', D[:2,2], rk.Bd),
                           ('eig_Ad', np.sort(np.linalg.eigvals(D[:2,:2])), np.sort(np.linalg.eigvals(rk.Ad)))]:
        matrices[name] = dict(om=est.tolist(), baseline=ref.tolist(),
                              max_difference=float(abs(est-ref).max()))
    (DATA / 'linearization.json').write_text(json.dumps(matrices, indent=2)+'\n')
    return dict(stationary_T_K=max(max(abs(r['T_drift_5']),abs(r['T_om']-r['T_rk'])) for r in rows),
                stationary_c_mol_L=max(max(abs(r['c_drift_5']),abs(r['c_om']-r['c_rk'])) for r in rows),
                matrix_element_and_eigenvalue_abs=max(m['max_difference'] for m in matrices.values()))

def errors(tracks):
    out = {}
    for key in ('T', 'c'):
        a = np.array([r[key+'_rk'] for r in tracks])
        b = np.array([r[key+'_om'] for r in tracks])
        out.update({key+'_max':float(abs(a-b).max()), key+'_rms':float(np.sqrt(np.mean((a-b)**2))),
                    key+'_max_relative':float(np.max(abs((a-b)/a)))})
    return out

def open_loop():
    rows = []
    for label, jump, u, f in [('jump',.1,[0.]*3,[0.]*3), ('jacket',0.,[.1,-.1,0.],[0.]*3),
                              ('feed',0.,[0.]*3,[.2,0.,0.]), ('saturation',0.,[7.,-9.],[0.,0.])]:
        c, t = CS, TS+jump
        with Reactor(T=t) as p:
            for k, (cmd, feed) in enumerate(zip(u, f)):
                actual = min(5., max(-5., cmd))
                for _ in range(24):
                    c,t = rk.propagate(c,t,actual,feed,rk.dt/24)
                d = p.step(cmd, feed_t=feed)
                assert abs(d['jacket']-300.-actual) < 1.e-10
                rows.append(dict(profile=label,k=k+1,cmd=cmd,feed=feed,jacket=d['jacket'],
                                 T_rk=t,c_rk=c,T_om=d['T'],c_om=d['c']))
    save('open_loop', rows)
    return errors(rows)

def extended():
    """Numerical cross-check of nonlinear extensions with a separate adaptive solution."""
    rows = []
    y = np.array([CS,TS+.1,300.,CS,TS+.1])
    with Reactor(T=y[1],kin=1.002,ua=.999,tau_j=3.,tau_s=1.5,rate=.15) as p:
        for k, u in enumerate([.7,-.8,0.]):
            def rhs(t, y):
                c, T, J, cf, Tf = y
                r = 1.002*rk.rate(T)*c
                return [(1.001-c-r)/60, (350.1-T+rk.h*r+.999*rk.heat*(J-T))/60,
                        max(-.15,min(.15,(300+u-J)/3)), (c-cf)/1.5, (T-Tf)/1.5]
            sol = solve_ivp(rhs,(0.,DT),y,rtol=2.e-13,atol=1.e-14,method='DOP853',max_step=.2)
            assert sol.success
            y = sol.y[:,-1]
            q = p.step(u,feed_t=.1,feed_c=.001,err_t=-.2,err_c=.0001)
            for var, ref in zip(['c','T','jacket','c_m','T_m'],y+[0,0,0,.0001,-.2]):
                rows.append(dict(k=k+1,variable=var,DOP853=ref,OM=q[var],abs_error=abs(q[var]-ref)))
    save('extended',rows)
    return dict(extended_T_K=max(r['abs_error'] for r in rows if not r['variable'].startswith('c')),
                extended_c_mol_L=max(r['abs_error'] for r in rows if r['variable'].startswith('c')))

class _FixedMonitor:
    """Use only in the diagnostic scan. Refine RK4 while checking at 24/period."""
    def __init__(self,T,subdiv):
        self.c,self.T,self.subdiv = CS,T,subdiv

    def __enter__(self):
        return self

    def __exit__(self,*args):
        pass

    def read(self):
        return dict(c=self.c,T=self.T,c_m=self.c,T_m=self.T)

    def step(self,u,seconds,feed_t):
        for _ in range(self.subdiv):
            self.c,self.T = rk.propagate(self.c,self.T,u,feed_t,seconds/(60*self.subdiv))
        return self.read()

def om_run(sc, law, amp, n=24, tol=1.e-11, rk_subdiv=None):
    held = DT/n
    tracks = {}
    peak, i1, i2, run, exit_at = 0.,0.,0.,0,None
    initial = TS+(amp if sc=='jump' else 0.)
    with (Reactor(T=initial,tol=tol) if rk_subdiv is None else _FixedMonitor(initial,rk_subdiv)) as p:
        q = p.read()
        peak = abs(q['T']-TS)
        for k in range(100):
            noise = amp if k < {'spike':1,'double':2,'pulse':0,'jump':0}[sc] else 0.
            feed = amp if k==0 and sc=='pulse' else 0.
            z = rk.L*(q['c_m']-CS)+q['T_m']-TS
            u = float(rk.command(z+noise,law))
            tracks[k] = (q['T'], q['c'], u)
            for i in range(n):
                q = p.step(u,held,feed_t=feed)
                i1 += abs(u)*held/60
                i2 += u*u*held/60
                peak = max(peak,abs(q['T']-TS))
                if peak >= 5.:
                    exit_at = k+(i+1)/n
                    break
            if exit_at is not None:
                break
            run = run+1 if abs(q['T']-TS)<=.1 and abs(q['c']-CS)<=.001 else 0
        else:
            tracks[100] = (q['T'], q['c'], np.nan)
    ok = exit_at is None and run>=10
    return dict(exit=exit_at, success=ok, recovery=101-run if ok else None, I1=i1, I2=i2,
                peak=peak, end_T=q['T'], end_c=q['c']), tracks

def rk_run(sc, law, amp, n=24):
    r = rk.simulate(law,sc,[amp],substeps=n,full=True)
    tr = {q[1]:(q[4],q[3],q[-1]) for q in r['tracks'] if int(q[1])==q[1]}
    success = bool(r['success'][0])
    rec = None
    if success:
        rec = 100
        while rec>1 and abs(tr[rec-1][0]-TS)<=.1 and abs(tr[rec-1][1]-CS)<=.001:
            rec -= 1
    return dict(exit=None if np.isnan(r['exit_time'][0]) else r['exit_time'][0]/rk.dt,
                success=success, recovery=rec, I1=r['ia_u'][0], I2=r['iu2'][0],
                peak=r['peak'][0], end_T=r['final_t'][0], end_c=r['final_c'][0]), tr

def combined(a,b,ident):
    return [dict(**ident,k=k,T_rk=a[k][0],T_om=b[k][0],c_rk=a[k][1],c_om=b[k][1],
                 u_rk=a[k][2],u_om=b[k][2]) for k in sorted(set(a)&set(b))]

def trial(case):
    sc,law,amp = case
    key = dict(event=sc,law=law,amp=amp)
    m, tr = om_run(sc,law,amp)
    r, ref = rk_run(sc,law,amp)
    row = dict(key, **{k+'_om':v for k,v in m.items()}, **{k+'_rk':v for k,v in r.items()})
    res = combined(ref,tr,key)
    row.update(errors(res))
    refines = []
    high,htr = om_run(sc,law,amp,tol=1.e-13)
    for solver, target, v,t in [
        ('FMI',1.e-9,*om_run(sc,law,amp,tol=1.e-9)),('FMI',1.e-11,m,tr),
        ('RK4',12,*rk_run(sc,law,amp,n=12)),('RK4',24,r,ref),
        ('RK4',48,*rk_run(sc,law,amp,n=48))]:
        refines.append(dict(**key,solver=solver,tolerance_or_n=target,
                            success=v['success'],exit=v['exit'],reference_success=high['success'],
                            reference_exit=high['exit'],**errors(combined(t,htr,{}))))
    return row,res,refines

def unit_tests(workers):
    ids = [(sc,l,a) for sc in EVENTS for l in rk.labels for a in (-1.,1.)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        trials = list(pool.map(trial,ids))
    cases = [t[0] for t in trials]
    tracks = [r for t in trials for r in t[1] if r['k']>0]
    refines = [r for t in trials for r in t[2]]
    save('unit_cases',cases)
    save('unit_samples',tracks)
    save('sensitivity',refines)
    def diff(name):
        return max(abs(r[name+'_rk']-r[name+'_om']) for r in cases
                   if r[name+'_rk'] is not None and r[name+'_om'] is not None)
    matches = sum((r['success_rk']==r['success_om']) and
                  ((r['exit_rk'] is None)==(r['exit_om'] is None)) for r in cases)
    checks = dict(exit_intervals=diff('exit'), recovery_intervals=diff('recovery'),
                  effort_abs_K_min=diff('I1'), effort_squared_K2_min=diff('I2'),
                  classification_match_required=matches==len(ids))
    refinements = {}
    for solver,target in sorted({(r['solver'],r['tolerance_or_n']) for r in refines}):
        rr = [r for r in refines if r['solver']==solver and r['tolerance_or_n']==target]
        refinements[solver+' '+str(target)] = dict(max_T=max(r['T_max'] for r in rr),
                 max_c=max(r['c_max'] for r in rr),
                 agreement=sum(r['success']==r['reference_success'] and
                               (r['exit'] is None)==(r['reference_exit'] is None) for r in rr))
    return checks, dict(match=matches, samples=len(tracks), **errors(tracks)), refinements

def grid_row(row):
    sc,law,amp = row['scenario'],row['law'],float(row['amplitude'])
    m, _ = om_run(sc,law,amp)
    old = float(row['exit_min_24'])
    oldexit = np.isfinite(old)
    return dict(event=sc, law=law,amp=amp, success_rk=int(row['success']),
                success_om=int(m['success']),exit_rk=old if oldexit else None,
                exit_om=m['exit']*DT/60 if m['exit'] is not None else None,
                peak_rk=float(row['peak_until_stop_24']),peak_om=m['peak'],
                agree=int(m['success']==bool(int(row['success'])) and oldexit==(m['exit'] is not None)))

def diagnose(rows):
    # Follow up on the largest peak discrepancy. Tightening the solver and
    # refining RK4 separately reveals sensitivity near a delayed exit.
    worst = max(rows, key=lambda r: abs(float(r['peak_om'])-float(r['peak_rk'])))
    case = worst['event'], worst['law'], float(worst['amp'])
    records = []
    for solver, values in [('RK4',[24,48,96]), ('FMI',[1.e-11,1.e-12,1.e-13])]:
        for val in values:
            if solver=='RK4':
                q, _ = om_run(*case,rk_subdiv=val//24)
            else:
                q, _ = om_run(*case,tol=val)
            records.append(dict(event=case[0],law=case[1],amp=case[2],solver=solver,
                                tolerance_or_n=val,**q))
    save('peak_diagnosis',records)
    return dict(event=case[0],law=case[1],amp=case[2],
                max_peak_shift_K=abs(float(worst['peak_om'])-float(worst['peak_rk'])),
                refined_peak_shift_K=abs(records[2]['peak']-records[-1]['peak']))

def grid(workers):
    with (ROOT/'baseline/data/reactor_grid.csv').open() as f:
        inputs = list(csv.DictReader(f))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(grid_row,inputs,chunksize=12))
    save('grid',rows)
    both = [abs(r['exit_rk']-r['exit_om']) for r in rows if r['exit_rk'] and r['exit_om']]
    return dict(peak_diagnosis=diagnose(rows), cases=len(rows),match=sum(r['agree'] for r in rows),
                max_exit_shift_min=max(both), different_exit_step=sum(x>1.e-10 for x in both))

def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--quick', action='store_true', help='skip the 4812-case sweep')
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    global DATA
    if args.quick:
        DATA = ROOT / 'build' / 'quick'
    DATA.mkdir(exist_ok=True,parents=True)
    assert abs(TS-rk.ts)<1.e-10 and abs(CS-rk.cs)<1.e-12 and abs(DT-rk.dt*60)<1.e-10
    regression()
    checks = {**stationary(), **extended()}
    ol = open_loop()
    unit,cl,refinements = unit_tests(args.workers)
    checks.update(unit)
    checks.update(common_sample_T_K=max(ol['T_max'],cl['T_max']),
                  common_sample_c_mol_L=max(ol['c_max'],cl['c_max']))
    summary = dict(compiler=(ROOT/'.fmu/version').read_text().strip(), open=ol, closed=cl,
                   checks=checks, refinement=refinements)
    failures = [k for k,v in checks.items() if
                (v!=TOL[k] if isinstance(v,bool) else v>TOL[k])]
    summary['failed'] = failures
    print(json.dumps(summary,indent=2),flush=True)
    if not args.quick:
        summary['grid'] = grid(args.workers)
        print(summary['grid'])
        (DATA/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    if failures:
        raise SystemExit('Cross-platform tolerance failure: '+str(failures))

if __name__=='__main__':
    main()
