"""Arithmetic and output checks independent of plotting."""
from pathlib import Path
from fractions import Fraction as F
from scalar import facets,correction
import csv,json
root=Path(__file__).parent/'data'
def read(name):
    with (root/(name+'.csv')).open() as fp: return list(csv.DictReader(fp))
p=facets(F('1.9'),F('.025'),4)
def deadline(M):
    d=M/p[-1][-1]
    x=F('.25')
    for _ in range(60):
        x=F('1.9')*x-correction(x,p,d,F(1))
    return x
assert deadline(F('.2828013421'))>F('.01')>deadline(F('.2828013422'))
# A separate analytic test of the scalar deadline cap by the extreme input sequence.
K=p[0][1]
for M,side in [(F('.2250005411'),1),(F('.2250005412'),-1)]:
    x=F('.25');m=0
    for j in range(60):
        m+=int(K*x>M)
        x=F('1.9')*x-min(K*x,M)
    assert side*(x-F('.01'))>0 and m==17
assert F('.25')-F('1.9')*F('.01')==F('.231')
grid=read('parameter_grid')
assert len(grid)==5040
assert [sum(int(t[c]) for t in grid) for c in ['locally_stable','smaller_RH','spike_can_defeat_H_only']]==[2149,496,50]
v=read('validation_trials')
assert len(v)==9000
for line in read('validation_summary'):
    sub=[t for t in v if t['clock']==line['clock'] and t['scenario']==line['scenario']]
    assert len(sub)==1000
    for j,k in zip(['H_ok','M_ok','P_ok'],['Huber','Matched','Physical']):
        assert sum(int(t[j]) for t in sub)==int(line[k])
r=read('design_summary')
assert len(r)==90
for key,value in [('Huber',2397),('Physical',3384),('Matched',3618)]:
    assert sum(int(x['return_at_100']) for x in r if x['endpoint']=='maximum' and x['law']==key)==value
assert len(read('reactor_grid'))==4812
assert len(read('paired_trials'))==12000
assert len(read('sensitivity'))==1134
assert len(read('inverse_tests'))==300
print('Exact brackets, scalar counts, reactor summaries and array lengths passed.')
efforts=read('effort_grid')
assert len(efforts)==3472
for row in efforts:
    for key in ('x1','u1','u2'):
        assert float(row[key+'_Q'])<=float(row[key+'_H'])*(1+1e-10)+1e-12
eff=json.loads((root/'effort.json').read_text())
assert eff['strict_parameters']==496 and eff['cap_checks']==10745
assert 16.82<eff['savings_percent']['sum_sq_u']<16.83
print('Effort comparisons passed.')
me=json.loads((root/'modal_effort.json').read_text())
eh,eq=[F(me[s]['exact_total']) for s in ('Huber','Matched')]
assert F('.7994924')<eh<F('.7994925') and F('.6878545')<eq<F('.6878546')
assert F('13.9635')<100*(1-eq/eh)<F('13.9636')
assert all(k<lim for k,lim in zip(me['gains'],me['gain_bounds']))
print('Three-input physical effort and gain checks passed.')
eqr=json.loads((root/'equal_radii.json').read_text())
assert eqr['R_H']==eqr['R_Q']==eqr['M']==6
assert F(eqr['Huber']['J2'])==F(850644,30613)<F(7056,253)==F(eqr['Matched']['J2'])
assert F(eqr['Matched']['J1'])<F(eqr['Huber']['J1'])
print('Equal-radius example passed.')
sharp=read('sharpness')
assert len(sharp)==1184 and max(int(r['halvings']) for r in sharp)==10
assert all(float(r['J2_Q_minus_H'])>0 for r in sharp)
assert len({(r['a'],r['N'],r['beta']) for r in sharp})==len(sharp)
print('All 1,184 sharpness examples passed.')
from check_tables import check
check()
