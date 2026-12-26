"""Paired comparisons, discretization tests, and control sensitivities."""
from reactor import *
from pathlib import Path
from scipy.stats import binomtest
def grid_check():
    rows=[]
    for sc in ('spike','jump','pulse','double'):
        amp=np.arange(-200,201)/100
        for law in labels:
            r=simulate(law,sc,amp)
            r2=simulate(law,sc,amp,substeps=48)
            assert np.array_equal(r['success'],r2['success'])
            assert np.array_equal(np.isnan(r['exit_time']),np.isnan(r2['exit_time']))
            rows+= [[sc,law,v,int(r['success'][i]),r['exit_time'][i],r2['exit_time'][i],r['peak'][i]] for i,v in enumerate(amp)]
            runs=amp[r['success']]
            print('grid',sc,law,len(runs),min(runs),max(runs),'components',np.sum(np.diff(runs)>.0101)+1,flush=True)
    writer('reactor_grid.csv',['scenario','law','amplitude','success','exit_min_24','exit_min_48','peak_until_stop_24'],rows)
def paired():
    rng=np.random.default_rng(81341)
    trials=1000
    amp=rng.uniform(-1.,1.,trials)
    noise=rng.uniform(-.005,.005,(periods,trials));noise[0]=0.
    rows=[];summary=[]; comparisons=[]
    for sc in ('spike','jump','pulse','double'):
        rs={}
        for lab in labels:
            r=simulate(lab,sc,amp,noise=noise)
            rs[lab]=r
            n=int(sum(r['success']))
            exited=int(np.isfinite(r['exit_time']).sum())
            low,high=binomtest(n,trials).proportion_ci(method='wilson')
            summary.append([sc,lab,n,exited,trials-n-exited,low,high])
            rows+=[[sc,lab,i,amp[i],int(r['success'][i]),r['exit_time'][i],r['peak'][i],r['ia_u'][i],r['iu2'][i]] for i in range(trials)]
            print('random',*summary[-1],flush=True)
        for i,j in [('Matched','Huber'),('Physical','Matched')]:
            dif=rs[i]['success'].astype(int)-rs[j]['success'].astype(int)
            wins,losses=(dif>0).sum(),(dif<0).sum()
            # Conservative simultaneous Clopper-Pearson intervals for two discordant proportions.
            l1,u1=binomtest(wins,trials).proportion_ci(.975)
            l2,u2=binomtest(losses,trials).proportion_ci(.975)
            comparisons.append([sc,i,j,wins,losses,dif.mean(),l1-u2,u1-l2])
    writer('paired_trials.csv',['scenario','law','trial','amplitude','success','first_exit_min','peak_until_stop','ia_u_until_stop','iu2_until_stop'],rows)
    writer('paired_summary.csv',['scenario','law','success','exit','other','wilson_low','wilson_high'],summary)
    writer('differences.csv',['scenario','A','B','A_only','B_only','A_minus_B','conservative_low','conservative_high'],comparisons)
def sensitivity():
    # All 3 laws, including tunings that fail to stabilize the nominal local model.
    # Allow a fixed mismatch of +/- 5% in dt with the controller held unchanged.
    # No random jitter. Exact state after one spike.
    rows=[]
    for a_dt in [.95,1.,1.05]:
        for n in (3,4,5):
            for weight in (.02,.022,.025,.03,.04,.06,.1):
                for delta in (.5,1.,2.):
                    l=make_law(delta,weight,n)
                    l['dt']=dt*a_dt
                    for lab in labels:
                        q=simulate(lab,'spike',[-1.,1.],law=l)
                        for i,amp in enumerate([-1.,1.]):
                            rows.append([a_dt,n,weight,delta,l['K'],l['M'],int(l['K']>a-1),lab,amp,int(q['success'][i]),q['exit_time'][i]])
    writer('sensitivity.csv',['dt_ratio','N','beta','delta','nominal_K','nominal_M','nominal_local','law','reading_error_K','returned','exit_min'],rows)
    for ratio in (.95,1.,1.05):
        for lab in labels:
            sub=[z for z in rows if z[0]==ratio and z[7]==lab and z[6]]
            print('sensitivity',ratio,lab,sum(z[9] for z in sub),len(sub),flush=True)
def independent():
    # Integrate all +/-1 nominal scenarios with an adaptive method, stop at the continuous band event.
    def event(t,y):return band-abs(y[1]-ts)
    event.terminal=True;event.direction=-1
    rows=[]
    for sc in ('spike','jump','pulse','double'):
        for which in labels:
            for amp in [-1.,1.]:
                y=[cs,ts+(amp if sc=='jump' else 0)]
                rk=simulate(which,sc,[amp],full=True)
                bytime={q[1]:q for q in rk['tracks']}
                hit=np.nan;maxc=0.;maxt=0.;count=0
                for j in range(periods):
                    e=amp if (sc=='spike' and j==0) or (sc=='double' and j<2) else 0.
                    f=amp if (sc=='pulse' and j==0) else 0.
                    z=ell@(np.array(y)-[cs,ts])
                    u=command(z+e,which)
                    res=solve_ivp(lambda _,w:rhs(*w,u,f),(0.,dt),y,method='DOP853',rtol=1.e-12,atol=[1e-14,1e-11],events=event)
                    assert res.success
                    y=res.y[:,-1]
                    if res.status==1:
                        hit=j*dt+res.t[-1];break
                    count=count+1 if abs(y[1]-ts)<=.1 and abs(y[0]-cs)<=.001 else 0
                    if j+1 in bytime:
                        maxc=max(maxc,abs(y[0]-bytime[j+1][3]))
                        maxt=max(maxt,abs(y[1]-bytime[j+1][4]))
                success=np.isnan(hit) and count>=10
                assert success==rk['success'][0] and np.isnan(hit)==np.isnan(rk['exit_time'][0])
                rows.append([sc,which,amp,success,hit,rk['exit_time'][0],maxt,maxc])
    writer('integration_check.csv',['scenario','law','amplitude','success','exit_dop853_min','exit_rk4_min','max_common_sample_T_difference','max_common_sample_c_difference'],rows)
    print('adaptive versus fixed step',max(x[-2] for x in rows),max(x[-1] for x in rows),np.nanmax([abs(x[4]-x[5]) for x in rows]))
if __name__=='__main__':
    import sys
    opts=sys.argv[1:] or ['grid','paired','sensitivity','independent']
    for t in opts:
        {'grid':grid_check,'paired':paired,'sensitivity':sensitivity,'independent':independent}[t]()
