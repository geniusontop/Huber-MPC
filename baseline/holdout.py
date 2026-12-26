"""Additional paired trials on the declared X=0.25 design. No retuning within the trials."""
from reactor import *
from sizing import peak
import csv
def run():
    X,X0,d=.25,.01,60
    lo,hi,j=peak(a,base_law['K'],0.,0.,X,X0,d,1,b*5.)
    # Huber-only minimum for the clean deadline, ignoring arbitrary spikes.
    low,high=0.,3.
    for _ in range(60):
        m=(low+high)*.5; p=make_law(m/base_law['M'])
        x=X
        for dummy in range(d):
            x=a*x+b*command(x,'Huber',p)
        if x<=X0:high=m
        else:low=m
    print('Huber clean minimum',high,'reduction',1-lo/high,'upper endpoint reduction',1-hi/high,flush=True)
    (out/'deadline_minimum.json').write_text(json.dumps(dict(clean_Huber_minimum=float(high),
         clean_matched_minimum=lo,burst_ceiling=hi,reduction=1-lo/high),indent=2)+'\n')
    rng=np.random.default_rng(1940726)
    trials=1000
    amp=rng.uniform(-1.,1.,trials)
    noise=rng.uniform(-.002,.002,(periods,trials))
    summary=[];data=[]
    for clock in (.99,1.,1.01):
        law=make_law(hi/base_law['M'])
        law['dt']=dt*clock
        for sc,scale in [('spike',1.),('jump',X),('pulse',X*heat/b)]:
            allres=[simulate(l,sc,amp*scale,law,noise=noise) for l in labels]
            ok=np.array([r['success'] for r in allres])
            h,q,p=ok
            better=sum(q&~h);worse=sum(h&~q)
            pl,pu=binomtest(better,trials).proportion_ci(.975)
            ml,mu1=binomtest(worse,trials).proportion_ci(.975)
            summary.append([clock,sc,*ok.sum(axis=1),better,worse,pl-mu1,pu-ml,sum(q&~p),sum(p&~q)])
            print(*summary[-1],flush=True)
            for i in range(trials):
                data.append([clock,sc,i,amp[i]*scale,*ok[:,i].astype(int),*[r['exit_time'][i] for r in allres],
                    *[r['ia_u'][i] for r in allres],*[r['iu2'][i] for r in allres]])
    writer('validation_summary.csv',['clock','scenario','Huber','Matched','Physical','matched_only_vs_H','H_only_vs_matched','low_diff_H','high_diff_H','matched_only_vs_P','P_only_vs_matched'],summary)
    writer('validation_trials.csv',['clock','scenario','id','amplitude','H_ok','M_ok','P_ok','H_exit_min','M_exit_min','P_exit_min',
        'H_ia_u','M_ia_u','P_ia_u','H_iu2','M_iu2','P_iu2'],data)
if __name__=='__main__':run()
