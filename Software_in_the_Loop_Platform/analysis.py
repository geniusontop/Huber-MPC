"""Recompute timing summaries, keeping raw measurements and pauses distinct."""
import csv,sys,json,subprocess,platform,time,gzip
from pathlib import Path
import numpy as np
import psutil
from supervisor import names,dump,DT
def stats(values):
    y=np.asarray(values)
    return dict(n=len(y),mean=y.mean(),median=np.median(y),sd=y.std(ddof=1),p95=np.quantile(y,.95),p99=np.quantile(y,.99),maximum=y.max())
def wall():
    out=[];runs=[]
    for load in (0,2):
        rows=list(csv.DictReader(open(f'results/wall/load{load}.csv')))
        assert len(rows)==144 and all(r['status']=='ok' for r in rows)
        for name in ['all','Huber','Matched','Physical']:
            trial=[r for r in rows if name in ['all',r['method']]]
            for key in ['compute_ns','rtt_ns','transport_ns','solve_ns','total_ns','late_ns','jitter_ns','cpu_host','ctl_rss','sim_rss','supervisor_rss','ctl_cpu','sim_cpu','supervisor_cpu']:
                x=[float(r[key]) for r in trial if r[key]!='']
                out.append(dict(workers=load,law=name,metric=key,**stats(x)))
                if key=='jitter_ns':out.append(dict(workers=load,law=name,metric='abs_jitter_ns',**stats(np.abs(x))))
            if name=='all':continue
            for e in ('jump','spike'):
                group=[r for r in trial if r['event']==e]
                assert len(group)==24 and list(map(lambda r:int(r['k']),group))==list(range(24))
                r=group[-1]
                runs.append(dict(workers=load,law=name,event=e,misses=sum(int(x['miss']) for x in group),
                       inside_last3=int(int(r['streak'])>=3),**{k:r[k] for k in ['peak','exit','streak','iae','ise','I1','I2','T_end','c_end']}))
    dump('results/wall/statistics.csv',out);dump('results/wall/short_runs.csv',runs)
    record_system('results/wall/short_system.json')
def benchmark():
    s=subprocess.check_output(['build/controller','bench'])
    with gzip.open('results/times.csv.gz','wb') as f:f.write(s)
    rows=list(csv.DictReader(s.decode().splitlines()))
    out=[]
    for i,name in enumerate(names[:6]):
        x=sorted([r for r in rows if int(r['method'])==i],key=lambda r:int(r['block']))
        assert len(x)==1200
        a=np.array([float(r['ns_per_call']) for r in x])
        out.append(dict(method=name,**stats(a),batches_over_DT=int(sum(256*a>DT*1e9))))
    for r in range(0,len(rows),6):
        block=sorted(rows[r:r+6],key=lambda x:int(x['method']))
        for i,j in [(0,1),(2,5),(3,4)]:
            assert abs(float(block[i]['sum'])-float(block[j]['sum']))<1e-7
    dump('results/benchmark.csv',out)
    record_system('results/system.json')

def record_system(file):
    import importlib.metadata as md
    cpu=open('/proc/cpuinfo').read().split('model name')[1].split('\n')[0].split(':')[-1].strip()
    specs=dict(cpu=cpu,logical=psutil.cpu_count(),physical=psutil.cpu_count(False),
      ram_bytes=psutil.virtual_memory().total,os=platform.freedesktop_os_release()['PRETTY_NAME'],
      kernel=platform.release(),python=platform.python_version(),timer=time.get_clock_info('monotonic').resolution,
      gcc=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],
      openmodelica=Path('.fmu/version').read_text().strip(),
      libraries={k:md.version(k) for k in ['numpy','scipy','matplotlib','psutil','pillow']})
    Path(file).write_text(json.dumps(specs,indent=2)+'\n')
if __name__=='__main__':
    if '--wall-only' not in sys.argv:benchmark()
    if '--bench-only' not in sys.argv:wall()
