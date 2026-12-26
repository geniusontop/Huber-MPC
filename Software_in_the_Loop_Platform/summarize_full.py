"""Summarize a completed clock-paced cohort separately from the short trials."""
from pathlib import Path
import csv
import numpy as np
from analysis import stats
from supervisor import dump, DT

def main():
    dst = Path('results/wall')
    rows = list(csv.DictReader((dst/'full.csv').open()))
    elapsed = float((dst/'full_elapsed.txt').read_text())
    assert elapsed >= 100*DT and len(rows)==300
    records = []
    timing = []
    for name in ('Huber','Matched','Physical'):
        g = [r for r in rows if r['method']==name]
        assert [int(x['k']) for x in g]==list(range(100))
        for i,r in enumerate(g):
            assert int(r['release_ns'])-int(g[0]['release_ns'])==round(DT*i*1e9)
            assert int(r['finish_ns'])-int(r['start_ns'])==int(r['total_ns'])
            assert int(r['finish_ns']) > int(r['measure_ns'])
            assert int(r['miss'])==int(int(r['finish_ns'])>int(r['release_ns'])+round(DT*1e9))
        last = g[-1]
        records.append(dict(method=name,returned=int(last['exit']=='0' and int(last['streak'])>=10),
                       misses=sum(int(x['miss']) for x in g), failed_exchanges=sum(x['status']!='ok' for x in g),
                       **{k:last[k] for k in ['streak','exit','peak','T_end','c_end','iae','ise','I1','I2']}))
        for key in ['compute_ns','rtt_ns','transport_ns','solve_ns','total_ns','late_ns','jitter_ns','cpu_host']:
            data = [float(r[key]) for r in g if r[key]!='']
            if data:timing.append(dict(method=name,metric=key,**stats(data)))
            if key=='jitter_ns':timing.append(dict(method=name,metric='abs_jitter_ns',**stats(np.abs(data))))
    dump(dst/'full_returns.csv',records)
    dump(dst/'full_statistics.csv',timing)
    for r in records:print(r)

if __name__ == '__main__':
    main()

