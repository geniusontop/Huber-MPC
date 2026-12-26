"""Regenerate the fixed-peak and full-limit return table from trial records."""
import csv
import gzip
from pathlib import Path
from collections import defaultdict
from statistics import mean

root = Path(__file__).resolve().parents[1] / 'results' / 'sensitivity'
groups = defaultdict(dict)
with gzip.open(root/'raw.csv.gz','rt') as stream:
    for row in csv.DictReader(stream):
        g = groups[row['scenario'],row['method']]
        assert row['trial'] not in g
        g[row['trial']] = row
methods = ['Huber','Matched','Retuned','Physical','Tuned']
labels = ['Initial jump','One false reading','Two false readings','Feed temperature','Feed concentration',
          'Jacket lag','Jacket lag and rate limit','Sensor lag','Temperature noise','Concentration noise',
          'Temperature bias','Heat transfer','Rate coefficient','Delay of 0.25 s','Delay of 1 s','Delay of 3 s',
          'Delay of 6 s','One sample old','Period jitter','Packet loss','Combined']
keys = 'jump spike double feedT feedC jacket slew sensor Tnoise Cnoise bias transfer kinetic delay025 delay1 delay3 delay6 oldReading jitter loss joint'.split()
def ok(row):
    return bool(float(row['ok']))
assert len(keys)==len(labels)==21 and len(groups)==105
with (root/'table6.tex').open('w') as stream:
    for case,label in zip(keys,labels):
        arms=[groups[case,m] for m in methods]
        assert all(len(a)==1000 and set(a)==set(arms[0]) for a in arms)
        counts=[sum(map(ok,a.values())) for a in arms]
        print(' & '.join([label]+list(map(str,counts)))+r'\\',file=stream)
        if case=='jump':
            common=[i for i in arms[0] if all(ok(a[i]) for a in arms)]
            print('Paired jump means for',len(common),'common returns')
            for name,a in zip(methods,arms):
                print(name,{field:mean(float(a[i][field]) for i in common)
                           for field in ['last_outside_s','peak_T','peak_J','IAE','ISE','I1','I2']})

