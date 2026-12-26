"""Reconstruct the five reactor tables from trial records, independently of the summaries."""
import csv
from collections import defaultdict
from math import isfinite
from pathlib import Path
from scipy.stats import beta

ROOT = Path(__file__).resolve().parent/'data'
LAWS = ('Huber','Matched','Physical')
EVENTS = ('spike','jump','pulse','double')


def rows(name):
    with (ROOT/(name+'.csv')).open(encoding='utf-8',newline='') as stream:
        yield from csv.DictReader(stream)


def paired_interval(wins,losses,n):
    # Two exact 97.5% intervals. Use the opposite endpoints in the difference.
    def limits(count):
        lo = 0. if count==0 else beta.ppf(.0125,count,n-count+1)
        hi = 1. if count==n else beta.ppf(.9875,count+1,n-count)
        return lo,hi
    wl,wh = limits(wins)
    ll,lh = limits(losses)
    return tuple(round(100*z,1) for z in (wl-lh,wh-ll))


def check():
    table1 = [[76,401,190],[60,75,189],[187,235,387],[31,40,94]]
    g = defaultdict(dict)
    for r in rows('reactor_grid'):
        g[r['scenario'],r['law']][r['amplitude']] = int(r['success'])
        assert isfinite(float(r['exit_min_24']))==isfinite(float(r['exit_min_48']))
    for event,expected in zip(EVENTS,table1):
        sets = [g[event,law] for law in LAWS]
        assert all(len(v)==401 for v in sets)
        assert [sum(v.values()) for v in sets]==expected
        assert all(sets[0][i]<=sets[1][i] for i in sets[0])

    table2 = [(338,623,916,0,738,0,53.8,61.3),(277,701,342,631,761,0,4.4,8.5),
              (876,53,936,0,936,0,4.0,7.9),(157,828,182,799,429,142,1.1,3.8)]
    broad = defaultdict(dict)
    for r in rows('paired_trials'):
        broad[r['scenario'],r['trial']][r['law']]=r
    common = defaultdict(list)
    for event,expected in zip(EVENTS,table2):
        sample = [broad[event,str(i)] for i in range(1000)]
        counts = []
        for law in LAWS:
            counts += [sum(int(s[law]['success']) for s in sample),
                       sum(isfinite(float(s[law]['first_exit_min'])) for s in sample)]
        diffs = [int(s['Matched']['success'])-int(s['Huber']['success']) for s in sample]
        assert tuple(counts)+paired_interval(diffs.count(1),diffs.count(-1),1000)==expected
        for s in sample:
            if all(int(s[law]['success']) for law in LAWS[:2]):
                common['broad',event].append(tuple(float(s[law][col]) for col in
                    ('ia_u_until_stop','iu2_until_stop') for law in LAWS[:2]))

    table3 = [(250,1000,792,750,0),(823,1000,1000,177,0),(829,1000,1000,171,0),
              (241,1000,798,759,0),(823,1000,1000,177,0),(823,999,1000,176,0),
              (228,1000,803,772,0),(823,1000,1000,177,0),(818,995,1000,177,0)]
    selected=defaultdict(list)
    for r in rows('validation_trials'):
        selected[float(r['clock']),r['scenario']].append(r)
    for i,clock in enumerate((.99,1.,1.01)):
        for j,event in enumerate(EVENTS[:3]):
            sample=selected[clock,event]
            assert len(sample)==1000
            ok=tuple(sum(int(s[c+'_ok']) for s in sample) for c in 'HMP')
            diffs=[int(s['M_ok'])-int(s['H_ok']) for s in sample]
            win,loss=diffs.count(1),diffs.count(-1)
            assert (*ok,win,loss)==table3[3*i+j]
            if clock==1.:
                assert paired_interval(win,loss,1000)==[(72.3,78.9),(14.6,20.6),(14.5,20.5)][j]
                for s in sample:
                    if int(s['M_ok']) and int(s['H_ok']):
                        common['selected',event].append(tuple(float(s[c]) for c in
                                                 ('H_ia_u','M_ia_u','H_iu2','M_iu2')))

    table4=[(338,3.70,5.82,64),(277,2.84,7.18,0),(876,3.70,9.08,0),(157,4.48,11.13,0),
            (241,6.10,9.14,51),(823,3.63,8.46,0),(823,3.39,7.92,0)]
    assert len(common)==7
    for cases,expected in zip(common.values(),table4):
        h,q,hh,qq=map(sum,zip(*cases))
        assert (len(cases),round(100*(1-q/h),2),round(100*(1-qq/hh),2),
                sum(c[3]-c[2]>1e-9 for c in cases))==expected

    table5=[(70,80,75,10,0),(65,77,75,13,1),(44,57,75,14,1)]
    stable=defaultdict(lambda:defaultdict(dict))
    for r in rows('sensitivity'):
        if int(r['nominal_local']):
            key=tuple(r[col] for col in ('N','beta','delta','reading_error_K'))
            stable[float(r['dt_ratio'])][key][r['law']]=int(r['returned'])
    for ratio,expected in zip((.95,1.,1.05),table5):
        cases=stable[ratio].values()
        assert len(cases)==84
        counts=tuple(sum(s[law] for s in cases) for law in LAWS)
        diffs=[s['Matched']-s['Huber'] for s in cases]
        assert (*counts,diffs.count(1),diffs.count(-1))==expected
    print('Tables 1–5 agree with the individual reactor trials.')


if __name__ == '__main__':
    check()
