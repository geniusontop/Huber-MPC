from pathlib import Path
import csv,json,math
def check(x,y):
    if x==y:return
    if isinstance(x,dict):
        assert x.keys()==y.keys()
        for k in x:check(x[k],y[k])
    elif isinstance(x,list):
        assert len(x)==len(y)
        for a,b in zip(x,y):check(a,b)
    else:
        a,b=float(x),float(y)
        assert math.isclose(a,b,rel_tol=1e-9,abs_tol=1e-7) or (math.isnan(a) and math.isnan(b)),(x,y)
for f in sorted(Path('baseline/data').glob('*')):
    other=Path('build/replay/data')/f.name
    if f.read_bytes()==other.read_bytes():continue
    print('Numerical rather than byte comparison',f.name)
    if f.suffix=='.json':check(json.loads(f.read_text()),json.loads(other.read_text()))
    else:check(list(csv.reader(f.open())),list(csv.reader(other.open())))
print('All baseline data compared')
