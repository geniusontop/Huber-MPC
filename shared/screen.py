"""Exploratory search for an example with both coupling and nonlinear feedback."""
from study import GRID, OUT, TOL, Problem, np, trial, csv

SELECTION = [(0.08,.70),(.08,.75),(.08,.65),(.08,.80),(.12,.50),
             (.12,.60),(.15,.45),(.18,.40),(.20,.30)]


def screen():
    x = np.array([(i,j) for i in range(112) for j in range(112-i)])/GRID
    x = x[x.sum(axis=1)>.52]
    OUT.mkdir(exist_ok=True)
    with (OUT/'screen.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['beta','delta','n','future','future_and_strict_J2',
                         'future_and_strict_both','strict_J2'])
        for b,d in SELECTION:
            p = Problem(b,d)
            h,_ = trial(p,x,True)
            q,_ = trial(p,x,False)
            lower = h['J2']>q['J2']+TOL
            both = h['future'] & lower
            writer.writerow([b,d,len(x),h['future'].sum(),both.sum(),
                             (both & (h['J1']>q['J1']+TOL)).sum(),lower.sum()])


if __name__=='__main__':
    screen()
