"""One full-length wall-clock cohort. Varying desktop load; stay on schedule through a failure."""
from supervisor import *
def full():
    directory=Path('results/wall')
    directory.mkdir(exist_ok=True)
    from analysis import record_system
    record_system(directory/'full_system.json')
    (directory/'full_elapsed.txt').unlink(missing_ok=True)
    for name in ['full_returns.csv','full_statistics.csv']:
        (directory/name).unlink(missing_ok=True)
    rows=[]
    with ExitStack() as stack:
        labs=[stack.enter_context(Lab()) for _ in range(3)]
        for lab in labs:lab.reset()
        start=ns()+1_000_000_000
        psutil.cpu_percent()
        for k in range(100):
            for i,(lab,m) in enumerate(zip(labs,(1,2,4))):
                release=start+round(DT*k*1e9)+i*100_000_000
                time.sleep(max(0,(release-ns())/1e9))
                r=lab.step(k,m,'spike',-1.,deadline=release)
                rows.append(r)
            load=psutil.cpu_percent()
            for row in rows[-3:]:row['cpu_host']=load
            dump(directory/'full.csv',rows)
            print('sample',k+1,load,flush=True)
        time.sleep(max(0,(start+round(100*DT*1e9)+200_000_000-ns())/1e9))
        (directory/'full_elapsed.txt').write_text(str((ns()-start)/1e9)+'\n')
        for row in rows[-3:]:print(row['method'],row['streak'],row['exit'])
if __name__=='__main__':
    full()
    from summarize_full import main
    main()
