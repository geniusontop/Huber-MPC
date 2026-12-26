"""Rebuild supplied experiment files, figures, and arithmetic checks."""
from pathlib import Path
import os,sys,subprocess,concurrent.futures
here=Path(__file__).resolve().parent
data=here/'data'
data.mkdir(exist_ok=True)
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(job):
    s,*args=job.split()
    print('Running',job,flush=True)
    subprocess.run([sys.executable,str(here/s),*args],cwd=data,env=env,check=True)
if __name__=='__main__':
    todo=['reactor_tests.py sensitivity','sizing.py','holdout.py','reactor_tests.py grid',
        'reactor_tests.py paired','reactor_tests.py independent','reactor.py','certificates.py',
        'scalar.py','effort.py','multi.py','inverse.py','modal_effort.py','equal_radii.py','sharpness.py']
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(run,todo))
    run('compare_effort.py')
    run('figures.py')
    run('audit.py')
    print('Reproduction finished.')
