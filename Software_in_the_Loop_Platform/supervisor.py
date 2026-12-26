"""Local sampled closed loops. Start at the repository root."""
import socket, subprocess as sp, sys, os, csv, json, random, time, psutil, argparse
from contextlib import ExitStack,contextmanager
from pathlib import Path
from time import monotonic_ns as ns
from OpenModelica_Reactor_Simulator import Reactor,TS,CS,DT
names=['OnlineHuber','Huber','Matched','OnlinePhysical','Physical','OnlineMatched','Retuned']
host='127.0.0.1'
def encode(d):return (json.dumps(d)+'\n').encode()

def server():
    with socket.socket() as srv:
        srv.bind((host,0));srv.listen()
        print(srv.getsockname()[1],flush=True)
        conn,_=srv.accept()
        with conn,conn.makefile('rb') as f:
            plant=None
            for line in f:
                args=json.loads(line)
                if 'init' in args:
                    if plant:plant.close()
                    plant=Reactor(**args['init'])
                    v=plant.read()
                    elapsed=0
                else:
                    t=ns()
                    v=plant.step(**args)
                    elapsed=ns()-t
                conn.sendall(encode([v,elapsed]))
            if plant:plant.close()

@contextmanager
def child(*cmd):
    p=sp.Popen(cmd,stdout=sp.PIPE)
    try:yield p
    finally:
        p.terminate();p.wait();p.stdout.close()

class Lab:
    def __enter__(self):
        stack=self.stack=ExitStack()
        try:
            ctl=stack.enter_context(child('build/controller','udp',str(os.getenv('CTRL_PORT',0))))
            sim=stack.enter_context(child(sys.executable,__file__,'--server'))
            self.procs=[psutil.Process(p.pid) for p in (ctl,sim)]
            self.sock=stack.enter_context(socket.socket(socket.AF_INET,socket.SOCK_DGRAM))
            self.sock.connect((host,int(ctl.stdout.readline())))
            self.conn=stack.enter_context(socket.create_connection((host,int(sim.stdout.readline())),timeout=5))
            self.file=stack.enter_context(self.conn.makefile('rb'))
            self.seq=-1
            return self
        except BaseException:
            stack.close()
            raise
    def __exit__(self,*_):self.stack.close()
    def sim(self,**args):
        self.conn.sendall(encode(args))
        return json.loads(self.file.readline())
    def reset(self,**config):
        self.v,_=self.sim(init=config)
        self.prev=self.clock=self.streak=self.last=self.iae=self.ise=self.i1=self.i2=0
        self.peak=abs(self.v['T']-TS)
        self.failed=self.peak>=5
        self.rng=random.Random(24982)
        self.history=[]
    def step(self,k,method,event='jump',amp=.12,noise=0.,cnoise=0.,bias=0.,loss=0.,
             delay=0.,jitter=0.,lag=0,timeout=.25,deadline=None,predict=False):
        start=ns()
        v=self.v
        rnd=self.rng
        interval=DT*(1+rnd.uniform(-jitter,jitter))
        fault=amp if (event=='spike' and k==0 or event=='double' and k<2) else 0
        self.history.append((v['T_m']+fault+bias+rnd.uniform(-noise,noise),v['c_m']+rnd.uniform(-cnoise,cnoise)))
        T,c=self.history[max(0,k-lag)]
        self.seq+=1
        seq=self.seq
        sent=ns()
        msg=f'M1 {seq} {sent} {method} {T} {c}'.encode()
        if predict:
            if lag!=1:raise ValueError('Only one-sample prediction is supported')
            if k:msg=f'P1 {seq} {sent} {method} {T} {c} {self.prev}'.encode()
        issued=self.prev
        status='dropped'
        tic=toc=gap=0
        if not rnd.random()<loss:
            self.sock.send(msg)
            status='timeout'
            while ns()-sent<timeout*1e9:
                self.sock.settimeout(max(.000001,timeout-(ns()-sent)*1e-9))
                try:data=self.sock.recv(512).split()
                except socket.timeout:break
                if data[:3]!=[b'C1',str(seq).encode(),str(sent).encode()]:continue
                if ns()-sent>timeout*1e9:break
                tic,toc=map(int,data[3:5]);issued=float(data[5]);gap=int(data[6]);status='ok'
                break
        received=ns()
        feed=dict(feed_t=amp if event=='pulse' and k==0 else 0.,feed_c=amp if event=='feed_c' and k==0 else 0.)
        assert abs(issued)<=5+1e-10 and 0<=delay<interval
        solve=0
        for dur,cmd in ((delay,self.prev),(interval-delay,issued)):
            if not dur:continue
            self.v,elapsed=self.sim(u=cmd,seconds=dur,**feed)
            solve+=elapsed
            self.clock+=dur
            err=abs(self.v['T']-TS)
            self.peak=max(err,self.peak)
            self.failed|=err>=5
            self.iae+=err*dur/60;self.ise+=err**2*dur/60
            self.i1+=abs(cmd)*dur/60;self.i2+=cmd**2*dur/60
        self.prev=issued
        inside=abs(self.v['T']-TS)<=.1 and abs(self.v['c']-CS)<=.001
        self.streak=(self.streak+1 if inside and not self.failed else 0)
        end=ns()
        row=dict(k=k,method=names[method],event=event,amp=amp,seq=seq,elapsed_s=self.clock,
             T=v['T'],c=v['c'],Tm=T,cm=c,cmd=issued,jacket_end=self.v['jacket'],
             T_end=self.v['T'],c_end=self.v['c'],peak=self.peak,exit=int(self.failed),
             streak=self.streak,iae=self.iae,ise=self.ise,I1=self.i1,I2=self.i2,
             status=status,gap=gap,release_ns=deadline,start_ns=start,measure_ns=sent,
             compute_start_ns=tic,command_ns=toc,receive_ns=received,finish_ns=end,
             compute_ns=toc-tic,rtt_ns=received-sent,transport_ns=received-sent-(toc-tic),
             solve_ns=solve,total_ns=end-start,
             late_ns=start-deadline if deadline else None,
             jitter_ns=start-self.last-round(DT*1e9) if self.last and deadline else None,
             miss=int(end>(deadline or start)+round(interval*1e9)))
        self.last=start
        return row

def dump(path,rows):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def wall(n=24):
    folder=Path('results/wall');folder.mkdir(exist_ok=True)
    jobs=[(m,e,a) for e,a in [('jump',.12),('spike',-1.)] for m in (1,2,4)]
    def sleep_until(t):time.sleep(max(0,(t-ns())*1e-9))
    for load in (0,2):
        with ExitStack() as stack:
            for i in range(load):
                stack.enter_context(child(sys.executable,'-c','while True: pass'))
            labs=[stack.enter_context(Lab()) for _ in jobs]
            for lab,(_,e,a) in zip(labs,jobs):lab.reset(T=TS+(a if e=='jump' else 0.))
            rows=[]
            me=psutil.Process()
            psutil.cpu_percent();me.cpu_percent()
            for lab in labs:
                for p in lab.procs:p.cpu_percent()
            t0=ns()+1_000_000_000
            for k in range(n):
                for i,(lab,(m,e,a)) in enumerate(zip(labs,jobs)):
                    target=t0+round(k*DT*1e9)+i*100_000_000
                    sleep_until(target)
                    row=lab.step(k,m,e,a,deadline=target)
                    for tag,p in zip(('ctl','sim'),lab.procs):
                        row[tag+'_rss']=p.memory_info().rss
                        row[tag+'_cpu']=p.cpu_percent()
                    rows.append(row)
                host_cpu=psutil.cpu_percent();own=me.cpu_percent()
                for r in rows[-len(jobs):]:
                    r.update(load=load,cpu_host=host_cpu,supervisor_cpu=own,supervisor_rss=me.memory_info().rss)
                dump(folder/f'load{load}.csv',rows)
                print(load,k,host_cpu,flush=True)
            sleep_until(t0+round(n*DT*1e9)+(len(jobs)-1)*100_000_000)
            (folder/f'elapsed{load}.txt').write_text(str((ns()-t0)*1.e-9)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--server',action='store_true')
    p.add_argument('--wall',action='store_true')
    p.add_argument('--config',default='Software_in_the_Loop_Platform/schedule.json')
    opt=p.parse_args()
    if opt.server:server()
    elif opt.wall:wall()
    else:
        with Lab() as lab:
            for case in json.load(open(opt.config)):
                init=case.pop('init',{})
                filename=case.pop('name')
                methods=case.pop('methods')
                n=case.pop('samples',100)
                for m in methods:
                    lab.reset(**init)
                    rows=[lab.step(k,m,**case) for k in range(n)]
                    dump(f'results/{filename}_{names[m]}.csv',rows)
