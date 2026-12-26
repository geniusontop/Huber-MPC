"""Loopback browser for supervised SIL runs. Run from the package root."""
import argparse
import csv
from contextlib import ExitStack
import io
import json
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Condition, Thread
from time import monotonic_ns
from supervisor import Lab, DT, TS, CS, names

PAGE = Path(__file__).with_suffix('.html').read_bytes()
EVENTS = ['jump', 'spike', 'double', 'pulse', 'feed_c', 'none']


def number(d, field, lo, hi, default=0.):
    value = float(d.get(field, default))
    if not lo <= value <= hi:
        raise ValueError(f'{field} must be between {lo} and {hi}')
    return value


class Session:
    def __init__(self):
        self.cv = Condition()
        self.stack = ExitStack()
        self.reset()

    def reset(self):
        self.stack.close()
        self.mode = 'Ready'
        self.wall = False
        self.rows = {}
        self.k = self.inject = 0
        self.msg = ''
        self.settings = {}

    def apply(self, d):
        with self.cv:
            op = d['op']
            if op == 'reset':
                self.reset()
            elif op == 'pause' and self.mode == 'Running':
                self.mode = 'Paused'
                self.pause = monotonic_ns()
            elif op == 'start' and self.mode == 'Paused':
                self.next_ns += monotonic_ns()-self.pause
                for lab in self.labs.values():
                    lab.last = 0
                self.mode = 'Running'
            elif op == 'start' and self.mode == 'Ready':
                methods = list(dict.fromkeys(d['methods']))
                if not (1 <= len(methods) <= 2 and all(i in names for i in methods)):
                    raise ValueError('Select one or two controllers')
                event = d['event']
                if event not in EVENTS:
                    raise ValueError('Unknown event')
                amp = number(d,'amp',-.5,.5) if event=='feed_c' else number(d,'amp',-4,4)
                self.wall = d.get('wall') is True
                self.initial = dict(T=TS+(amp if event=='jump' else 0.),
                                    ua=1+number(d,'ua',-5,5)/100,
                                    kin=1+number(d,'kin',-5,5)/100,
                                    tau_s=number(d,'sensor',0,20), tau_j=number(d,'servo',0,20))
                self.config = dict(event=event,amp=amp,noise=number(d,'noise',0,1),
                                   cnoise=number(d,'cnoise',0,.01),delay=number(d,'delay',0,12),
                                   loss=number(d,'loss',0,100)/100)
                self.settings = dict(a=methods[0], b=methods[1] if len(methods)>1 else '',
                                     pace='wall' if self.wall else 'fast', event=event,
                                     amp=amp, servo=self.initial['tau_j'], sensor=self.initial['tau_s'],
                                     ua=round(100*(self.initial['ua']-1),10),
                                     kin=round(100*(self.initial['kin']-1),10),
                                     delay=self.config['delay'], noise=self.config['noise'],
                                     cnoise=self.config['cnoise'], loss=100*self.config['loss'])
                self.rows = {name:[] for name in methods}
                self.mode = 'Starting'
            elif op == 'inject' and self.mode in ('Running','Paused'):
                self.inject = number(d,'offset',-5,5)
            else:
                raise ValueError('This action is unavailable in the current run state')
            self.cv.notify_all()

    def worker(self):
        while True:
            with self.cv:
                try:
                    self.cv.wait_for(lambda: self.mode in ('Starting','Running'))
                    if self.mode=='Starting':
                        self.labs = {}
                        for name in self.rows:
                            lab = self.stack.enter_context(Lab())
                            lab.reset(**self.initial)
                            self.labs[name] = lab
                        self.next_ns = monotonic_ns()
                        self.mode = 'Running'
                    wait = (self.next_ns-monotonic_ns())*1e-9
                    if wait>0:
                        self.cv.wait(wait)
                        continue
                    for name, lab in self.labs.items():
                        row = lab.step(self.k, names.index(name), bias=self.inject,
                                       deadline=self.next_ns if self.wall else None, **self.config)
                        row.update(injected_K=self.inject, wall=self.wall, **self.initial_to_csv())
                        self.rows[name].append(row)
                    self.inject = 0
                    self.k += 1
                    self.next_ns += round(DT*1e9) if self.wall else 150_000_000
                    if self.k == 100:
                        self.mode = 'Complete'
                        self.stack.close()
                except Exception as e:
                    self.mode, self.msg = 'Stopped', f'{type(e).__name__} {e}'
                    self.stack.close()

    def initial_to_csv(self):
        return {'init_'+k:v for k,v in self.initial.items()} | {
            k:v for k,v in self.config.items() if k not in ('amp','event')}

    def state(self):
        with self.cv:
            return json.dumps(dict(mode=self.mode, rows=self.rows, k=self.k, wall=self.wall,
                                   settings=self.settings,msg=self.msg, inject=self.inject, period=DT, ts=TS, cs=CS)).encode()

    def export(self):
        with self.cv:
            text = io.StringIO()
            writer = None
            for data in self.rows.values():
                for row in data:
                    if writer is None:
                        writer = csv.DictWriter(text, fieldnames=row)
                        writer.writeheader()
                    writer.writerow(row)
            return text.getvalue().encode()


class Handler(BaseHTTPRequestHandler):
    def log_message(self,*args):
        pass

    def reply(self, body, kind='application/json', status=200):
        self.send_response(status)
        self.send_header('Content-Type',kind+'; charset=utf-8')
        self.send_header('Cache-Control','no-store')
        self.send_header('X-Frame-Options','DENY')
        self.send_header('X-Content-Type-Options','nosniff')
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        if self.headers['Host'] != self.server.local:
            return self.send_error(403)
        if self.path=='/':
            self.reply(PAGE,'text/html')
        elif self.path=='/state':
            self.reply(self.server.session.state())
        elif self.path=='/run.csv':
            self.reply(self.server.session.export(),'text/csv')
        else:
            self.send_error(404)

    def do_POST(self):
        if self.path!='/action' or self.headers.get('Origin')!='http://'+self.server.local or \
                self.headers['Host']!=self.server.local or self.headers['Content-Type']!='application/json':
            return self.send_error(403)
        try:
            size = int(self.headers['Content-Length'])
            if not 0 < size <= 4096:
                raise ValueError('Invalid request length')
            self.server.session.apply(json.loads(self.rfile.read(size)))
            self.reply(b'{}')
        except (KeyError, TypeError, ValueError) as e:
            self.reply(json.dumps({'error':str(e)}).encode(),status=400)


def create(port):
    server = ThreadingHTTPServer(('127.0.0.1',port),Handler)
    server.local = f'127.0.0.1:{server.server_port}'
    server.session = Session()
    Thread(target=server.session.worker, daemon=True).start()
    return server


if __name__=='__main__':
    args = argparse.ArgumentParser()
    args.add_argument('--port',type=int,default=8765)
    server = create(args.parse_args().port)
    print('Open http://'+server.local+' in a local browser. Press Ctrl+C to stop.', flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
        server.session.apply({'op':'reset'})
