"""HTTP smoke test with two real local closed loops, using an ephemeral port."""
import csv
import io
import json
import time
from threading import Thread
from urllib.request import Request, urlopen
from urllib.error import HTTPError
from dashboard import create, DT


def check():
    server = create(0)
    base = 'http://'+server.local
    thread = Thread(target=server.serve_forever, daemon=True)
    thread.start()
    def get(path):
        with urlopen(base+path, timeout=10) as f:
            return f.read()
    def state():
        return json.loads(get('/state'))
    def post(op, origin=base, **d):
        req = Request(base+'/action', json.dumps(dict(op=op, **d)).encode(),
                      {'Content-Type':'application/json', 'Origin':origin})
        with urlopen(req, timeout=10) as f:
            assert f.status==200
    def wait(n):
        end = time.monotonic()+10
        while time.monotonic()<end:
            response = state()
            if response['k']>=n:
                return
            time.sleep(.03)
        raise TimeoutError(response['msg'])
    try:
        assert b'Reactor laboratory' in get('/')
        assert state()['mode']=='Ready'
        for args, code in ((dict(origin='null'),403),
                           (dict(event='none',methods=['Matched'],ua=6),400)):
            try:
                post('start', **args)
            except HTTPError as e:
                assert e.code==code
            else:
                raise AssertionError(args)
        post('start',methods=['Huber','Matched'],event='spike',amp=-1,
             delay=.3,servo=.75,sensor=.5,kin=.01)
        wait(2)
        post('pause')
        n = state()['k']
        time.sleep(.2)
        assert state()['k']==n
        post('inject',offset=.2)
        post('start')
        wait(n+1)
        post('pause')
        s = state()
        data = list(csv.DictReader(io.StringIO(get('/run.csv').decode())))
        assert len(data)==2*s['k'] and s['settings']['amp']==-1
        for rows in s['rows'].values():
            assert rows[n]['injected_K']==.2
            assert rows[0]['T']-rows[0]['Tm']==1
            assert abs(rows[-1]['elapsed_s']-len(rows)*DT)<1e-7
            assert all(r['status']=='ok' for r in rows)
        post('reset')
        assert state()['mode']=='Ready' and not state()['rows']
        print('Dashboard HTTP and live paired SIL checks passed')
    finally:
        server.shutdown()
        server.session.apply({'op':'reset'})
        server.server_close()


if __name__=='__main__':
    check()
