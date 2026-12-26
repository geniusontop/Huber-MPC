"""Small FMI 2 co-simulation client for the locally compiled CSTR only."""
from ctypes import (CDLL, CFUNCTYPE, Structure, byref, cast, c_uint, c_size_t,
                    c_double as Real, c_int as Int, c_void_p as Ptr, c_char_p as Str)
from functools import lru_cache
from pathlib import Path
import sys
from xml.etree import ElementTree as ET

TS, CS, DT = 350.0754078282178, 0.498885472298941, 13.551741898311473
_FOLDER = Path(__file__).resolve().parents[1] / '.fmu' / 'extracted'
_OUT = ('T', 'c', 'T_m', 'c_m', 'jacket', 'Tdot', 'cdot')
_IN = ('u', 'feed_t', 'feed_c', 'err_t', 'err_c')
_PAR = ('T0', 'c0', 'ua', 'kin', 'tau_j', 'tau_s', 'rate')

class _Callbacks(Structure):
    _fields_ = [(f, Ptr) for f in ('logger', 'calloc', 'free', 'done', 'env')]

@CFUNCTYPE(None, Ptr, Str, Int, Str, Str)
def _log(env, instance, status, category, fmt):
    if status:
        print('FMI status', status, instance, category, fmt, file=sys.stderr)

_libc = CDLL(None)
_callbacks = _Callbacks(*(cast(f, Ptr) for f in [_log, _libc.calloc, _libc.free]), None, None)

@lru_cache(maxsize=1)
def _model():
    xml = ET.parse(_FOLDER / 'modelDescription.xml').getroot()
    refs = {v.get('name'): int(v.get('valueReference')) for v in xml.find('ModelVariables')}
    def array(names):
        return (c_uint * len(names))(*(refs[n] for n in names))
    lib = CDLL(str(_FOLDER / 'binaries/linux64/CSTR.so'))
    for name, result, args in [
        ('Instantiate', Ptr, (Str, Int, Str, Str, Ptr, Int, Int)),
        ('SetupExperiment', Int, (Ptr, Int, Real, Real, Int, Real)),
        ('EnterInitializationMode', Int, (Ptr,)),
        ('ExitInitializationMode', Int, (Ptr,)),
        ('SetReal', Int, (Ptr, Ptr, c_size_t, Ptr)),
        ('GetReal', Int, (Ptr, Ptr, c_size_t, Ptr)),
        ('DoStep', Int, (Ptr, Real, Real, Int)),
        ('Terminate', Int, (Ptr,)),
        ('FreeInstance', None, (Ptr,)),
    ]:
        fn = getattr(lib, 'fmi2' + name)
        fn.restype, fn.argtypes = result, args
    return lib, xml.get('guid').encode(), array(_PAR), array(_IN), array(_OUT)

def _check(status):
    if status != 0:
        raise RuntimeError(f'FMI return code {status}')

class Reactor:
    """One FMU instance. Times in seconds, feed and jacket commands are offsets."""
    def __init__(self, T=TS, c=CS, ua=1., kin=1., tau_j=0., tau_s=0., rate=1e6,
                 tol=1.e-11):
        if min(ua, kin, rate, tol, c, T) <= 0 or min(tau_j, tau_s) < 0:
            raise ValueError('Invalid kinetic, thermal or lag specification')
        self.lib, guid, par, self.inputs, self.outputs = _model()
        self.time = 0.
        resource = (_FOLDER / 'resources').as_uri().encode()
        self.p = self.lib.fmi2Instantiate(f'cstr{id(self)}'.encode(), 1, guid,
                                            resource, byref(_callbacks), 0, 0)
        if not self.p:
            raise RuntimeError('FMU initialization failed')
        _check(self.lib.fmi2SetupExperiment(self.p, 1, tol, 0., 0, 0.))
        self._set(par, (T, c, ua, kin, tau_j, tau_s, rate))
        self._set(self.inputs, (0.,)*5)
        _check(self.lib.fmi2EnterInitializationMode(self.p))
        _check(self.lib.fmi2ExitInitializationMode(self.p))

    def _set(self, refs, values):
        _check(self.lib.fmi2SetReal(self.p, refs, len(refs), (Real * len(refs))(*values)))

    def read(self):
        if not self.p:
            raise RuntimeError('FMU already closed')
        buf = (Real * len(_OUT))()
        _check(self.lib.fmi2GetReal(self.p, self.outputs, len(buf), buf))
        return dict(zip(_OUT, buf))

    def step(self, u, seconds=DT, feed_t=0., feed_c=0., err_t=0., err_c=0.):
        if not self.p:
            raise RuntimeError('FMU already closed')
        if seconds < 0:
            raise ValueError('Cannot step backwards')
        self._set(self.inputs, (u, feed_t, feed_c, err_t, err_c))
        if seconds:
            _check(self.lib.fmi2DoStep(self.p, self.time, seconds, 1))
            self.time += seconds
        return self.read()

    def close(self):
        if self.p:
            status = self.lib.fmi2Terminate(self.p)
            self.lib.fmi2FreeInstance(self.p)
            self.p = None
            _check(status)

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()
