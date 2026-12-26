# Independent nonlinear CSTR

The Modelica plant is an inventory and energy balance. The separate Python
client uses FMI 2 co-simulation, with CVODE compiled into the OpenModelica
unit. It calls the FMI C API through the Python standard library. The FMU
contains no controller and imports no reference reactor code.

## Build and run on Ubuntu 22.04 x86-64

From the repository root after the Python setup, run

```bash
./run_openmodelica.sh --build-only
./run_openmodelica.sh --quick
./run_openmodelica.sh
```

The first command extracts the four OpenModelica 1.28.0 packages from
the [official Jammy archive](https://build.openmodelica.org/apt/pool/contrib-jammy/)
and verifies each against `omc.sha256` before extraction. The download
cache defaults to `~/.cache/huber-mpc/omc-1.28.0` or the XDG equivalent.
Set `OMC_CACHE` to a directory containing all four named packages to reuse
an existing download. The extracted compiler goes under `.omc` and its
generated FMU under `.fmu`. Both are local build products. This build
needs no Modelica Standard Library. Ubuntu package prerequisites include
`curl ca-certificates dpkg build-essential cmake zip unzip libexpat1-dev
liblapack-dev libminizip1 libcurl4 libffi8 uuid-dev`. CMake 3.21 or newer
is recommended. This implementation uses GCC and G++. If an official
package moves, use a verified cache or set `USE_SYSTEM_OMC=1` on a fresh
checkout with a compatible `omc` on PATH. An existing local compiler takes
precedence. Set `REBUILD_OMC=1` to recompile. Compile before starting any
running loop. Avoid concurrent builds in the same directory.

On a failed build inspect `.fmu/build.log` and `.fmu/CSTR_FMU.log`. For
missing runtime libraries check `ldd .omc/usr/bin/omc` and
`ldd .fmu/extracted/binaries/linux64/CSTR.so`. The Python client assumes
the Linux 64-bit directory convention used by this compiler. The export
script uses the [OpenModelica FMU flags](https://openmodelica.org/doc/OpenModelicaUsersGuide/latest/omchelptext.html)
`--fmiFlags=s:cvode --fmuRuntimeDepends=modelica`. Confirm that
`.fmu/extracted/resources/CSTR_flags.json` selects CVODE.

The quick command covers equilibrium, linearization, open-loop profiles,
the 24 unit-event comparisons and refinements. The full command also
replays the entire deterministic grid and writes the aggregate JSON.
Quick diagnostics go to build/quick. The full run writes results/openmodelica. Use `--workers 1` to
limit parallelism. Set `PYTHON` to the required interpreter if needed.
Build and simulation are separate, so numerical tests do not require a
fresh compiler download.

## Model and interface

Time in the FMU is in seconds. Feed flow, Arrhenius prefactor and heat
conductance are the three per-minute quantities divided by 60. The
reaction converts moles at volume times concentration times rate coefficient.
The balance uses gross reaction heat in J/s and liquid heat capacity in
J/K. See the [Kantor CSTR example](https://jckantor.github.io/cbe30338-book/notebooks/02.07-Exothermic-CSTR.html)
for the base process. Temperature and concentration use K and mol/L.

```python
from OpenModelica_Reactor_Simulator import Reactor, TS, CS, DT
with Reactor() as ideal:
    initial = ideal.read()
    after_one_hold = ideal.step(0.0)
with Reactor(T=TS + 0.1, c=CS, ua=0.999, kin=1.002,
             tau_j=3., tau_s=1.5, rate=0.15) as plant:
    sensed = plant.step(0., seconds=0., err_t=-0.2, err_c=0.0001)
    end = plant.step(0.7, seconds=DT, feed_t=0.1, feed_c=0.001)
```

Default `Reactor()` selects the original ideal configuration at the
unstable equilibrium. `ua` and `kin` multiply heat transfer and the rate
prefactor, respectively. `u` is the jacket offset from 300 K, clipped
to ±5 K. Positive `tau_j` adds a closed-loop jacket servo approximation.
Its derivative is the requested temperature minus actual jacket
temperature, divided by the time constant and limited to ±`rate` K/s.
This lumped lag models finite thermal response under local regulation.
A separate coolant energy inventory would require additional holdup,
supply and flow assumptions unavailable for this example. The model
estimates no pumping or refrigeration energy. With zero time constant
the jacket is ideal and rate limiting is bypassed.

A positive `tau_s` filters both sensors by first-order lags in seconds,
initialized at the starting true values. `feed_t` and `feed_c` offset
350 K and 1 mol/L. Additive `err_t` and `err_c` act on the readouts.
An external sequence can supply deterministic bias, random noise or
spikes. Inputs are reset to their defaults on each new step unless
passed explicitly. A zero-second step refreshes algebraic outputs.
The returned dictionary contains true `T`, `c`, measured `T_m`, `c_m`,
actual `jacket` and the true rates `Tdot`, `cdot` per second. Send only
measurements to the controller. The supervisor implements acquisition
history, delays, packet handling and clock pacing. Divide a hold into
old-command and new-command segments to model fractional latency. The
comparison routines use accelerated time. See `verification.md` for
the numerical results and limits.
