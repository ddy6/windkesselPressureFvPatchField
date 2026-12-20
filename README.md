# Three-element Windkessel pressure outlet

`windkesselPressure` is a fixed-value scalar pressure boundary for incompressible
OpenFOAM v2112 cases. Each outlet has its own proximal resistance `Rc`, distal
resistance `Rp`, compliance `C` and downstream pressure `P_downstream`.

## Build and use

From the repository root, with the OpenFOAM environment loaded, run

```sh
(
    cd fvPatchFields/derived/windkesselPressure || exit 1
    wclean libso
    wmake libso
)
```

Load the library in `system/controlDict`.

```foam
libs ("libwindkesselPressureFvPatchField.so");
```

Example `0/p` outlet for the unit-flow regression case

```foam
outlet
{
    type           windkesselPressure;
    Rp             2;
    Rc             0.25;
    C              0.5;
    P_downstream   0.5;
    initialPC      1;
    value          uniform 1.25;
}
```

Use kinematic pressure throughout (m²/s²) and volumetric flow (m³/s).
Resistance has units of pressure divided by flow and compliance has units of
volume divided by pressure. Convert physical resistances by dividing by fluid
density and physical compliance by multiplying by density. The example values
are synthetic. The patch reads the velocity field `U`. It sums the signed
outward velocity integral over the entire outlet, including all MPI ranks.

## Time evolution and restart

At each boundary evaluation the patch computes

```text
Q        = sum(U · Sf)
Pc_trial = Pc_previous + dt * (Q - (Pc_previous - P_downstream)/Rp) / C
p        = Pc_trial + Rc * Q
```

All correctors at one time index share the same previous-step capacitor
pressure. Only the latest trial carries forward when the physical time index
changes. The loaded patch value is retained at the initial time index.
This assumes monotonically advancing physical time steps. Changing solver
iterations can still change the converged CFD flow.

`Rp` and `C` must be positive and `Rc` nonnegative. The explicit capacitor
decay requires `0 < deltaT < 2 Rp C`. Use substantially smaller steps for
accuracy and check time-step convergence for the coupled case. The patch
rejects invalid parameters and non-finite pressures. It preserves signed
flow and does not clip gauge pressure.

For a fresh start, set `initialPC` (default 10) and the initial total pressure
`value`. The downstream pressure defaults to zero. New output fields include
`capacitorPressure`, which takes precedence over `initialPC` on restart.
Remove `capacitorPressure` to start again from the seed. Older output fields
without this entry can only restart from the seed unless the actual capacitor
state is supplied. The total patch pressure includes the proximal pressure drop.

**Upgrading from 735ef0b or earlier.** Rebuild the library and check a
baseline before reusing calibrated coefficients. Those revisions could
integrate the capacitor several times during one solver step.

## Regression tests

The state tests need a C++11 compiler and no OpenFOAM installation.

```sh
c++ -std=c++11 -O2 tests/testState.C -o /tmp/windkessel-test
/tmp/windkessel-test
```

For the solver tests, source a double-precision Linux OpenFOAM v2112
environment. Run the second command to include MPI if four ranks are available.

```sh
python3 tests/test_openfoam.py
python3 tests/test_openfoam.py --parallel
```

The script builds a temporary library and generates a 32-cell unit cube.
Unit velocity at the inlet and outlet fixes the flow so the exact Euler
sequence is known. It checks every written pressure and capacitor state for
one and ten outer correctors, three additional non-orthogonal corrections,
and a restart halfway through the run. The parallel case splits the outlet
between two ranks and leaves two ranks without outlet faces.
