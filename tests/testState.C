// Standalone regression tests for the same state object used by the patch.
#include "../fvPatchFields/derived/windkesselPressure/windkesselState.H"
#include <cmath>
#include <cstdlib>
#include <iostream>

using State = Foam::windkesselState<double, int>;

static void check(bool ok, const char* message)
{
    if (!ok)
    {
        std::cerr << "FAIL: " << message << '\n';
        std::exit(1);
    }
}

static double decay(int steps, int evaluations)
{
    const double dt = 1.0/steps;
    State state(11.7, 0);
    for (int step = 1; step <= steps; ++step)
    {
        for (int j = 0; j < evaluations; ++j)
        {
            state.update(step, dt, 0, 2.0, 0.5, 0.7);
        }
    }
    return state.pressure();
}

int main()
{
    const double exact = 0.7 + 11.0*std::exp(-1.0);
    const double coarse = decay(100, 1);
    const double fine = decay(200, 1);
    const double ratio = std::abs((coarse - exact)/(fine - exact));
    check(ratio > 1.99 && ratio < 2.02, "forward Euler convergence");
    check(coarse == decay(100, 10), "outer iterations advanced physical time");
    check(coarse == decay(100, 40), "pressure corrections advanced physical time");

    State model(1.0, 7);
    check(model.atInitialTime(7), "initial time index");
    check(model.update(7, 0.1, 3, 2, 0.5, 0.5) == 1.0, "startup advanced state");
    double expected = 1.0;
    for (int n = 1; n <= 100; ++n)
    {
        const double dt = (n % 2) ? 0.01 : 0.015;
        const double q = (n % 5) ? 1.0 : -0.5;
        const int index = n + 7;
        // The final corrector must replace the provisional pressure.
        model.update(index, dt, 30, 2, 0.5, 0.5);
        State mapped(model);
        expected += dt*(2*q - (expected - 0.5));
        const double result = model.update(index, dt, q, 2, 0.5, 0.5);
        check(std::abs(result - expected) < 1e-13, "wrong trial or carried state");
        check(!model.atInitialTime(index), "first step ignored");
        check(mapped.update(index, dt, q, 2, 0.5, 0.5) == result, "copy lost history");
        if (n == 43)
        {
            model = State(model.pressure(), index);
            check(model.update(index, dt, q, 2, 0.5, 0.5) == result, "restart advanced state");
        }
    }
    std::cout << "PASS: decay, correctors, variable dt, signed flow, copy and restart\n";
}
