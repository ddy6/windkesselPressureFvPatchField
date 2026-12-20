"""Build and run a prescribed-flow regression in an OpenFOAM v2112 shell."""

import argparse
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


SOURCE = Path(__file__).resolve().parents[1] / "fvPatchFields/derived/windkesselPressure"
LIB = "libwindkesselPressureFvPatchField.so"


def run(folder, env, *command):
    print("+", *command, flush=True)
    completed = subprocess.run(command, cwd=folder, env=env, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, text=True, timeout=180)
    if completed.returncode:
        raise RuntimeError(completed.stdout)


def build(work):
    # Always compile the sources under test. Do not overwrite the installed library.
    folder = work / "build"
    (folder / "Make").mkdir(parents=True)
    for src in [*SOURCE.glob("*.C"), *SOURCE.glob("*.H"), SOURCE / "Make/files",
                SOURCE / "Make/options"]:
        shutil.copyfile(src, folder / src.relative_to(SOURCE))
    libdir = work / "lib"
    libdir.mkdir()
    env = dict(os.environ, FOAM_USER_LIBBIN=str(libdir), FOAM_FILEHANDLER="uncollated")
    env["LD_LIBRARY_PATH"] = str(libdir) + os.pathsep + env.get("LD_LIBRARY_PATH", "")
    run(folder, env, "wmake", "libso")
    if not (libdir / LIB).is_file():
        raise RuntimeError("Expected a fresh library in " + str(libdir))
    return env


def write(case, name, body, kind="dictionary"):
    path = case / name
    path.parent.mkdir(parents=True, exist_ok=True)
    header = f"FoamFile\n{{\n version 2.0;\n format ascii;\n class {kind};\n object {path.name};\n}}\n"
    path.write_text(header + body + "\n")


def control(case, last):
    write(case, "system/controlDict", f"""
application pimpleFoam;
libs ("{LIB}");
startFrom latestTime;
startTime 0;
stopAt endTime;
endTime {last / 100:.2f};
deltaT 0.01;
adjustTimeStep no;
writeControl timeStep;
writeInterval 1;
writeFormat ascii;
writePrecision 12;
writeCompression off;
""")


def make_case(case, outer, non_orthogonal):
    write(case, "system/blockMeshDict", """
scale 1;
vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0)
    (0 0 1) (1 0 1) (1 1 1) (0 1 1)
);
blocks (hex (0 1 2 3 4 5 6 7) (4 4 2) simpleGrading (1 1 1));
edges ();
boundary
(
    inlet  { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    sides  { type patch; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
mergePatchPairs ();
""")
    write(case, "system/fvSchemes", """
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
fluxRequired { default no; p; }
""")
    write(case, "system/fvSolution", """
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; }
    pFinal { $p; }
    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; }
    UFinal { $U; }
}
PIMPLE
{
    nOuterCorrectors %d;
    nCorrectors 1;
    nNonOrthogonalCorrectors %d;
}
""" % (outer, non_orthogonal))
    write(case, "system/decomposeParDict", """
numberOfSubdomains 4;
method simple;
simpleCoeffs { n (2 2 1); delta 0.001; }
""")
    write(case, "constant/transportProperties", """
transportModel Newtonian;
nu [0 2 -1 0 0 0 0] 1e-05;
""")
    write(case, "constant/turbulenceProperties", "simulationType laminar;")
    write(case, "0/U", """
dimensions [0 1 -1 0 0 0 0];
internalField uniform (1 0 0);
boundaryField
{
    inlet  { type fixedValue; value uniform (1 0 0); }
    outlet { type fixedValue; value uniform (1 0 0); }
    sides  { type slip; }
}
""", "volVectorField")
    write(case, "0/p", """
dimensions [0 2 -2 0 0 0 0];
internalField uniform 1.25;
boundaryField
{
    inlet { type zeroGradient; }
    outlet
    {
        type windkesselPressure;
        Rp 2;
        Rc 0.25;
        C 0.5;
        P_downstream 0.5;
        initialPC 1;
        value uniform 1.25;
    }
    sides { type zeroGradient; }
}
""", "volScalarField")


def outlet(path):
    return re.search(r"\boutlet\s*\{([^}]+)\}", path.read_text())[1]


def check(folder):
    faces = int(re.search(r"\bnFaces\s+(\d+);", outlet(folder / "constant/polyMesh/boundary"))[1])
    for step in range(1, 5):
        path = folder / f"{step / 100:.2f}" / "p"
        block = outlet(path)
        # Q = 1, Pd + Rp*Q = 2.5, Rp*C = 1. Compare each written Euler step.
        pc = 2.5 - 1.5 * 0.99**step
        expected = {"initialPC": 1.0, "capacitorPressure": pc}
        if faces:
            expected["value"] = pc + 0.25
        for key, target in expected.items():
            values = re.findall(r"\b" + key + r"\s+(?:uniform\s+)?([^;]+);", block)
            if len(values) != 1 or not math.isclose(float(values[0]), target, rel_tol=1e-10):
                raise AssertionError(f"{path} {key} expected {target}, got {values}")
    return faces


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parallel", action="store_true", help="also test a split outlet on 4 ranks")
    args = parser.parse_args()
    commands = ["wmake", "blockMesh", "pimpleFoam"]
    if args.parallel:
        commands += ["decomposePar", "mpirun"]
    missing = [cmd for cmd in commands if not shutil.which(cmd)]
    if missing:
        parser.error("Source OpenFOAM v2112 first. Missing " + ", ".join(missing))
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        env = build(work)
        for name, outer, non_ortho in (("single", 1, 0), ("outer", 10, 0),
                                      ("nested", 10, 3), ("restart", 10, 3)):
            case = work / name
            make_case(case, outer, non_ortho)
            control(case, 2 if name == "restart" else 4)
            run(case, env, "blockMesh")
            run(case, env, "pimpleFoam")
            if name == "restart":
                control(case, 4)
                run(case, env, "pimpleFoam")
            check(case)
            print("PASS", name)
        if args.parallel:
            case = work / "parallel"
            make_case(case, 10, 3)
            control(case, 4)
            run(case, env, "blockMesh")
            run(case, env, "decomposePar")
            run(case, env, "mpirun", "-np", "4", "pimpleFoam", "-parallel")
            counts = sorted(check(case / f"processor{i}") for i in range(4))
            if counts != [0, 0, 4, 4]:
                raise AssertionError(f"Unexpected outlet decomposition {counts}")
            print("PASS split outlet, including two ranks with no outlet faces")


if __name__ == "__main__":
    main()
