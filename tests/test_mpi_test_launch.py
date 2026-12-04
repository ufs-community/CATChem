"""Tests of cmake/CATChemMpiTest.cmake: how the NUOPC tests are launched.

The NUOPC tests start ESMF, which initialises MPI. Under some MPI libraries
(Intel MPI inside a Slurm job) a process that no launcher started cannot do
that, so each of those tests runs as one rank under the launcher that
find_package(MPI) found. A stand-in project registers one test of a script
with the same function, and ctest runs it under a stand-in launcher.
"""

import os
import re
import shutil
import stat
import subprocess
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
MODULE = REPO_ROOT / "cmake" / "CATChemMpiTest.cmake"
PROJECT = REPO_ROOT / "tests" / "mpi_test_launch"
TESTS_CMAKE = REPO_ROOT / "tests" / "CMakeLists.txt"

# Records its own arguments, then runs what follows the program's path.
LAUNCHER = """#!/bin/bash
printf '%s\\n' "$@" > "$RECORD_DIR/launcher.txt"
while [ $# -gt 0 ] && [ "$1" != "$PROGRAM" ]; do shift; done
exec "$@"
"""
# Records its arguments and the two variables OpenMPI reads before it lets root launch.
PROGRAM = """#!/bin/bash
printf '%s\\n' "$@" > "$RECORD_DIR/program.txt"
echo "${OMPI_ALLOW_RUN_AS_ROOT:-unset} ${OMPI_ALLOW_RUN_AS_ROOT_CONFIRM:-unset}" > "$RECORD_DIR/environment.txt"
"""


def write_script(path, text):
    path.write_text(text)
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


@unittest.skipIf(shutil.which("cmake") is None, "needs cmake and ctest")
class MpiTestLaunch(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="catchem-mpi-launch-")).resolve()
        self.addCleanup(shutil.rmtree, self.tmp, True)
        self.launcher = write_script(self.tmp / "launcher", LAUNCHER)
        self.program = write_script(self.tmp / "program", PROGRAM)
        self.records = self.tmp / "records"
        self.records.mkdir()
        self.build = self.tmp / "build"

    def configure(self, *definitions):
        return subprocess.run(
            [
                "cmake",
                "-S",
                str(PROJECT),
                "-B",
                str(self.build),
                f"-DCATCHEM_TEST_MODULE={MODULE}",
                f"-DCATCHEM_TEST_PROGRAM={self.program}",
                *definitions,
            ],
            capture_output=True,
            text=True,
            check=False,
        )

    def ctest(self):
        env = dict(os.environ)
        env["RECORD_DIR"] = str(self.records)
        env["PROGRAM"] = str(self.program)
        for name in ("OMPI_ALLOW_RUN_AS_ROOT", "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM"):
            env.pop(name, None)
        return subprocess.run(
            ["ctest", "--test-dir", str(self.build), "--output-on-failure"],
            capture_output=True,
            text=True,
            check=False,
            env=env,
        )

    def record(self, name):
        return (self.records / name).read_text().splitlines()

    def run_one(self, *definitions):
        done = self.configure(*definitions)
        self.assertEqual(done.returncode, 0, done.stderr)
        done = self.ctest()
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)

    def test_the_test_runs_as_one_rank_under_the_launcher(self):
        self.run_one(f"-DMPIEXEC_EXECUTABLE={self.launcher}", "-DMPIEXEC_NUMPROC_FLAG=-n")
        self.assertEqual(
            self.record("launcher.txt"), ["-n", "1", str(self.program), "first", "second"]
        )
        self.assertEqual(self.record("program.txt"), ["first", "second"])

    def test_the_flags_are_the_ones_find_package_mpi_reports(self):
        # CMake's own order: launcher, count flag, count, preflags, program, postflags, arguments.
        self.run_one(
            f"-DMPIEXEC_EXECUTABLE={self.launcher}",
            "-DMPIEXEC_NUMPROC_FLAG=-np",
            "-DMPIEXEC_PREFLAGS=--oversubscribe;--bind-to;none",
            "-DMPIEXEC_POSTFLAGS=--after",
        )
        self.assertEqual(
            self.record("launcher.txt"),
            [
                "-np",
                "1",
                "--oversubscribe",
                "--bind-to",
                "none",
                str(self.program),
                "--after",
                "first",
                "second",
            ],
        )

    def test_a_launcher_without_a_count_flag_gets_the_usual_one(self):
        self.run_one(f"-DMPIEXEC_EXECUTABLE={self.launcher}")
        self.assertEqual(self.record("launcher.txt")[:2], ["-n", "1"])

    def test_without_a_launcher_the_program_runs_by_itself(self):
        for definitions in ((), ("-DMPIEXEC_EXECUTABLE=MPIEXEC_EXECUTABLE-NOTFOUND",)):
            with self.subTest(definitions=definitions):
                shutil.rmtree(self.build, ignore_errors=True)
                self.run_one(*definitions)
                self.assertEqual(self.record("program.txt"), ["first", "second"])
                self.assertFalse((self.records / "launcher.txt").exists())

    def test_root_may_launch_under_openmpi(self):
        # A container's tests run as root, and OpenMPI's mpiexec refuses root
        # without both variables. Other MPI libraries do not read them.
        self.run_one(f"-DMPIEXEC_EXECUTABLE={self.launcher}")
        self.assertEqual(self.record("environment.txt"), ["1 1"])

    def test_an_unknown_target_stops_the_configure(self):
        done = self.configure("-DCATCHEM_TEST_TARGET=no_such_target")
        self.assertNotEqual(done.returncode, 0)
        self.assertTrue("'no_such_target' is not a target" in done.stderr, done.stderr)


class NuopcTestsUseIt(unittest.TestCase):
    def test_every_nuopc_test_is_registered_through_the_function(self):
        text = TESTS_CMAKE.read_text()
        include = text.index("include(${PROJECT_SOURCE_DIR}/cmake/CATChemMpiTest.cmake)")
        block = text[text.index("find_package(MPI COMPONENTS Fortran CXX REQUIRED)") :]
        self.assertLess(include, text.index("find_package(MPI COMPONENTS Fortran CXX REQUIRED)"))
        # Nothing in the NUOPC block is added as a bare executable.
        self.assertNotIn("add_test(", block)
        registered = re.findall(r"catchem_add_mpi_test\(\s*NAME (\S+)\s+TARGET (\S+)", block)
        self.assertEqual(
            registered,
            [
                ("test_nuopc_transform", "test_nuopc_transform"),
                ("nuopc_contract_valid", "nuopc_contract_harness"),
                ("nuopc_contract_multi_de_fails", "nuopc_contract_harness"),
                ("test_nuopc_diag_output", "test_nuopc_diag_output"),
                ("nuopc_emis_source_${_case}", "test_nuopc_emis_source"),
            ],
        )

    def test_every_nuopc_test_program_finalizes_mpi(self):
        # A launcher takes a rank that exits without MPI_Finalize for a failed
        # one (OpenMPI's mpiexec: "exiting improperly"), whatever its status.
        text = TESTS_CMAKE.read_text()
        block = text[text.index("find_package(MPI COMPONENTS Fortran CXX REQUIRED)") :]
        sources = sorted(set(re.findall(r"add_executable\(\s*\S+\s+(\S+\.[fF]90)\s*\)", block)))
        self.assertEqual(
            sources,
            [
                "nuopc_contract_harness.F90",
                "test_nuopc_diag_output.f90",
                "test_nuopc_emis_source.F90",
                "test_nuopc_transform.f90",
            ],
        )
        for source in sources:
            with self.subTest(source=source):
                program = (REPO_ROOT / "tests" / source).read_text()
                self.assertTrue("call ESMF_Finalize(rc=rc)" in program, source)
                self.assertFalse("ESMF_END_KEEPMPI" in program, source)


if __name__ == "__main__":
    unittest.main()
