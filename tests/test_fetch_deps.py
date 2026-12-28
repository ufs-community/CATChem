"""Tests of util/fetch_deps.sh and of the CMake lines that read what it fetches.

The script is run for real, offline: git's url.<base>.insteadOf (given through
the environment) points the GitHub URLs at stand-in repositories, so no test
reaches the network and the script has no test hook.
"""

import os
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
FETCH_DEPS = REPO_ROOT / "util" / "fetch_deps.sh"
MUSICA_PINS = REPO_ROOT / "src/external/musica/cmake/dependencies.cmake"
GITHUB = "https://github.com/"

# FetchContent name -> (repository, ref): the script's table.
TABLE = {
    "kokkos": ("https://github.com/kokkos/kokkos.git", "5.1.1"),
    "mechanism_configuration": (
        "https://github.com/NCAR/MechanismConfiguration.git",
        "3536f64f17dc18a08d309adf4804a2bbb1f74fc0",
    ),
    "micm": (
        "https://github.com/NCAR/micm.git",
        "c2b13875f0f8e027bbcd5412803a6d261a90fa11",
    ),
    "miam": (
        "https://github.com/NCAR/miam.git",
        "8f379793ca42e76ad2017d77896e385e076f8db0",
    ),
    "tuvx": (
        "https://github.com/NCAR/tuv-x.git",
        "5dd171713d7765f8ede67dac1ab054d1374d9ab2",
    ),
}
# FetchContent name -> the prefix of its two variables in MUSICA's pins file.
MUSICA_VARIABLES = {
    "mechanism_configuration": "MECH_CONFIG",
    "micm": "MICM",
    "miam": "MIAM",
    "tuvx": "TUVX",
}
# The files the script checks for: one per submodule the build reads.
SUBMODULE_FILES = (
    "src/external/musica/CMakeLists.txt",
    "src/external/GOCART/Process_Library/GOCART2G_Process.F90",
)
GIT_ID = ["-c", "user.name=test", "-c", "user.email=test@example.invalid"]
NOTE = '"fetched by CATChem util/fetch_deps.sh"'


def git(*args, cwd=None):
    return subprocess.run(
        ["git", *args], cwd=cwd, capture_output=True, text=True, check=True
    ).stdout.strip()


def github_is(base):
    """An environment in which https://github.com/ is the directory `base`."""
    env = dict(os.environ)
    env["GIT_CONFIG_COUNT"] = "1"
    env["GIT_CONFIG_KEY_0"] = f"url.file://{base}/.insteadOf"
    env["GIT_CONFIG_VALUE_0"] = GITHUB
    return env


def run_fetch_deps(script, env, *args):
    return subprocess.run(
        ["bash", str(script), *args],
        capture_output=True,
        text=True,
        check=False,
        env=env,
    )


class FetchDepsTableTest(unittest.TestCase):
    """The script as committed: its table, and the pins the table repeats."""

    def test_list_prints_the_table_and_fetches_nothing(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix = Path(directory) / "prefix"
            result = run_fetch_deps(
                FETCH_DEPS, dict(os.environ), "--list", "--prefix", str(prefix)
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            rows = [line.split() for line in result.stdout.splitlines()]
            self.assertEqual(
                rows, [[name, url, ref] for name, (url, ref) in TABLE.items()]
            )
            self.assertFalse(prefix.exists())

    def test_kokkos_row_is_the_release_cmake_fetches(self):
        text = (REPO_ROOT / "CMakeLists.txt").read_text()
        version = re.search(r'CATCHEM_KOKKOS_VERSION\s+"([^"]+)"', text).group(1)
        # A pin that moves in CMake fails here until the script's table follows.
        self.assertEqual(TABLE["kokkos"][1], version)
        self.assertTrue("github.com/kokkos/kokkos/releases/download/" in text)

    @unittest.skipUnless(MUSICA_PINS.is_file(), "the MUSICA submodule is not here")
    def test_musica_rows_are_the_pins_of_the_musica_submodule(self):
        pins = dict(
            re.findall(r"set_git_default\((\w+)\s+([^\s)]+)\)", MUSICA_PINS.read_text())
        )
        for name, variable in MUSICA_VARIABLES.items():
            self.assertEqual(
                TABLE[name],
                (pins[f"{variable}_GIT_REPOSITORY"], pins[f"{variable}_GIT_TAG"]),
                name,
            )


class FetchDepsRunTest(unittest.TestCase):
    """The script run in a stand-in checkout against stand-in origins."""

    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.tmp = Path(directory.name).resolve()
        self.root = self.tmp / "CATChem"
        self.deps = self.root / "deps"  # the default prefix: <repository>/deps
        self.base = self.tmp / "github"
        self.unreachable = github_is(self.tmp / "unreachable")
        self.env = github_is(self.base)
        self.commits, self.table = self._origins()
        self.script = self._checkout()

    def _origins(self):
        """One stand-in origin per row, the row's commit one behind the branch
        tip. The kokkos row is a tag (annotated, as upstream's are). The other
        rows are commit ids, which a stand-in cannot be given: the table of the
        copied script names the stand-in's commits instead."""
        commits, table = {}, {}
        for name, (url, ref) in TABLE.items():
            origin = self.base / url[len(GITHUB) :]
            origin.mkdir(parents=True)
            git("init", "-q", cwd=origin)
            (origin / "CMakeLists.txt").write_text(f"# {name} {ref}\n")
            git("add", "-A", cwd=origin)
            git(*GIT_ID, "commit", "-q", "-m", f"{name} {ref}", cwd=origin)
            commits[name] = git("rev-parse", "HEAD", cwd=origin)
            if name == "kokkos":
                git(*GIT_ID, "tag", "-a", "-m", ref, ref, cwd=origin)
                table[name] = (url, ref)
            else:
                table[name] = (url, commits[name])
            (origin / "later.txt").write_text("after the pin\n")
            git("add", "-A", cwd=origin)
            git(*GIT_ID, "commit", "-q", "-m", "after the pin", cwd=origin)
        return commits, table

    def _checkout(self, submodules=True):
        script = self.root / "util" / "fetch_deps.sh"
        script.parent.mkdir(parents=True, exist_ok=True)
        text = FETCH_DEPS.read_text()
        for name, (_, ref) in TABLE.items():
            if self.table[name][1] != ref:
                self.assertEqual(text.count(ref), 1, name)
                text = text.replace(ref, self.table[name][1])
        script.write_text(text)
        shutil.rmtree(self.root / "src", ignore_errors=True)
        if submodules:
            for path in SUBMODULE_FILES:
                (self.root / path).parent.mkdir(parents=True)
                (self.root / path).write_text("# stand-in\n")
        return script

    def test_fetches_each_row_at_its_ref(self):
        result = run_fetch_deps(self.script, self.env)
        self.assertEqual(result.returncode, 0, result.stderr)

        for name, commit in self.commits.items():
            checkout = self.deps / name
            self.assertEqual(git("rev-parse", "HEAD", cwd=checkout), commit)
            self.assertEqual(
                git("rev-parse", "--is-shallow-repository", cwd=checkout), "true"
            )
            self.assertFalse((checkout / "later.txt").exists())
        self.assertEqual(
            (self.deps / "manifest.txt").read_text().splitlines(),
            [
                f"{name} {url} {ref} {self.commits[name]}"
                for name, (url, ref) in self.table.items()
            ],
        )
        # Paths relative to the file itself: the directory moves with the checkout.
        cache = (self.deps / "catchem-deps.cmake").read_text().splitlines()
        self.assertEqual(
            [line for line in cache if not line.startswith("#")],
            [
                f"set(FETCHCONTENT_SOURCE_DIR_{name.upper()}"
                f' "${{CMAKE_CURRENT_LIST_DIR}}/{name}" CACHE PATH {NOTE})'
                for name in TABLE
            ],
        )
        # With the default prefix CATChem's own CMakeLists.txt reads the file.
        self.assertFalse("-C " in result.stdout, result.stdout)
        self.assertTrue("no configure argument" in result.stdout, result.stdout)

    def test_second_run_needs_no_network(self):
        self.assertEqual(run_fetch_deps(self.script, self.env).returncode, 0)
        manifest = (self.deps / "manifest.txt").read_text()

        result = run_fetch_deps(self.script, self.unreachable)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((self.deps / "manifest.txt").read_text(), manifest)

    def test_prefix_prints_the_configure_argument(self):
        prefix = self.tmp / "elsewhere"
        result = run_fetch_deps(self.script, self.env, "--prefix", str(prefix))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(
            git("rev-parse", "HEAD", cwd=prefix / "tuvx"), self.commits["tuvx"]
        )
        argument = f"-C {prefix}/catchem-deps.cmake"
        self.assertTrue(argument in result.stdout, result.stdout)
        self.assertFalse(self.deps.exists())

    def test_directory_at_another_ref_fails_and_is_kept(self):
        self.assertEqual(run_fetch_deps(self.script, self.env).returncode, 0)
        kokkos = self.deps / "kokkos"
        # As if the table's pin had moved since.
        git("config", "fetch-deps.ref", "5.0.0", cwd=kokkos)

        result = run_fetch_deps(self.script, self.env)
        self.assertNotEqual(result.returncode, 0)
        for expected in (str(kokkos), "5.0.0", "5.1.1"):
            self.assertTrue(expected in result.stderr, result.stderr)
        self.assertEqual(git("rev-parse", "HEAD", cwd=kokkos), self.commits["kokkos"])

    def test_leaves_a_foreign_directory_alone(self):
        foreign = self.deps / "micm"
        foreign.mkdir(parents=True)
        (foreign / "mine.txt").write_text("not the script's\n")

        result = run_fetch_deps(self.script, self.env)
        self.assertNotEqual(result.returncode, 0)
        self.assertTrue(str(foreign) in result.stderr, result.stderr)
        self.assertTrue((foreign / "mine.txt").exists())
        self.assertFalse((self.deps / "catchem-deps.cmake").exists())

    def test_failed_fetch_removes_what_it_created(self):
        result = run_fetch_deps(self.script, self.unreachable)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(self.deps.exists())

    def test_missing_submodule_fails_with_the_command(self):
        script = self._checkout(submodules=False)
        result = run_fetch_deps(script, self.env)
        self.assertNotEqual(result.returncode, 0)
        command = "git submodule update --init --recursive"
        self.assertTrue(command in result.stderr, result.stderr)
        self.assertFalse(self.deps.exists())


class FetchedSourcesInCMakeTest(unittest.TestCase):
    def test_cmake_reads_the_fetched_sources_before_the_first_lookup(self):
        text = (REPO_ROOT / "CMakeLists.txt").read_text()
        # From the model's own directory (CATChem may be a subdirectory of a
        # host model), before Kokkos is looked for and before MUSICA is added.
        include = text.index('"${CMAKE_CURRENT_SOURCE_DIR}/deps/catchem-deps.cmake"')
        self.assertLess(text.index("project(CATChem"), include)
        self.assertLess(include, text.index("find_package(Kokkos"))
        self.assertLess(include, text.index("add_subdirectory("))
        self.assertTrue("Using fetched dependency sources from" in text)

    def test_the_default_prefix_is_never_committed(self):
        inside = subprocess.run(
            ["git", "rev-parse", "--is-inside-work-tree"],
            cwd=REPO_ROOT,
            capture_output=True,
            check=False,
        )
        if inside.returncode != 0:
            self.skipTest("not a git checkout")
        ignored = subprocess.run(
            ["git", "check-ignore", "-q", "deps/manifest.txt"],
            cwd=REPO_ROOT,
            check=False,
        )
        self.assertEqual(ignored.returncode, 0)


if __name__ == "__main__":
    unittest.main()
