"""Locate and run the ``srtc`` binary.

Everything this package computes is computed by the engine: a scripted run
writes the same input files a person would and calls the same command, so its
numbers are the command line's numbers.
"""

from __future__ import annotations

import json
import os
import select
import shlex
import shutil
import subprocess
import tempfile
import threading
import weakref
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

from .errors import EngineError, EngineNotFound, EngineTooOld, SrtcError
from .materials import (
    CUSTOM_ID_BASE,
    CustomMaterial,
    Material,
    Materials,
    append_custom_material,
    read_custom_materials,
)

# Output schemas this version of the package reads.
INFO_SCHEMA = "srtc.info/1"
DETECTOR_REPORT_SCHEMA = "srtc.detector_report/1"

# Where a library keeps the definitions of materials of the user's own. They
# live inside it because the library stores their cross sections by id: a
# definition and the data built from it must travel together.
CUSTOM_DIR = "custom_materials"


@dataclass
class CompletedRun:
    """What one engine invocation printed."""

    args: list[str]
    returncode: int
    stdout: str
    stderr: str
    #: Environment variables the result depends on.
    env: "dict[str, str]" = field(default_factory=dict)

    @property
    def command_line(self) -> str:
        """The command as a shell would take it, with the variables it needs."""
        settings = "".join(f"{k}={shlex.quote(v)} " for k, v in self.env.items())
        return settings + shlex.join(self.args)

    @property
    def log(self) -> str:
        """Standard error followed by standard output."""
        return (self.stderr or "") + (self.stdout or "")


def _repo_root() -> Path | None:
    """The source checkout this file sits in, if it is in one."""
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "Cargo.toml").is_file() and (parent / "srtc-data").is_dir():
            return parent
    return None


def _find_binary() -> Path:
    tried = []
    env = os.environ.get("SRTC_BIN")
    if env:
        if Path(env).is_file():
            return Path(env)
        tried.append(f"SRTC_BIN={env} (not a file)")
    on_path = shutil.which("srtc")
    if on_path:
        return Path(on_path)
    tried.append("`srtc` on PATH")
    root = _repo_root()
    if root is not None:
        built = root / "target" / "release" / "srtc"
        if built.is_file():
            return built
        tried.append(f"{built} (build it with `cargo build --release --features geometry_3d`)")
    raise EngineNotFound(
        "could not find the srtc binary. Looked for: " + "; ".join(tried) + ". "
        "Pass Engine(binary=...) or set SRTC_BIN."
    )


def _find_data_dir(binary: Path) -> Path | None:
    env = os.environ.get("SRTC_DATA_DIR")
    if env:
        return Path(env)
    candidates = []
    root = _repo_root()
    if root is not None:
        candidates.append(root / "data" / "processed" / "jendl-5")
    # A binary inside a checkout: <root>/target/release/srtc.
    candidates.append(binary.resolve().parents[2] / "data" / "processed" / "jendl-5")
    for c in candidates:
        if (c / "multigroup_coupled.h5").exists():
            return c
    return None


class _Worker:
    """One ``srtc worker`` process: it keeps the physics libraries it has read
    and runs the commands sent to it, one at a time."""

    def __init__(self, binary: Path, env: "dict[str, str]", stamp: tuple):
        self.stamp = stamp
        self.proc = subprocess.Popen(
            [str(binary), "worker"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, env=env
        )

    def alive(self) -> bool:
        return self.proc.poll() is None

    def run(self, args: list[str], cwd: Path, stdout: "Path | None", stderr: "Path | None", timeout) -> int:
        """Run one command and return its exit status. A worker that the
        command ended is reported with the status the process ended with."""
        request = {
            "args": args,
            "cwd": str(cwd),
            "stdout": None if stdout is None else str(stdout),
            "stderr": None if stderr is None else str(stderr),
        }
        try:
            self.proc.stdin.write((json.dumps(request) + "\n").encode())
            self.proc.stdin.flush()
        except (BrokenPipeError, OSError):
            return self._ended()
        ready, _, _ = select.select([self.proc.stdout], [], [], timeout)
        if not ready:
            self.close(kill=True)
            raise subprocess.TimeoutExpired([str(a) for a in args], timeout)
        line = self.proc.stdout.readline()
        if not line:
            return self._ended()
        return int(json.loads(line)["returncode"])

    def _ended(self) -> int:
        code = self.proc.wait()
        return code if code != 0 else 1

    def close(self, kill: bool = False) -> None:
        if self.proc.poll() is None:
            if kill:
                self.proc.kill()
            else:
                try:
                    self.proc.stdin.close()  # end of input: the worker exits
                except OSError:
                    pass
            try:
                self.proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                self.proc.kill()
                self.proc.wait()
        for stream in (self.proc.stdin, self.proc.stdout):
            try:
                stream.close()
            except OSError:
                pass


def _close_workers(workers: "list[_Worker]") -> None:
    while workers:
        workers.pop().close()


class Engine:
    """A handle on one ``srtc`` binary and one physics library.

    Parameters
    ----------
    binary:
        Path to the ``srtc`` executable. Default: ``$SRTC_BIN``, then ``srtc``
        on ``PATH``, then ``target/release/srtc`` of the checkout this package
        is installed from.
    data_dir:
        The physics library (the directory holding ``multigroup_coupled.h5``,
        normally ``data/processed/jendl-5``). Default: ``$SRTC_DATA_DIR``, then
        the checkout's library.
    jobs:
        Worker threads for each run (default: the engine's own default, every
        core).
    allow_stale_data:
        Pass ``--allow-stale-data``: run against a library built by different
        cross-section code than this binary. Off by default, as in the engine.
    keep_loaded:
        Keep an engine process running between runs (``srtc worker``), so the
        physics libraries are read once instead of once per run: about 4 s
        saved on every run after the first. Worth it for sweeps, repeated
        seeds and any script that makes many short runs; the results are the
        same. The process holds the libraries in memory (about 1 GB, more as
        more materials are used) until :meth:`close`, the end of a ``with``
        block, or the end of the script. Default: on if ``$SRTC_KEEP_LOADED``
        is set to anything but ``0``, else off. Not available with
        :meth:`docker`.
    """

    def __init__(
        self,
        binary: str | os.PathLike | None = None,
        data_dir: str | os.PathLike | None = None,
        *,
        jobs: int | None = None,
        allow_stale_data: bool = False,
        keep_loaded: bool | None = None,
    ):
        if keep_loaded is None:
            keep_loaded = os.environ.get("SRTC_KEEP_LOADED", "0") not in ("", "0")
        self.keep_loaded = bool(keep_loaded) and hasattr(select, "select") and os.name == "posix"
        self._idle_workers: list[_Worker] = []
        self._worker_lock = threading.Lock()
        self._worker_finalizer = weakref.finalize(self, _close_workers, self._idle_workers)
        self._docker: list[str] | None = None
        self.binary = Path(binary) if binary is not None else _find_binary()
        if not self.binary.is_file():
            raise EngineNotFound(f"{self.binary} is not a file")
        found = Path(data_dir) if data_dir is not None else _find_data_dir(self.binary)
        self.data_dir = found.resolve() if found is not None else None
        self.jobs = jobs
        self.allow_stale_data = allow_stale_data
        self._info: dict | None = None
        self._materials: Materials | None = None

    @classmethod
    def docker(
        cls,
        image: str = "srtc-backend",
        data_volume: str = "srtc_srtc-data",
        *,
        data_dir: str = "/data/jendl-5",
        docker: str = "docker",
        jobs: int | None = None,
        allow_stale_data: bool = False,
    ) -> "Engine":
        """An engine that runs inside the SRTC Docker image (the release bundle).

        Each command is one ``docker run --rm``: the run's working directory is
        mounted at the same path inside the container, and the physics library
        volume is mounted read-only at ``/data``. Files outside the working
        directory are not visible to the engine, so pass spectra as
        :class:`srtc.Spectrum` objects (which are written into the run
        directory) rather than as paths.

        ``image`` needs the version tag of the installed bundle, as
        ``docker image ls srtc-backend`` shows it: ``srtc-backend:v1.2.3``.
        ``data_volume`` defaults to the volume the bundle creates.
        """
        exe = shutil.which(docker)
        if exe is None:
            raise EngineNotFound(f"`{docker}` is not on PATH")
        self = cls.__new__(cls)
        self.keep_loaded = False
        self._idle_workers = []
        self._worker_lock = threading.Lock()
        self._docker = [exe, image, data_volume]
        self.binary = Path("srtc")
        self.data_dir = Path(data_dir)
        self.jobs = jobs
        self.allow_stale_data = allow_stale_data
        self._info = None
        self._materials = None
        return self

    def _command(self, args: list[str], cwd: Path, env: "dict[str, str] | None" = None) -> list[str]:
        if self._docker is None:
            return [str(self.binary), *args]
        exe, image, volume = self._docker
        user = f"{os.getuid()}:{os.getgid()}" if hasattr(os, "getuid") else None
        cmd = [exe, "run", "--rm", "-v", f"{cwd}:{cwd}", "-w", str(cwd), "-v", f"{volume}:/data:ro"]
        cmd += ["-e", f"SRTC_USER_MATERIALS_DIR={self.data_dir}/{CUSTOM_DIR}"]
        for name, value in (env or {}).items():
            cmd += ["-e", f"{name}={value}"]
        if user:
            cmd += ["-u", user]
        return [*cmd, image, "srtc", *args]

    def __repr__(self) -> str:
        if self._docker is not None:
            return f"Engine.docker(image={self._docker[1]!r}, data_volume={self._docker[2]!r})"
        return f"Engine(binary={str(self.binary)!r}, data_dir={str(self.data_dir)!r})"

    # -- running -----------------------------------------------------------

    def run(
        self,
        args: Sequence[str | os.PathLike],
        *,
        cwd: str | os.PathLike | None = None,
        check: bool = True,
        echo: bool = False,
        timeout: float | None = None,
        env: dict[str, str] | None = None,
    ) -> CompletedRun:
        """Run ``srtc <args>`` and return what it printed.

        This is the escape hatch: any engine command works, including ones this
        package has no function for. ``echo=True`` streams the engine's
        progress to the terminal instead of capturing it. ``env`` adds
        environment variables for the engine.
        """
        cwd = Path(cwd).resolve() if cwd is not None else Path.cwd()
        cmd = self._command([str(a) for a in args], cwd, env)
        full_env = dict(os.environ)
        needed = {}
        custom = self.custom_materials_dir
        if self._docker is None and custom is not None and custom.is_dir():
            # Without it the engine does not know these materials, and a ray
            # trace passes through them as if they were empty.
            needed["SRTC_USER_MATERIALS_DIR"] = str(custom.resolve())
            full_env |= needed
        if env:
            full_env.update(env)
        if self._runs_in_worker(cmd, env):
            return self._run_in_worker(cmd, cwd, full_env, needed, check=check, echo=echo, timeout=timeout)
        if echo:
            proc = subprocess.run(cmd, cwd=cwd, env=full_env, timeout=timeout)
            done = CompletedRun(cmd, proc.returncode, "", "", needed)
        else:
            proc = subprocess.run(
                cmd, cwd=cwd, env=full_env, timeout=timeout, capture_output=True, text=True
            )
            done = CompletedRun(cmd, proc.returncode, proc.stdout, proc.stderr, needed)
        if check and done.returncode != 0:
            raise EngineError(cmd, done.returncode, done.stdout, done.stderr)
        return done

    # -- the kept engine process ------------------------------------------

    def _runs_in_worker(self, cmd: list[str], env: "dict[str, str] | None") -> bool:
        """Whether this command goes to a kept process. Not with variables of
        its own (the process already has its environment), and not ``data``
        commands: they change the library and the material catalogue, which a
        running process has already read."""
        return self.keep_loaded and self._docker is None and not env and cmd[1:2] not in (["data"], ["worker"])

    def _worker_stamp(self, full_env: "dict[str, str]") -> tuple:
        """Everything a kept process read once at its start. A process whose
        stamp differs from this is replaced, so a rebuilt binary, a newly
        defined material or a changed ``SRTC_*`` setting takes effect as it
        would for a separate run."""

        def state(path: Path):
            try:
                st = path.stat()
            except OSError:
                return None
            return (str(path), st.st_mtime_ns, st.st_size)

        custom = self.custom_materials_dir
        defined = sorted(custom.iterdir()) if custom is not None and custom.is_dir() else []
        settings = tuple(sorted((k, v) for k, v in full_env.items() if k.startswith("SRTC_")))
        return (state(self.binary), tuple(state(p) for p in defined), settings)

    def _run_in_worker(self, cmd, cwd: Path, full_env, needed, *, check: bool, echo: bool, timeout) -> CompletedRun:
        stamp = self._worker_stamp(full_env)
        worker = None
        with self._worker_lock:
            while self._idle_workers and worker is None:
                candidate = self._idle_workers.pop()
                if candidate.alive() and candidate.stamp == stamp:
                    worker = candidate
                else:
                    candidate.close()
        if worker is None:
            worker = _Worker(self.binary, full_env, stamp)
        try:
            if echo:
                # Shown as it is printed: the process writes to the terminal.
                code = worker.run(cmd[1:], cwd, None, None, timeout)
                out = err = ""
            else:
                with tempfile.TemporaryDirectory(prefix="srtc-run-") as tmp:
                    out_path, err_path = Path(tmp) / "stdout", Path(tmp) / "stderr"
                    code = worker.run(cmd[1:], cwd, out_path, err_path, timeout)
                    out = out_path.read_text(errors="replace") if out_path.is_file() else ""
                    err = err_path.read_text(errors="replace") if err_path.is_file() else ""
        except BaseException:
            worker.close(kill=True)
            raise
        if worker.alive():
            with self._worker_lock:
                self._idle_workers.append(worker)
        else:
            worker.close()
        done = CompletedRun(cmd, code, out, err, needed)
        if check and done.returncode != 0:
            raise EngineError(cmd, done.returncode, done.stdout, done.stderr)
        return done

    def close(self) -> None:
        """Stop the engine processes ``keep_loaded`` left running and free
        their memory. The engine stays usable: the next run starts a new one."""
        with self._worker_lock:
            _close_workers(self._idle_workers)

    def __enter__(self) -> "Engine":
        return self

    def __exit__(self, *exc) -> None:
        self.close()

    def common_args(self) -> list[str]:
        """Global options every transport command of this engine should get."""
        out: list[str] = []
        if self.jobs is not None:
            out += ["--jobs", str(self.jobs)]
        if self.allow_stale_data:
            out.append("--allow-stale-data")
        return out

    # -- describing --------------------------------------------------------

    def info(self) -> dict:
        """The engine's own description of itself (``srtc info``), cached."""
        if self._info is None:
            args = ["info"]
            if self.data_dir is not None:
                args += ["--data-dir", str(self.data_dir)]
            try:
                out = self.run(args)
            except EngineError as err:
                # 125 is docker's own failure: srtc never started.
                if self._docker is not None and err.returncode == 125:
                    raise EngineNotFound(
                        f"docker could not start {self._docker[1]!r}. Give the image with its "
                        "version tag, as `docker image ls srtc-backend` lists it, e.g. "
                        f"srtc-backend:v1.2.3. docker said: {err.stderr.strip()[-300:]}"
                    ) from err
                raise EngineTooOld(
                    f"{self.binary} has no `info` command: it predates the Python "
                    "package. Rebuild or update SRTC."
                ) from err
            info = json.loads(out.stdout)
            if info.get("schema") != INFO_SCHEMA:
                raise EngineTooOld(
                    f"{self.binary} speaks {info.get('schema')!r}; this package reads "
                    f"{INFO_SCHEMA!r}. Update whichever is older."
                )
            self._info = info
        return self._info

    @property
    def version(self) -> str:
        return self.info()["srtc_version"]

    @property
    def commit(self) -> str:
        return self.info()["srtc_commit"]

    @property
    def materials(self) -> Materials:
        """The material catalogue, with which materials the library holds."""
        if self._materials is None:
            self._materials = Materials.from_info(self.info())
        return self._materials

    def require_schema(self, name: str, wanted: str) -> None:
        have = self.info().get("schemas", {}).get(name)
        if have != wanted:
            raise EngineTooOld(
                f"{self.binary} writes {name} as {have!r}; this package reads {wanted!r}"
            )

    def require_data_dir(self) -> Path:
        if self.data_dir is None:
            raise EngineNotFound(
                "no physics library found. Pass Engine(data_dir=...) or set SRTC_DATA_DIR "
                "to the directory holding multigroup_coupled.h5 (data/processed/jendl-5)."
            )
        return self.data_dir

    def build_materials(self, names: Sequence[str | int], *, echo: bool = False) -> CompletedRun:
        """Add materials to the physics library (``srtc data build-material``).

        This changes the library on disk and needs the raw nuclear-data store,
        so it is never done implicitly.
        """
        ids = [self.materials.resolve(n).slug for n in names]
        done = self.run(
            ["data", "build-material", "--materials", ",".join(ids), "--out", self.require_data_dir()],
            echo=echo,
        )
        self._info = None
        self._materials = None
        return done


    # -- custom materials --------------------------------------------------

    @property
    def custom_materials_dir(self) -> Path | None:
        """Where this library's custom materials are defined:
        ``$SRTC_USER_MATERIALS_DIR`` if set, else ``custom_materials`` inside
        the library."""
        env = os.environ.get("SRTC_USER_MATERIALS_DIR")
        if env:
            return Path(env)
        return None if self.data_dir is None else self.data_dir / CUSTOM_DIR

    def custom_materials(self) -> dict[int, CustomMaterial]:
        """``{id: material}`` for every custom material defined for this library."""
        if self._docker is not None:
            return {}
        where = self.custom_materials_dir
        return {} if where is None else read_custom_materials(where)

    def with_library_copy(self, directory: "str | os.PathLike") -> "Engine":
        """This engine on its own copy of the physics library in ``directory``.

        Adding a material changes the library on disk. Work on a copy to leave
        a shared one as it is. A copy that already exists is used as it stands,
        so a script can be run again.
        """
        if self._docker is not None:
            raise SrtcError("a library inside a Docker volume cannot be copied from here")
        target = Path(directory).resolve()
        if not (target / "multigroup_coupled.h5").is_file():
            if target.exists() and any(target.iterdir()):
                raise SrtcError(f"{target} exists and is not a physics library")
            partial = target.with_name(target.name + ".partial")
            shutil.copytree(self.require_data_dir(), partial, dirs_exist_ok=True)
            if target.exists():
                target.rmdir()
            partial.rename(target)
        return Engine(
            self.binary,
            target,
            jobs=self.jobs,
            allow_stale_data=self.allow_stale_data,
            keep_loaded=self.keep_loaded,
        )

    def add_custom_material(
        self, material: CustomMaterial, *, build: bool = True, echo: bool = False
    ) -> Material:
        """Define ``material`` for this library and build its cross sections.

        Building takes several minutes, changes the library on disk (see
        :meth:`with_library_copy`) and needs the raw nuclear-data store. A
        material that is already there is not built again. The name of an
        existing material cannot be reused for a different one: the library
        keeps cross sections, not the recipe, so a changed composition would
        silently run on the old data.
        """
        if self._docker is not None:
            raise SrtcError(
                "the Docker image has no raw nuclear data to build a material from; "
                "add it with an engine from a source checkout"
            )
        where = self.custom_materials_dir
        if where is None:
            self.require_data_dir()  # raises, saying what to set
        defined = self.custom_materials()
        same = [i for i, m in defined.items() if m.slug == material.slug]
        if same:
            if not _same_recipe(defined[same[0]], material):
                raise SrtcError(
                    f"this library already has a different material called {material.name!r}; "
                    "give the new one another name"
                )
        else:
            if material.slug in self.materials:
                raise SrtcError(f"{material.name!r} is a built-in material; choose another name")
            # Skip ids the library holds data for even if their definition is gone.
            taken = [*defined, *(self.materials.library_ids or ())]
            new_id = max([CUSTOM_ID_BASE - 1, *taken]) + 1
            append_custom_material(where, material, new_id)
            self._info = None
            self._materials = None
        entry = self.materials.resolve(material.slug)
        if build and not self.materials.in_library(entry):
            self.build_materials([entry.id], echo=echo)
            if not self.materials.in_library(entry):
                raise SrtcError(f"the engine did not add {material.name!r} to {self.data_dir}")
        return self.materials.resolve(material.slug)


def _same_recipe(a: CustomMaterial, b: CustomMaterial) -> bool:
    fa, fb = a.weight_fractions(), b.weight_fractions()
    return (
        abs(a.density_g_cm3 - b.density_g_cm3) <= 1e-9 * b.density_g_cm3
        and fa.keys() == fb.keys()
        and all(abs(fa[s] - fb[s]) <= 1e-6 for s in fa)
    )


_default: Engine | None = None


def default_engine() -> Engine:
    """The engine used when a function is not given one. Created on first use."""
    global _default
    if _default is None:
        image = os.environ.get("SRTC_DOCKER_IMAGE")
        if image and not os.environ.get("SRTC_BIN"):
            _default = Engine.docker(image, os.environ.get("SRTC_DOCKER_VOLUME", "srtc_srtc-data"))
        else:
            _default = Engine()
    return _default


def set_default_engine(engine: Engine | None) -> None:
    """Make ``engine`` the one every function uses by default (``None`` resets)."""
    global _default
    _default = engine
