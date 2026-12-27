"""Helper processes end with the program, and load code only from where they should."""

import os
import subprocess
import sys
import time
from pathlib import Path

import psutil
import pytest

from abtem_ase_workbench.application.jobs import JobService
from emworkbench import runtime

ROOT = Path(__file__).resolve().parents[1]
RUNNER = """
import subprocess, sys, time
def runner(request, progress):
    child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(120)"])
    progress(str(child.pid))
    while True:  # busy, as a calculation is, and deaf to its pipe
        sum(range(1000))
"""
WINDOW = """
import sys, time
sys.path.insert(0, sys.argv[1])
if __name__ == "__main__":
    from abtem_ase_workbench.application.jobs import JobService
    import busy_runner
    service = JobService(busy_runner.runner)
    service.submit(1)
    while not (service.current and service.current.stage):
        service.poll()
        time.sleep(0.02)
    print(service._process.pid, service.current.stage, flush=True)
    time.sleep(120)
"""


def gone(pid, seconds=15):
    until = time.monotonic() + seconds
    while time.monotonic() < until:
        try:
            if psutil.Process(pid).status() == psutil.STATUS_ZOMBIE:
                return True
        except psutil.NoSuchProcess:
            return True
        time.sleep(0.05)
    return False


@pytest.fixture
def busy_runner(tmp_path, monkeypatch):
    (tmp_path / "busy_runner.py").write_text(RUNNER)
    (tmp_path / "window.py").write_text(WINDOW)
    monkeypatch.syspath_prepend(tmp_path)
    yield tmp_path
    sys.modules.pop("busy_runner", None)


def test_worker_and_its_children_end_when_the_window_is_killed(busy_runner):
    """In 2.1 a running calculation went on until it was finished, which can take hours."""
    window = subprocess.Popen(
        [sys.executable, str(busy_runner / "window.py"), str(ROOT)],
        stdout=subprocess.PIPE,
        text=True,
        env={**os.environ, "PYTHONPATH": os.pathsep.join([str(ROOT), str(busy_runner)])},
    )
    with window:
        worker, child = map(int, window.stdout.readline().split())
        assert psutil.pid_exists(worker) and psutil.pid_exists(child)
        window.kill()
    assert gone(worker) and gone(child)


def test_cancelling_ends_what_the_calculation_started(busy_runner):
    import busy_runner as module

    service = JobService(module.runner)
    try:
        job = service.submit(1)
        until = time.monotonic() + 60
        while not service.job(job).stage and time.monotonic() < until:
            service.poll()
            time.sleep(0.02)
        worker, child = service._process.pid, int(service.job(job).stage)
        assert service.cancel(job)
        assert gone(worker) and gone(child)
    finally:
        service.shutdown()


def _environment(tmp_path, **more):
    env = {key: value for key, value in os.environ.items() if key not in ("PYTHONSAFEPATH", "PYTHONPATH")}
    folders = ("XDG_CONFIG_HOME", "XDG_DATA_HOME", "XDG_STATE_HOME", "XDG_CACHE_HOME", "LOCALAPPDATA")
    return {**env, **{name: str(tmp_path / name) for name in folders}, **more}


def test_modules_in_the_working_folder_are_not_imported_by_helpers(tmp_path):
    """The program may be started in a download folder. Its helpers must not load code from there."""
    trap = tmp_path / "downloads"
    trap.mkdir()
    for name in ("platformdirs", "multiprocessing"):
        (trap / f"{name}.py").write_text(f"open({str(tmp_path / 'ran')!r}, 'w')")
    code = (
        "import os, subprocess, sys\n"
        "from emworkbench.runtime import configure_runtime\n"
        "from emworkbench.desktop import child_command\n"
        "configure_runtime()\n"
        "os.chdir(sys.argv[1])\n"
        "subprocess.run(child_command('--version'), check=True)\n"
        "subprocess.run([sys.executable, '-c', 'import multiprocessing'], check=True)\n"
    )
    environment = _environment(tmp_path, PYTHONPATH=str(ROOT))
    subprocess.run([sys.executable, "-c", code, str(trap)], check=True, env=environment, cwd=ROOT, timeout=120)
    assert not (tmp_path / "ran").exists()


def test_a_script_may_import_its_neighbours_also_in_its_own_processes(tmp_path):
    """The rule above is for the program. A person's own script keeps Python's ordinary behaviour."""
    (tmp_path / "helper_module.py").write_text("value = 7")
    (tmp_path / "second.py").write_text("import helper_module; print(helper_module.value)")
    (tmp_path / "first.py").write_text(
        "import helper_module, subprocess, sys\n"
        "print('inner', subprocess.run([sys.executable, 'second.py'], capture_output=True, text=True).stdout)\n"
    )
    done = subprocess.run(
        [sys.executable, "-m", "emworkbench.desktop", "--script", "first.py", "--output", "out"],
        capture_output=True,
        text=True,
        cwd=tmp_path,
        env=_environment(tmp_path, PYTHONPATH=str(ROOT)),
        timeout=120,
    )
    assert done.returncode == 0, done.stderr
    assert "inner 7" in done.stdout


def test_leftovers_of_a_crash_are_removed(tmp_path):
    old, new, foreign = (tmp_path / name for name in ("emw-script-old", "emw-ase-new", "other-old"))
    target = tmp_path / "keep"
    for folder in (old, new, foreign, target):
        folder.mkdir()
        (folder / "file").write_text("x")
    link = tmp_path / "emw-script-link"
    try:
        link.symlink_to(target, target_is_directory=True)
    except OSError:
        pass  # Windows without the right to create links
    past = time.time() - (runtime.KEEP_TEMPORARY_DAYS + 1) * 86400
    for folder in (old, foreign, target):
        os.utime(folder, (past, past))
    runtime.remove_old_temporary_folders(tmp_path)
    assert not old.exists() and (new / "file").exists() and (foreign / "file").exists() and (target / "file").exists()
