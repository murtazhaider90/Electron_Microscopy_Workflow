"""Many simulations from one saved request, without a window.

    python -m abtem_ase_workbench.application.batch setup.emwrun particle*.xyz --output results
    python -m abtem_ase_workbench.application.batch setup.emwrun --output series --vary defocus_angstrom=0,200,400

A ``.emwrun`` file is saved with ``project_store.save_request`` and is part of every replay folder. Each
structure file replaces the specimen; view and all settings stay. A run that fails is written down in
``summary.csv`` and the next one starts. Runs go through the same worker queue as in the window.
"""

from __future__ import annotations

import argparse
from collections.abc import Callable, Iterable, Sequence
import csv
from dataclasses import dataclass
from pathlib import Path
import sys

from ..core.errors import WorkbenchError
from ..core.models import SimulationRequest, SpecimenSnapshot
from .export import _file_word, save_raw, save_result
from .jobs import JobService
from .sweeps import SWEEP_FIELDS, SweepPlan, swept_value

SUMMARY = "summary.csv"
RUN_TIMEOUT_SECONDS = 24 * 3600.0


@dataclass(frozen=True)
class BatchItem:
    """One run to do. ``problem`` explains an input that could not be prepared; it is reported, not run."""

    name: str
    request: SimulationRequest | None
    problem: WorkbenchError | None = None


@dataclass(frozen=True)
class BatchRow:
    """One line of the summary. ``state`` is that of the queue: succeeded, failed, interrupted or cancelled."""

    name: str
    state: str
    error_code: str
    message: str
    seconds: float
    files: tuple[str, ...]
    request: SimulationRequest | None


def read_specimen(path: str | Path) -> SpecimenSnapshot:
    """Any structure file that ASE reads. A particle without a box gets one that fits every tilt."""
    import ase.io

    from ..core.specimen_tools import fit_tilt_safe_box

    path = Path(path)
    try:
        atoms = ase.io.read(path, index=-1)  # the last frame of a trajectory, as in the window
    except FileNotFoundError as exc:
        raise WorkbenchError("missing_file", f"“{path.name}” does not exist.") from exc
    except Exception as exc:  # ASE has a parser for every format, with errors of every kind
        raise WorkbenchError(
            "bad_structure", f"“{path.name}” could not be read as a structure.", "Check the file format."
        ) from exc
    if not atoms.pbc.any() and atoms.cell.rank < 3:
        atoms = fit_tilt_safe_box(atoms)
    return SpecimenSnapshot.from_atoms(atoms, source=path.name)


def plan_batch(
    base: SimulationRequest, specimens: Iterable[str | Path] = (), vary: dict | None = None
) -> list[BatchItem]:
    """Every specimen with every combination of the settings in ``vary`` ({name in SWEEP_FIELDS: values})."""
    items = []
    for path in [Path(p) for p in specimens] or [None]:
        name = path.stem if path else (base.label or "run")
        try:
            request = base if path is None else base.with_changes(specimen=read_specimen(path), label=path.stem)
        except WorkbenchError as problem:
            items.append(BatchItem(name, None, problem))
            continue
        runs = SweepPlan(request, vary).requests() if vary else [request]
        items += [BatchItem(f"{name}: {r.label}" if vary else name, r) for r in runs]
    return items


def run_batch(
    items: Sequence[BatchItem],
    folder: str | Path,
    raw: bool = True,
    service: JobService | None = None,
    report: Callable[[str], None] = lambda text: None,
) -> list[BatchRow]:
    """Run all items one after the other. Writes PNG and JSON (and raw data) per run and ``summary.csv``.

    The summary is written after every run, so an interrupted batch keeps what it finished. The folder
    must be empty or new; nothing is ever overwritten.
    """
    folder = Path(folder)
    if folder.exists() and any(folder.iterdir()):
        raise WorkbenchError("folder_not_empty", f"“{folder.name}” already contains files.", "Choose another folder.")
    folder.mkdir(parents=True, exist_ok=True)
    own = service is None
    service = service or JobService()
    rows: list[BatchRow] = []
    try:
        for number, item in enumerate(items, 1):
            report(f"{number} of {len(items)}: {item.name}")
            rows.append(_run_one(service, item, folder / f"{number:03d}_{_file_word(item.name)[:60]}", raw))
            if rows[-1].state != "succeeded":
                report(f"   {rows[-1].message}")
            _write_summary(rows, folder / SUMMARY)
    finally:
        if own:
            service.shutdown()
    return rows


def _run_one(service: JobService, item: BatchItem, stem: Path, raw: bool) -> BatchRow:
    if item.request is None:
        problem = item.problem or WorkbenchError("bad_input", "This input could not be prepared.")
        return BatchRow(item.name, "failed", problem.code, str(problem), 0.0, (), None)
    job_id = service.submit(item.request)
    try:
        last = service.wait(job_id, timeout=RUN_TIMEOUT_SECONDS, interval=0.05)[-1]
    except TimeoutError:
        service.cancel(job_id)
        return BatchRow(item.name, "cancelled", "timeout", "The run took more than a day.", 0.0, (), item.request)
    seconds = round(service.job(job_id).elapsed, 2)
    if last.state != "succeeded":
        error = last.error or WorkbenchError(last.state, "The run did not finish.")
        text = f"{error.summary} {error.action}".strip()
        return BatchRow(item.name, last.state, error.code, text, seconds, (), item.request)
    try:
        written = [save_result(last.result, stem.with_name(f"{stem.name}.png"))]
        if raw:
            written += save_raw(last.result, stem.with_name(f"{stem.name}.npz"))
    except OSError as exc:
        return BatchRow(
            item.name, "failed", "not_saved", f"The result could not be saved: {exc}", seconds, (), item.request
        )
    return BatchRow(item.name, "succeeded", "", "", seconds, tuple(p.name for p in written), item.request)


def _write_summary(rows: Sequence[BatchRow], path: Path) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            ["name", "state", "error_code", "message", "seconds", "files", "mode", "specimen_sha256", "request_id"]
            + list(SWEEP_FIELDS)
        )
        for row in rows:
            r = row.request
            about = [r.mode, r.specimen.checksum, r.request_id] if r else ["", "", ""]
            values = [swept_value(r, name) for name in SWEEP_FIELDS] if r else [""] * len(SWEEP_FIELDS)
            writer.writerow(
                [row.name, row.state, row.error_code, row.message, row.seconds, " ".join(row.files), *about, *values]
            )


def _variation(text: str) -> tuple[str, list[float]]:
    name, _, values = text.partition("=")
    if name not in SWEEP_FIELDS:
        raise argparse.ArgumentTypeError(f"{name} cannot be varied. Choose from: {', '.join(SWEEP_FIELDS)}")
    try:
        return name, [float(v) for v in values.split(",")]
    except ValueError:
        raise argparse.ArgumentTypeError(f"{values} is not a list of numbers such as 0,200,400") from None


def main(arguments: Sequence[str] | None = None) -> int:
    """Command line. Returns 0 if every run succeeded, 1 if some failed, 2 if nothing could start."""
    from .project_store import load_request

    parser = argparse.ArgumentParser(
        prog="python -m abtem_ase_workbench.application.batch", description="Many simulations from one saved request."
    )
    parser.add_argument("request", type=Path, help="settings and view, a .emwrun file")
    parser.add_argument("specimens", type=Path, nargs="*", help="structure files; without any, the stored specimen")
    parser.add_argument("--output", type=Path, required=True, help="new or empty folder for the results")
    parser.add_argument("--vary", type=_variation, action="append", default=[], metavar="NAME=VALUE,VALUE")
    parser.add_argument("--no-raw", action="store_true", help="save pictures and records only, no raw numbers")
    options = parser.parse_args(arguments)
    try:
        items = plan_batch(load_request(options.request), options.specimens, dict(options.vary) or None)
        rows = run_batch(items, options.output, not options.no_raw, report=lambda text: print(text, flush=True))
    except WorkbenchError as problem:
        print(f"{problem.summary} {problem.action}".strip(), file=sys.stderr)
        return 2
    failed = sum(row.state != "succeeded" for row in rows)
    print(f"{len(rows) - failed} of {len(rows)} runs succeeded. Summary: {options.output / SUMMARY}")
    return 1 if failed else 0


if __name__ == "__main__":  # the worker process is spawned, so this guard is required
    raise SystemExit(main())
