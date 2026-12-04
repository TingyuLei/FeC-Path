from __future__ import annotations

import json
import os
import sys
import tarfile
import uuid
from pathlib import Path
from typing import Any, Callable

from .analysis.event_context import main as event_context_main
from .analysis.non_otp import run_non_otp_structure
from .analysis.shape_macroepisodes import main as shape_macro_main
from .analysis.gsnmd_phase import run_gsnmd_phase_audit
from .analysis.gsnmd_cycle import run_gsnmd_within_cycle_audit
from .audit import run_frozen_reference_audit
from .core.baseline import execute
from .core.calibration import run_calibrated_analysis
from .core.endpoint_confidence import run_endpoint_confidence
from .core.mechanism import run_mechanism_analysis
from .core.path_reconstruction import run_path_reconstruction
from .project import existing_cases, initialize_project, run_preflight
from .provenance import (
    atomic_publish_directory,
    control_dir,
    log_stage,
    mark_stage,
    now_iso,
    sha256_file,
    stage_done,
    utc_stamp,
    write_json,
)
from .reporting.complete import publish_complete_results
from .reporting.complete_figures import generate_complete_figures
from .reporting.paper import build_paper_package
from .science import VERSION

STAGES = (
    "baseline",
    "calibrated_endpoints",
    "path_reconstruction",
    "endpoint_confidence",
    "mechanism",
    "non_otp_structure",
    "event_context",
    "shape_macroepisodes",
    "gsnmd_phase_audit",
    "gsnmd_within_cycle_audit",
    "scientific_audit",
    "public_tables",
    "figures",
    "paper_package",
)


def package_root() -> Path:
    return Path(__file__).resolve().parents[2]


def engine_root(output: Path) -> Path:
    return Path(output) / ".engine"


def create_output(project_root: Path, output: Path | None = None) -> Path:
    project = Path(project_root).resolve()
    out = (
        Path(output).resolve()
        if output is not None
        else project / "FeC_Path_results_final" / f"FEC_PATH_{utc_stamp()}"
    )
    out.mkdir(parents=True, exist_ok=True)
    (out / "results").mkdir(exist_ok=True)
    (out / "audit").mkdir(exist_ok=True)

    write_json(
        out / "RUN.json",
        {
            "software": "FeC-Path",
            "version": VERSION,
            "project_root": str(project),
            "output_root": str(out),
            "created_utc": now_iso(),
            "science_contract": "docs/SCIENTIFIC_CONTRACT_CN.md",
            "internal_workspace": ".engine",
        },
    )

    pointer = project / "FeC_Path_results_final" / "LATEST_OUTPUT.txt"
    pointer.parent.mkdir(parents=True, exist_ok=True)
    pointer.write_text(str(out) + "\n", encoding="utf-8")
    return out


def _read_json(path: Path) -> dict[str, Any] | None:
    try:
        return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else None
    except Exception:
        return None



def _atomic_publish_directory(
    target: Path,
    builder,
) -> dict[str, Any]:
    """Build a publication directory in a sibling staging directory and publish atomically.

    The live target is NEVER recursively deleted. If a prior target exists, it is
    renamed to a hidden `.NAME.previous_*` directory first. This is intentionally
    NFS-safe: open files in the previous tree do not block publication of the new tree.

    A previous directory is retained after a successful publish for rollback/audit.
    It can be removed later once no process has it open.
    """
    target = Path(target).resolve()
    target.parent.mkdir(parents=True, exist_ok=True)

    token = f"{utc_stamp()}_{os.getpid()}_{uuid.uuid4().hex[:8]}"
    staging = target.parent / f".{target.name}.staging_{token}"
    previous = target.parent / f".{target.name}.previous_{token}"

    if staging.exists() or previous.exists():
        raise RuntimeError("Unexpected atomic-publication path collision")

    staging.mkdir(parents=False, exist_ok=False)
    old_renamed = False
    try:
        result = builder(staging)
        if not staging.is_dir():
            raise RuntimeError(f"Publication builder did not leave staging directory: {staging}")

        if target.exists():
            os.replace(target, previous)
            old_renamed = True

        try:
            os.replace(staging, target)
        except Exception:
            # Restore the prior public tree if publication of the new tree fails.
            if old_renamed and previous.exists() and not target.exists():
                os.replace(previous, target)
            raise

        payload: dict[str, Any]
        if isinstance(result, dict):
            payload = dict(result)
        else:
            payload = {"builder_result": result}

        payload["published_to"] = str(target)
        payload["previous_publication"] = str(previous) if old_renamed else None
        payload["atomic_publish"] = True
        payload["live_tree_rmtree_used"] = False
        return payload
    except Exception:
        # Best-effort cleanup is confined to the never-published staging tree.
        # Failure here is harmless; it remains hidden and does not affect target.
        if staging.exists():
            try:
                shutil.rmtree(staging)
            except Exception:
                pass
        raise

def _validate_baseline(output: Path) -> bool:
    engine = engine_root(output)
    descriptors = engine / "01_fresh_descriptors" / "descriptors"
    return bool(
        _read_json(engine / "RUN_MANIFEST.json")
        and len(list(descriptors.glob("Fe*__rep*.h5"))) == 30
    )


def _validate_calibration(output: Path) -> bool:
    engine = engine_root(output)
    registration = engine / "02_registration_and_depth" / "registered_coordinate_sidecars"
    return bool(
        len(list(registration.glob("Fe*__rep*.h5"))) == 30
        and (engine / "04_endpoint_core" / "sidecars").is_dir()
        and (engine / "05_direct_endpoint_graph").is_dir()
    )


def _validate_paths(output: Path) -> bool:
    return (
        engine_root(output)
        / "06_path_reconstruction"
        / "path_gateway_destination_core_events.csv.gz"
    ).is_file()


def _validate_endpoint_confidence(output: Path) -> bool:
    return (
        engine_root(output)
        / "14_endpoint_confidence"
        / "EVENT_ENDPOINT_CONFIDENCE.csv.gz"
    ).is_file()


def _validate_mechanism(output: Path) -> bool:
    status = _read_json(engine_root(output) / "mechanism" / "MECHANISM_STATUS.json")
    return bool(status and status.get("cases_complete") == 30)


def _validate_non_otp(output: Path) -> bool:
    status = _read_json(engine_root(output) / "non_otp_structure" / "NON_OTP_STATUS.json")
    return bool(
        status
        and status.get("cases_complete") == 30
        and status.get("reason_partition_complete") is True
    )


def _validate_event_context(output: Path) -> bool:
    status = _read_json(engine_root(output) / "event_context" / "EVENT_CONTEXT_STATUS.json")
    return bool(
        status
        and status.get("cases_complete") == 30
        and status.get("reason_partition_complete") is True
    )


def _validate_shape_macroepisodes(output: Path) -> bool:
    status = _read_json(
        engine_root(output) / "shape_macroepisodes" / "SHAPE_MACROEPISODE_STATUS.json"
    )
    invariants = status.get("invariants", {}) if status else {}
    return bool(
        status
        and status.get("cases_complete") == 30
        and invariants.get("reason_partition_complete") is True
    )


def _validate_gsnmd_phase_audit(output: Path) -> bool:
    status = _read_json(engine_root(output) / "gsnmd_phase_audit" / "GSNMD_PHASE_AUDIT_STATUS.json")
    invariants = status.get("invariants", {}) if status else {}
    return bool(
        status
        and int(status.get("schema_version", 0)) >= 2
        and status.get("pass") is True
        and status.get("cases_complete") == 30
        and invariants.get("phase_fractions_sum_one_by_case") is True
        and invariants.get("internal_other_not_reclassified") is True
        and (engine_root(output) / "gsnmd_phase_audit" / "NON_OTP_RELAXATION_SUMMARY.csv").is_file()
    )


def _validate_gsnmd_within_cycle_audit(output: Path) -> bool:
    status = _read_json(engine_root(output) / "gsnmd_within_cycle_audit" / "WITHIN_CYCLE_AUDIT_STATUS.json")
    invariants = status.get("invariants", {}) if status else {}
    return bool(
        status
        and int(status.get("schema_version", 0)) >= 3
        and status.get("pass") is True
        and status.get("cases_processed") == 30
        and invariants.get("eligible_clear_otp_reconstructed") is True
        and invariants.get("otp_gateway_parse_failures_zero") is True
    )


def gsnmd_audit(output: Path, policy: Path | None = None) -> dict[str, Any]:
    out = Path(output).resolve()
    engine = engine_root(out)
    override = None
    if policy is not None:
        override = json.loads(Path(policy).read_text(encoding="utf-8"))
    phase_result = _atomic(
        engine / "gsnmd_phase_audit",
        lambda temporary: run_gsnmd_phase_audit(
            engine, package_root(), outdir=temporary, overwrite=True, policy_override=override
        ),
    )
    mark_stage(out, "gsnmd_phase_audit", phase_result)
    cycle_result = _atomic(
        engine / "gsnmd_within_cycle_audit",
        lambda temporary: run_gsnmd_within_cycle_audit(
            engine, package_root(), outdir=temporary, overwrite=True
        ),
    )
    mark_stage(out, "gsnmd_within_cycle_audit", cycle_result)
    return {"phase": phase_result, "within_cycle": cycle_result}


def _validate_audit(output: Path) -> bool:
    status = _read_json(Path(output) / "audit" / "scientific_reference_audit.json")
    return bool(status and status.get("pass") is True)


def _validate_tables(output: Path) -> bool:
    status = _read_json(Path(output) / "results" / "PUBLICATION_MANIFEST.json")
    return bool(status and int(status.get("schema_version", 0)) >= 3)


def _validate_figures(output: Path) -> bool:
    status = _read_json(Path(output) / "figures" / "COMPLETE_FIGURE_MANIFEST.json")
    return bool(status and int(status.get("schema_version", 0)) >= 4)


def _validate_paper_package(output: Path) -> bool:
    status = _read_json(Path(output) / "paper_package" / "PAPER_PACKAGE_MANIFEST.json")
    return bool(status and int(status.get("schema_version", 0)) >= 3)


def _run_stage(
    output: Path,
    name: str,
    validator: Callable[[Path], bool],
    runner: Callable[[], Any],
    force: bool = False,
) -> Any:
    if not force and stage_done(output, name) and validator(output):
        print(f"[FeC-Path] skip verified {name}", flush=True)
        return {"skipped": True}

    if not force and validator(output):
        mark_stage(output, name, {"adopted_existing_output": True})
        return {"adopted": True}

    log_stage(output, name, "START")
    print(f"[FeC-Path] start {name}", flush=True)
    try:
        result = runner()
        if not validator(output):
            raise RuntimeError(f"validator failed after stage: {name}")
        mark_stage(
            output,
            name,
            result if isinstance(result, dict) else {"result": result},
        )
        log_stage(output, name, "PASS")
        return result
    except Exception as exc:
        log_stage(output, name, "FAIL", f"{type(exc).__name__}: {exc}")
        write_json(
            control_dir(output) / "LAST_ERROR.json",
            {"stage": name, "error": str(exc), "time_utc": now_iso()},
        )
        raise


def _require_zero(label: str, function: Callable[[], int]) -> dict[str, int]:
    code = int(function())
    if code != 0:
        raise RuntimeError(f"{label} returned {code}")
    return {"return_code": code}


def _atomic(final: Path, builder: Callable[[Path], Any]) -> Any:
    return atomic_publish_directory(final, builder)[0]


def _run_cli_style_analysis(
    main_function: Callable[[], int],
    label: str,
    engine: Path,
    temporary_output: Path,
    status_name: str,
) -> dict[str, Any]:
    old_argv = sys.argv[:]
    sys.argv = [
        label,
        "--output",
        str(engine),
        "--package",
        str(package_root()),
        "--outdir",
        str(temporary_output),
        "--overwrite",
    ]
    try:
        return_code = main_function()
    finally:
        sys.argv = old_argv

    if int(return_code) != 0:
        raise RuntimeError(f"{label} returned {return_code}")
    return _read_json(temporary_output / status_name) or {}


def analyze(
    input_path: Path,
    output: Path,
    project: Path | None = None,
    workers: int = 30,
    make_figures: bool = True,
) -> dict[str, Any]:
    """One-click entry point.

    A complete 30-case input runs the full scientific workflow; anything
    smaller runs the descriptive partial demo.
    """
    source = Path(input_path).resolve()
    out = Path(output).resolve()
    if (source / "repeat-fin").is_dir():
        project_root = source
        initialize_project(project_root)
    else:
        project_root = Path(project).resolve() if project is not None else out / ".project"
        initialize_project(project_root, source)

    cases = existing_cases(project_root)
    if len(cases) == 30:
        return run(project_root, out, workers=workers, make_figures=make_figures)
    if not cases:
        raise RuntimeError(
            f"No trajectory cases found under {project_root / 'repeat-fin'}; "
            "expected repeat-fin/<surface>/repNN.xyz"
        )
    return run(
        project_root,
        out,
        workers=workers,
        make_figures=make_figures,
        allow_partial=True,
    )


def run(
    project_root: Path,
    output: Path | None = None,
    workers: int = 30,
    force: bool = False,
    make_figures: bool = True,
    allow_partial: bool = False,
) -> dict[str, Any]:
    project = Path(project_root).resolve()
    initialize_project(project)
    preflight = run_preflight(project, allow_partial=allow_partial)
    if not preflight.get("preflight_pass", False):
        raise RuntimeError("Preflight failed; inspect PREFLIGHT_REPORT.json")
    if allow_partial and preflight.get("mode") == "partial":
        from .demo import run_demo

        return run_demo(project, Path(output) if output is not None else project / "FeC_Path_demo", workers=1, make_figures=make_figures)

    requested_output = Path(output).resolve() if output is not None else None
    if requested_output is None or not requested_output.exists():
        out = create_output(project, requested_output)
    else:
        out = requested_output
        out.mkdir(parents=True, exist_ok=True)
        (out / "results").mkdir(exist_ok=True)
        (out / "audit").mkdir(exist_ok=True)

    engine = engine_root(out)
    engine.mkdir(exist_ok=True)

    _run_stage(
        out,
        STAGES[0],
        _validate_baseline,
        lambda: _require_zero(
            "baseline",
            lambda: execute(project, engine, package_root(), workers=workers),
        ),
        force,
    )
    _run_stage(
        out,
        STAGES[1],
        _validate_calibration,
        lambda: _require_zero(
            "calibration",
            lambda: run_calibrated_analysis(project, engine, package_root(), workers=workers),
        ),
        force,
    )
    _run_stage(
        out,
        STAGES[2],
        _validate_paths,
        lambda: run_path_reconstruction(engine, package_root(), workers=workers),
        force,
    )
    _run_stage(
        out,
        STAGES[3],
        _validate_endpoint_confidence,
        lambda: run_endpoint_confidence(engine, package_root()),
        force,
    )
    _run_stage(
        out,
        STAGES[4],
        _validate_mechanism,
        lambda: _atomic(
            engine / "mechanism",
            lambda temporary: run_mechanism_analysis(
                engine,
                package_root(),
                outdir=temporary,
                include_motion=True,
                overwrite=True,
            ),
        ),
        force,
    )
    _run_stage(
        out,
        STAGES[5],
        _validate_non_otp,
        lambda: _atomic(
            engine / "non_otp_structure",
            lambda temporary: run_non_otp_structure(
                engine,
                package_root(),
                outdir=temporary,
                overwrite=True,
            ),
        ),
        force,
    )
    _run_stage(
        out,
        STAGES[6],
        _validate_event_context,
        lambda: _atomic(
            engine / "event_context",
            lambda temporary: _run_cli_style_analysis(
                event_context_main,
                "event_context",
                engine,
                temporary,
                "EVENT_CONTEXT_STATUS.json",
            ),
        ),
        force,
    )
    _run_stage(
        out,
        STAGES[7],
        _validate_shape_macroepisodes,
        lambda: _atomic(
            engine / "shape_macroepisodes",
            lambda temporary: _run_cli_style_analysis(
                shape_macro_main,
                "shape_macroepisodes",
                engine,
                temporary,
                "SHAPE_MACROEPISODE_STATUS.json",
            ),
        ),
        force,
    )
    _run_stage(
        out,
        STAGES[8],
        _validate_gsnmd_phase_audit,
        lambda: _atomic(
            engine / "gsnmd_phase_audit",
            lambda temporary: run_gsnmd_phase_audit(
                engine, package_root(), outdir=temporary, overwrite=True
            ),
        ),
        force,
    )
    _run_stage(
        out,
        STAGES[9],
        _validate_gsnmd_within_cycle_audit,
        lambda: _atomic(
            engine / "gsnmd_within_cycle_audit",
            lambda temporary: run_gsnmd_within_cycle_audit(
                engine, package_root(), outdir=temporary, overwrite=True
            ),
        ),
        force,
    )
    _run_stage(
        out,
        STAGES[10],
        _validate_audit,
        lambda: run_frozen_reference_audit(engine, package_root(), outdir=out / "audit"),
        force,
    )
    _run_stage(
        out,
        STAGES[11],
        _validate_tables,
        lambda: _publish_results_atomic(engine, out / "results"),
        force,
    )
    if make_figures:
        _run_stage(
            out,
            STAGES[12],
            _validate_figures,
            lambda: _publish_figures_atomic(engine, out / "figures"),
            force,
        )
        _run_stage(
            out,
            STAGES[13],
            _validate_paper_package,
            lambda: _publish_paper_atomic(out, out / "paper_package"),
            force,
        )

    return status(out)


def resume(project_root: Path, output: Path, workers: int = 30) -> dict[str, Any]:
    return run(project_root, output, workers=workers, force=False)


def audit(output: Path) -> dict[str, Any]:
    out = Path(output).resolve()
    engine = engine_root(out)
    if not engine.is_dir():
        public = out / "results"
        engine = public if public.is_dir() else out
    return run_frozen_reference_audit(
        engine,
        package_root(),
        outdir=out / "audit",
    )



def _publish_results_atomic(engine: Path, target: Path) -> dict[str, Any]:
    return _atomic_publish_directory(
        target,
        lambda staging: publish_complete_results(engine, staging),
    )


def _publish_figures_atomic(engine: Path, target: Path) -> dict[str, Any]:
    return _atomic_publish_directory(
        target,
        lambda staging: generate_complete_figures(
            engine,
            outdir=staging,
            overwrite=False,
        ),
    )


def _publish_paper_atomic(output: Path, target: Path) -> dict[str, Any]:
    return _atomic_publish_directory(
        target,
        lambda staging: build_paper_package(
            output,
            package_root(),
            destination=staging,
        ),
    )

def publish(output: Path) -> dict[str, Any]:
    """Rebuild only reporting products from an already validated engine."""
    out = Path(output).resolve()
    engine = engine_root(out)
    if not engine.is_dir():
        raise FileNotFoundError(engine)
    audit_result = run_frozen_reference_audit(engine, package_root(), outdir=out / "audit")
    if not audit_result.get("pass", False):
        raise RuntimeError("Frozen scientific-reference audit failed; refusing publication")
    if not _validate_gsnmd_phase_audit(out) or not _validate_gsnmd_within_cycle_audit(out):
        gsnmd_result = gsnmd_audit(out)
        phase_result = gsnmd_result["phase"]
        cycle_result = gsnmd_result["within_cycle"]
    else:
        phase_result = _read_json(engine / "gsnmd_phase_audit" / "GSNMD_PHASE_AUDIT_STATUS.json") or {}
        cycle_result = _read_json(engine / "gsnmd_within_cycle_audit" / "WITHIN_CYCLE_AUDIT_STATUS.json") or {}
        mark_stage(out, "gsnmd_phase_audit", phase_result)
        mark_stage(out, "gsnmd_within_cycle_audit", cycle_result)
    results = _publish_results_atomic(engine, out / "results")
    figs = _publish_figures_atomic(engine, out / "figures")
    paper = _publish_paper_atomic(out, out / "paper_package")
    mark_stage(out, "public_tables", results)
    mark_stage(out, "figures", figs)
    mark_stage(out, "paper_package", paper)
    return {
        "audit_pass": True,
        "gsnmd_phase_audit": phase_result,
        "gsnmd_within_cycle_audit": cycle_result,
        "results": results,
        "figures": figs,
        "paper_package": paper,
    }


def figures(output: Path) -> dict[str, Any]:
    out = Path(output).resolve()
    return _publish_figures_atomic(engine_root(out), out / "figures")


def status(output: Path) -> dict[str, Any]:
    out = Path(output).resolve()
    audit_status = _read_json(out / "audit" / "scientific_reference_audit.json")
    stages = {stage_name: stage_done(out, stage_name) for stage_name in STAGES}
    all_complete = all(stages.values())
    frozen_pass = bool(audit_status and audit_status.get("pass"))
    release_ready = bool(all_complete and frozen_pass and _validate_gsnmd_phase_audit(out) and _validate_gsnmd_within_cycle_audit(out))
    data = {
        "software": "FeC-Path",
        "version": VERSION,
        "output": str(out),
        "stages": stages,
        "all_stages_complete": all_complete,
        "frozen_reference_regression_pass": frozen_pass,
        "gsnmd_phase_audit_pass": _validate_gsnmd_phase_audit(out),
        "gsnmd_within_cycle_audit_pass": _validate_gsnmd_within_cycle_audit(out),
        "release_ready": release_ready,
        "scientific_status": "FINAL_SCIENTIFIC_RELEASE_READY" if release_ready else "PENDING_VALIDATION",
    }
    write_json(out / "STATUS.json", data)
    return data



def pack(
    output: Path,
    archive: Path | None = None,
    full: bool = False,
    profile: str | None = None,
) -> dict[str, str]:
    out = Path(output).resolve()
    selected = profile or ("full" if full else "slim")
    if selected not in {"slim", "paper", "full"}:
        raise ValueError("profile must be one of: slim, paper, full")

    target = (
        Path(archive).resolve()
        if archive is not None
        else out / f"FEC_PATH_{selected.upper()}_{utc_stamp()}.tar.gz"
    )

    if selected == "slim":
        names = ("RUN.json", "STATUS.json", "results", "audit", "figures")
    elif selected == "paper":
        names = ("RUN.json", "STATUS.json", "results", "audit", "figures", "paper_package")
    else:
        names = ("RUN.json", "STATUS.json", "results", "audit", "figures", "paper_package", ".engine")

    with tarfile.open(target, "w:gz") as handle:
        for name in names:
            path = out / name
            if path.exists():
                arcname = "internal_workspace" if name == ".engine" else name
                handle.add(path, arcname=arcname)

    digest = sha256_file(target)
    Path(str(target) + ".sha256.txt").write_text(
        f"{digest}  {target.name}\n",
        encoding="utf-8",
    )
    return {"archive": str(target), "sha256": digest, "profile": selected}
