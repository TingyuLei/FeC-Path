from __future__ import annotations

import csv
import json
import shutil
from pathlib import Path
from typing import Any, Iterable

from ..provenance import sha256_file, write_json


def _first_existing(engine: Path, candidates: Iterable[str]) -> Path | None:
    for rel in candidates:
        p = engine / rel
        if p.is_file():
            return p
    return None


def _copy(
    engine: Path,
    public: Path,
    sources: str | tuple[str, ...],
    target_rel: str,
    role: str,
    interpretation_status: str,
    manifest: list[dict[str, Any]],
    *,
    required: bool = True,
) -> None:
    candidates = (sources,) if isinstance(sources, str) else tuple(sources)
    source = _first_existing(engine, candidates)
    if source is None:
        if required:
            raise FileNotFoundError(
                "Required publication source missing: " + " | ".join(candidates)
            )
        return
    target = public / target_rel
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, target)
    manifest.append(
        {
            "file": target_rel,
            "role": role,
            "interpretation_status": interpretation_status,
            "source_engine_file": str(source.relative_to(engine)),
            "source_sha256": sha256_file(source),
            "published_sha256": sha256_file(target),
            "size_bytes": int(target.stat().st_size),
        }
    )


def _write_text(
    public: Path,
    target_rel: str,
    text: str,
    role: str,
    interpretation_status: str,
    manifest: list[dict[str, Any]],
) -> None:
    target = public / target_rel
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text.rstrip() + "\n", encoding="utf-8")
    manifest.append(
        {
            "file": target_rel,
            "role": role,
            "interpretation_status": interpretation_status,
            "source_engine_file": None,
            "source_sha256": None,
            "published_sha256": sha256_file(target),
            "size_bytes": int(target.stat().st_size),
        }
    )


def _large_data_index(engine: Path, public: Path) -> dict[str, Any]:
    rows: list[dict[str, Any]] = []
    important_roots = [
        "01_fresh_descriptors",
        "02_registration_and_depth",
        "04_endpoint_core",
        "05_direct_endpoint_graph",
        "mechanism",
        "event_context",
        "shape_macroepisodes",
        "gsnmd_phase_audit",
        "gsnmd_within_cycle_audit",
    ]
    published_names = set()
    manifest_path = public / "PUBLICATION_MANIFEST.json"
    if manifest_path.is_file():
        payload = json.loads(manifest_path.read_text(encoding="utf-8"))
        published_names = {
            str(row.get("source_engine_file"))
            for row in payload.get("files", [])
            if row.get("source_engine_file")
        }

    for relroot in important_roots:
        root = engine / relroot
        if not root.exists():
            continue
        for p in sorted(root.rglob("*")):
            if not p.is_file():
                continue
            rel = str(p.relative_to(engine))
            if rel in published_names:
                continue
            size = int(p.stat().st_size)
            # Only index material that is large or a binary/reproducibility product.
            if size < 1_000_000 and p.suffix.lower() not in {".h5", ".npz"}:
                continue
            rows.append(
                {
                    "engine_file": rel,
                    "size_bytes": size,
                    "sha256": sha256_file(p) if size <= 32 * 1024 * 1024 else "",
                    "hash_policy": (
                        "sha256_at_publish"
                        if size <= 32 * 1024 * 1024
                        else "not_rehashed_at_publish_large_engine_resident_file"
                    ),
                    "publication_policy": "engine_resident_reproducibility_data_not_duplicated",
                }
            )

    target = public / "LARGE_DATA_INDEX.csv"
    with target.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "engine_file",
                "size_bytes",
                "sha256",
                "hash_policy",
                "publication_policy",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)
    return {
        "file": target.name,
        "rows": len(rows),
        "sha256": sha256_file(target),
    }


def publish_complete_results(engine_root: Path, public_root: Path) -> dict[str, Any]:
    engine = Path(engine_root).resolve()
    public = Path(public_root).resolve()

    if public.exists():
        shutil.rmtree(public)
    public.mkdir(parents=True, exist_ok=True)

    files: list[dict[str, Any]] = []

    _write_text(
        public,
        "PUBLICATION_TERMINOLOGY.md",
        """# Publication terminology

The frozen computational labels are retained inside the engine and raw audit tables for regression compatibility only: internal `OTHER` maps to **Non-O/TP type**, and internal `UNRESOLVED` maps to **Other**.

Manuscript-facing text and figures use **Non-O/TP type** as the resolved intermediate class. Its major descriptive subsets are **Distorted TP-like**, **O-TP intermediate**, and **Other non-ideal**. These are resolved local Fe-C coordination environments that do not satisfy the positive O or TP template criteria; they are not declared as a new crystallographic site, a single metastable state, or a transition state.

`Other` is the geometric-screening exclusion class and must not be merged with the resolved `Non-O/TP type` class. The `Other non-ideal` subtype is inside `Non-O/TP type` and is distinct from the class `Other`.
""",
        "paper-facing terminology mapping without changing frozen computational labels",
        "PUBLICATION_NOMENCLATURE_ONLY",
        files,
    )

    # ------------------------------------------------------------------
    # Independent validated baseline layers that remain scientifically valid.
    # ------------------------------------------------------------------
    baseline = "CURRENT_INDEPENDENT_BASELINE_LAYER"

    for src, dst, role in [
        ("03_reference_calibration/calibration.json",
         "calibration/calibration.json",
         "calibrated O/TP structural thresholds and template spectra"),
        ("03_reference_calibration/reference_path_audit.csv",
         "calibration/reference_path_audit.csv",
         "reference O-to-O and TP-to-O structural-path audit"),
        ("03_reference_calibration/reference_test.json",
         "calibration/reference_test.json",
         "reference-path positive-control test"),
        ("03_reference_calibration/standard_structure_audit/standard_structure_calibration_audit.csv",
         "calibration/standard_structure_calibration_audit.csv",
         "standard Fe-C structure calibration audit"),
        ("03_reference_calibration/standard_structure_audit/standard_structure_test.json",
         "calibration/standard_structure_test.json",
         "standard Fe-C structure test"),
    ]:
        _copy(engine, public, src, dst, role, baseline, files)

    _copy(
        engine,
        public,
        "01_fresh_descriptors/fresh_descriptor_validation.csv",
        "provenance/fresh_descriptor_validation.csv",
        "fresh raw-trajectory descriptor validation",
        baseline,
        files,
        required=False,
    )
    _copy(
        engine,
        public,
        "02_registration_and_depth/REGISTRATION_POLICY.txt",
        "registration_depth/REGISTRATION_POLICY.txt",
        "registered-coordinate policy",
        baseline,
        files,
    )

    kinetics_files = [
        "kinetics_summary_by_replicate.csv",
        "kinetics_summary_by_surface.csv",
        "facet_kinetic_ranking.csv",
        "first_passage_summary_by_replicate.csv",
        "first_passage_summary_by_surface.csv",
        "pairwise_facet_tests.csv",
        "threshold_dependent_ranking.csv",
        "penetration_time_series_by_surface.csv",
        "penetration_time_series_by_replicate.csv.gz",
        "depth_time_histogram_by_surface.csv.gz",
        "primary_transport_audit_all_carbons.csv.gz",
    ]
    for name in kinetics_files:
        _copy(
            engine,
            public,
            f"07_carburization_kinetics/{name}",
            f"kinetics/{name}",
            "facet-dependent carburization kinetics",
            baseline,
            files,
        )

    endpoint_population_files = [
        "endpoint_population_by_surface.csv",
        "endpoint_population_by_replicate.csv.gz",
        "endpoint_population_manifest.csv",
    ]
    for name in endpoint_population_files:
        _copy(
            engine,
            public,
            (
                f"04_endpoint_core/{name}",
                f"08_statistics/{name}",
            ),
            f"endpoints/{name}",
            "stable O/TP/resolved-non-O/TP endpoint population",
            baseline,
            files,
            required=(name == "endpoint_population_by_surface.csv"),
        )

    confidence_files = [
        "CONFIDENCE_ENDPOINT_CONFIDENCE_SUMMARY.csv",
        "CONFIDENCE_CONTEXT_GATEWAY_CONFIDENCE_COUNTS.csv",
        "CONFIDENCE_REPRESENTATIVE_ENDPOINT_CONFIDENCE.csv",
        "EVENT_ENDPOINT_CONFIDENCE.csv.gz",
        "CONFIDENCE_MANIFEST.json",
        "CONFIDENCE_STATUS.txt",
        "CONFIDENCE_ACCEPTANCE_REPORT.md",
    ]
    for name in confidence_files:
        _copy(
            engine,
            public,
            f"14_endpoint_confidence/{name}",
            f"endpoints/confidence/{name}",
            "independent full-run endpoint-confidence quality layer",
            baseline,
            files,
            required=name in {
                "CONFIDENCE_ENDPOINT_CONFIDENCE_SUMMARY.csv",
                "EVENT_ENDPOINT_CONFIDENCE.csv.gz",
            },
        )

    # Registration / depth / event-detection robustness that does not define
    # the final mechanism taxonomy.
    for name in [
        "transport_detection_funnel_by_replicate.csv",
        "transport_detection_funnel_by_surface.csv",
        "transport_registration_sensitivity_by_replicate.csv",
        "transport_registration_sensitivity_by_surface.csv",
        "event_count_preservation_audit.csv",
    ]:
        _copy(
            engine,
            public,
            (
                f"08_path_statistics/{name}",
                f"06_path_reconstruction/{name}",
            ),
            f"robustness/{name}",
            "transport-detection or registration robustness diagnostic",
            baseline,
            files,
            required=False,
        )

    # ------------------------------------------------------------------
    # Current frozen mechanism / structural interpretation.
    # ------------------------------------------------------------------
    current = "CURRENT_FROZEN_MECHANISM_LAYER"

    mechanism_files = [
        "CASE_MANIFEST.csv",
        "STABLE_STATE_TRANSITION_SUMMARY.csv",
        "STABLE_STATE_TRANSITION_BY_SURFACE.csv",
        "STABLE_PAIR_MECHANISM_CROSS_TABLE.csv",
        "STABLE_PAIR_MECHANISM_BY_SURFACE.csv",
        "SAME_SIX_FE_EVENT_SUMMARY.csv",
        "SHELL_PHYSICALITY_GLOBAL.csv",
        "SHELL_PHYSICALITY_BY_SURFACE.csv",
        "SHELL_PHYSICALITY_BY_CASE.csv",
        "STABLE_STATE_OCCUPANCY_GLOBAL.csv",
        "FRAME_CLASS_BY_CN_GLOBAL.csv",
        "FRAME_STATE_CN_RUN_LIFETIME_GLOBAL.csv",
        "SIGNIFICANT_MOTION_SUMMARY.csv",
        "SIGNIFICANT_MOTION_BY_SURFACE.csv",
        "MOTION_ANCHOR_PAIR_SUMMARY.csv",
        "WHOLE_MIGRATION_COVERAGE.csv",
        "UNRESOLVED_REASON.csv",
        "OTHER_REASON_SUMMARY.csv",
        "STABLE_PAIR_EVENT_FUNNEL.csv",
        "STABLE_PAIR_ENDPOINT_CONFIDENCE_MECHANISM.csv",
        "LEGACY_MECHANISM_CROSS_TABLE.csv",
        "LEGACY_MECHANISM_BY_SURFACE.csv",
        "LEGACY_CONFIDENCE_EVENT_RECLASSIFICATION_MECHANISM.csv.gz",
        "MECHANISM_METHOD_DEFINITIONS.json",
        "MECHANISM_STATUS.json",
    ]
    for name in mechanism_files:
        _copy(
            engine,
            public,
            f"mechanism/{name}",
            f"mechanism/{'NON_OTP_REASON_SUMMARY.csv' if name == 'OTHER_REASON_SUMMARY.csv' else name}",
            "current geometry/identity/motion mechanism analysis",
            current,
            files,
            required=name in {
                "STABLE_STATE_TRANSITION_SUMMARY.csv",
                "STABLE_PAIR_MECHANISM_CROSS_TABLE.csv",
                "SHELL_PHYSICALITY_GLOBAL.csv",
                "WHOLE_MIGRATION_COVERAGE.csv",
                "MECHANISM_STATUS.json",
            },
        )

    non_otp_files = [
        "NON_OTP_CASE_INTEGRITY.csv",
        "NON_OTP_DESCRIPTOR_BY_CASE_REASON_CN.csv",
        "NON_OTP_REASON_BY_SURFACE.csv",
        "NON_OTP_SHELL_BY_SURFACE.csv",
        "NON_OTP_TRANSITION_CONTEXT.csv",
        "NON_OTP_STATUS.json",
    ]
    for name in non_otp_files:
        _copy(
            engine,
            public,
            f"non_otp_structure/{name}",
            f"non_otp_structure/{name}",
            "resolved non-O/TP Fe-C coordination-environment analysis",
            current,
            files,
            required=name in {"NON_OTP_TRANSITION_CONTEXT.csv", "NON_OTP_STATUS.json"},
        )

    event_context_files = [
        "EVENT_CONTEXT_CASE_INTEGRITY.csv",
        "OTHER_CN_ORDERING_SUMMARY.csv",
        "OTHER_EVENT_CONDITIONED_BY_SURFACE.csv",
        "OTHER_MOTION_COVERAGE_SUMMARY.csv",
        "OTHER_MOTION_REASON_BY_COVERAGE.csv",
        "OTHER_RESIDENCE_LIFETIME_SUMMARY.csv",
        "OTHER_SEQUENCE_MECHANISM_SUMMARY.csv",
        "OTHER_SEQUENCE_SUMMARY.csv",
        "EVENT_CONTEXT_STATUS.json",
    ]
    for name in event_context_files:
        _copy(
            engine,
            public,
            f"event_context/{name}",
            f"non_o_tp_context/{name.replace('OTHER', 'NON_OTP')}",
            "event-conditioned resolved non-O/TP analysis",
            current,
            files,
            required=name in {
                "OTHER_MOTION_COVERAGE_SUMMARY.csv",
                "OTHER_SEQUENCE_SUMMARY.csv",
                "EVENT_CONTEXT_STATUS.json",
            },
        )

    shape_files = [
        "SHAPE_MAP_GLOBAL_AND_SURFACE.csv",
        "SHAPE_MAP_SUMMARY_BY_CASE.csv",
        "MACROEPISODE_COUNT_BY_CASE.csv",
        "MOTION_MACROEPISODE_OVERLAP_BY_CASE.csv",
        "MOTION_MACROEPISODE_OVERLAP_GLOBAL.csv",
        "OT_SEQUENCE_FOCUS_GLOBAL.csv",
        "SHAPE_MACROEPISODE_CASE_INTEGRITY.csv",
        "OT_ANCHORED_OTHER_MACROEPISODES.csv.gz",
        "SHAPE_MACROEPISODE_STATUS.json",
    ]
    for name in shape_files:
        _copy(
            engine,
            public,
            f"shape_macroepisodes/{name}",
            f"shape_macroepisodes/{name.replace('OTHER', 'NON_OTP')}",
            "O-TP template-space and non-O/TP macroepisode analysis",
            current,
            files,
            required=name in {
                "SHAPE_MAP_GLOBAL_AND_SURFACE.csv",
                "OT_SEQUENCE_FOCUS_GLOBAL.csv",
                "SHAPE_MACROEPISODE_STATUS.json",
            },
        )

    # ------------------------------------------------------------------
    # GS-NMD scheduler / effective-relaxation context. This is a new
    # validation layer; it does not recompute the frozen mechanism taxonomy.
    # ------------------------------------------------------------------
    phase_status = engine / "gsnmd_phase_audit" / "GSNMD_PHASE_AUDIT_STATUS.json"
    if phase_status.is_file():
        for name in [
            "GSNMD_PHASE_POLICY.json",
            "GSNMD_PHASE_CASE_AUDIT.csv",
            "NON_OTP_RELAXATION_SUMMARY.csv",
            "CN7_RELAXATION_SUMMARY.csv",
            "EVENT_GSNMD_PHASE_SUMMARY.csv",
            "MOTION_GSNMD_PHASE_SUMMARY.csv",
            "GSNMD_PHASE_AUDIT_STATUS.json",
            "GSNMD_PRODUCTION_PROTOCOL_PROVENANCE.json",
        ]:
            _copy(
                engine, public, f"gsnmd_phase_audit/{name}", f"gsnmd_phase_audit/{name}",
                "GS-NMD scheduler-phase and post-acceleration relaxation-persistence audit",
                "CURRENT_VALIDATION_LAYER_NO_MECHANISM_RECOMPUTATION", files, required=True,
            )
        for name in [
            "NON_OTP_RELAXATION_PERSISTENCE.csv.gz",
            "CN7_RELAXATION_PERSISTENCE.csv.gz",
            "EVENT_GSNMD_PHASE_CONTEXT.csv.gz",
            "MOTION_GSNMD_PHASE_CONTEXT.csv.gz",
        ]:
            _copy(
                engine, public, f"gsnmd_phase_audit/{name}", f"gsnmd_phase_audit/{name}",
                "event/run-level GS-NMD phase context",
                "CURRENT_VALIDATION_LAYER_LARGE_DETAIL", files, required=False,
            )

    # ------------------------------------------------------------------
    # GS-NMD 6-ps within-cycle onset-rate audit.
    # ------------------------------------------------------------------
    cycle_status = engine / "gsnmd_within_cycle_audit" / "WITHIN_CYCLE_AUDIT_STATUS.json"
    if cycle_status.is_file():
        for name in [
            "WITHIN_CYCLE_AUDIT_STATUS.json",
            "WITHIN_CYCLE_PHASE_RATE_SUMMARY.csv",
            "WITHIN_CYCLE_WINDOW_RATE_SUMMARY.csv",
            "WITHIN_CYCLE_ONSET_HISTOGRAM_0p25ps.csv",
            "OTP_GATEWAY_PHASE_RATE_SUMMARY.csv",
            "OTP_GATEWAY_WITHIN_CYCLE_ONSETS.csv.gz",
            "OTP_GATEWAY_ONSET_PARSE_FAILURES.csv",
        ]:
            _copy(
                engine, public, f"gsnmd_within_cycle_audit/{name}", f"gsnmd_within_cycle_audit/{name}",
                "GS-NMD within-cycle onset-rate audit normalized by subsurface-carbon protocol-time exposure",
                "CURRENT_VALIDATION_LAYER_NO_MECHANISM_RECOMPUTATION", files, required=True,
            )

    _write_text(
        public,
        "PROVENANCE_POLICY.md",
        """Historical path-family diagnostics remain only in the internal `.engine/` workspace for audit continuity and are not promoted into the clean publication tree. The current mechanism interpretation is geometry/identity/motion decoupled and is reported under `results/mechanism/`.
""",
        "publication provenance policy",
        "CURRENT_POLICY",
        files,
    )

    manifest = {
        "schema_version": 3,
        "policy": (
            "Complete public reporting: validated baseline layers, current frozen mechanism, "
            "GS-NMD phase/persistence and within-cycle onset audits. Historical gateway-family "
            "diagnostics remain engine-resident and are not promoted into the clean public tree."
        ),
        "files": files,
    }
    write_json(public / "PUBLICATION_MANIFEST.json", manifest)

    large = _large_data_index(engine, public)
    return {
        "schema_version": 3,
        "published_file_count": len(files),
        "publication_manifest": str(public / "PUBLICATION_MANIFEST.json"),
        "large_data_index": large,
        "result_dir": str(public),
    }
