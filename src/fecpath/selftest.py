from __future__ import annotations

import json
import shutil
import tempfile
from pathlib import Path

import numpy as np

from .science import VERSION
from .core.identity import classify_identity
from .analysis.shape_macroepisodes import shape_map_coordinate, build_other_macroepisodes_for_carbon
from .analysis.gsnmd_phase import scheduler_phase, _interval_context
from .analysis.gsnmd_cycle import _within_cycle_audit_pass
from .core.topology import LABEL_O, LABEL_TP, LABEL_OTHER
from .core.geometry import rank_gap_state, q4_from_vectors
from .audit import run_frozen_reference_audit
from .workflow import _atomic_publish_directory
from .reporting.complete import publish_complete_results
from .reporting.baseline_figures import generate_baseline_figures
from .reporting.paper import build_paper_package


def _forbidden_runtime_tokens() -> tuple[str, ...]:
    old_versions = tuple("v" + n for n in ("180", "220", "230", "250", "252", "253", "255", "257", "258", "260"))
    old_layers = tuple("_r" + n for n in ("2", "3", "4"))
    old_packages = ("fecpath_" + "v2", "fecpath_" + "v27", "bootstrap_" + "raw")
    return old_versions + old_layers + old_packages


def _clean_runtime_gate(root: Path) -> None:
    tokens = _forbidden_runtime_tokens()
    problems: list[str] = []
    runtime = root / "src" / "fecpath"
    for path in runtime.rglob("*"):
        if not path.is_file() or path.suffix == ".pyc" or "__pycache__" in path.parts:
            continue
        rel = str(path.relative_to(root)).lower()
        if any(token in rel for token in tokens):
            problems.append(f"filename:{rel}")
        if path.suffix in {".py", ".json", ".md", ".txt"}:
            text = path.read_text(encoding="utf-8", errors="replace").lower()
            for token in tokens:
                if token in text:
                    problems.append(f"content:{rel}:{token}")
    if problems:
        raise AssertionError(problems[:20])



def _write_reporting_fixture(engine: Path) -> None:
    import pandas as pd
    import json

    def csv(rel: str, rows):
        p = engine / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_csv(p, index=False)

    def text(rel: str, value: str):
        p = engine / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(value, encoding="utf-8")

    # Calibration/reference.
    text("03_reference_calibration/calibration.json", json.dumps({"status": "test"}))
    csv("03_reference_calibration/reference_path_audit.csv", [
        {"file":"o-o.xyz","frame":0,"q4_nearest_six":0.7,"shell_candidate_cn":6},
        {"file":"o-o.xyz","frame":1,"q4_nearest_six":0.6,"shell_candidate_cn":5},
        {"file":"tp-o.xyz","frame":0,"q4_nearest_six":0.4,"shell_candidate_cn":7},
        {"file":"tp-o.xyz","frame":1,"q4_nearest_six":0.7,"shell_candidate_cn":6},
    ])
    text("03_reference_calibration/reference_test.json", json.dumps({"REFERENCE_TEST":"PASS"}))
    csv("03_reference_calibration/standard_structure_audit/standard_structure_calibration_audit.csv",
        [{"family":"theta_Fe3C","pass":True}])
    text("03_reference_calibration/standard_structure_audit/standard_structure_test.json",
         json.dumps({"pass":True}))
    text("02_registration_and_depth/REGISTRATION_POLICY.txt", "test policy\n")

    # Kinetics.
    surfaces = ["Fe100","Fe110","Fe111","Fe211","Fe310"]
    curve = []
    for si, surf in enumerate(surfaces):
        for t in [0.0, 50.0, 100.0]:
            for metric in ["current_penetration_fraction","ever_sustained_penetration_fraction","km_survival","km_cumulative_incidence"]:
                value = min(1.0, 0.1 + 0.05*si + 0.003*t)
                if metric == "km_survival":
                    value = 1.0-value
                curve.append({
                    "surface":surf,"time_ps":t,"threshold_layers":0.5,"metric":metric,
                    "replicate_mean":value,"replicate_ci95_low":max(0,value-0.03),
                    "replicate_ci95_high":min(1,value+0.03),"replicate_sd":0.01,"n_replicates":6
                })
    csv("07_carburization_kinetics/penetration_time_series_by_surface.csv", curve)
    csv("07_carburization_kinetics/kinetics_summary_by_surface.csv", [
        {"surface":surf,"metric":"primary_rmst_ps","replicate_mean":40+si,
         "replicate_median":40+si,"replicate_sd":1.0,
         "bootstrap_ci95_low":38+si,"bootstrap_ci95_high":42+si,"n_replicates":6}
        for si,surf in enumerate(surfaces)
    ])
    csv("07_carburization_kinetics/kinetics_summary_by_replicate.csv",
        [{"surface":"Fe100","replicate":"rep01","primary_rmst_ps":40.0}])
    csv("07_carburization_kinetics/facet_kinetic_ranking.csv",
        [{"surface":s,"primary_rmst_ps":40+i,"descriptive_rank":i+1} for i,s in enumerate(surfaces)])
    csv("07_carburization_kinetics/first_passage_summary_by_replicate.csv",
        [{"surface":"Fe100","replicate":"rep01","threshold_layers":0.5,"rmst_ps":40.0}])
    csv("07_carburization_kinetics/first_passage_summary_by_surface.csv",
        [{"surface":"Fe100","threshold_layers":0.5,"metric":"rmst_ps","replicate_mean":40.0}])
    csv("07_carburization_kinetics/pairwise_facet_tests.csv",
        [{"metric":"primary_rmst_ps","surface_a":"Fe100","surface_b":"Fe110","holm_adjusted_p":0.5}])
    csv("07_carburization_kinetics/threshold_dependent_ranking.csv",
        [{"threshold_layers":th,"surface":s,"mean_rmst_ps":40+i+th,
          "ci95_low":38+i+th,"ci95_high":42+i+th,"descriptive_rank":i+1,
          "interpretation":"test"}
         for th in [0.5,1.0] for i,s in enumerate(surfaces)])
    csv("07_carburization_kinetics/depth_time_histogram_by_surface.csv.gz",
        [{"surface":"Fe100","time_ps":100,"depth_center_layers":0.5,"probability":1.0}])
    csv("07_carburization_kinetics/primary_transport_audit_all_carbons.csv.gz",
        [{"surface":"Fe100","replicate":"rep01","carbon_local_index":0}])
    csv("07_carburization_kinetics/penetration_time_series_by_replicate.csv.gz",
        [{"surface":"Fe100","replicate":"rep01","time_ps":0,"threshold_layers":0.5,
          "current_penetration_fraction":0.1}])

    # Endpoint population.
    ep = []
    for surf in surfaces:
        for t in [0.0,100.0]:
            for metric, val in [
                ("stable_O_fraction_among_subsurface_carbon",0.2),
                ("stable_TP_fraction_among_subsurface_carbon",0.05),
                ("stable_OTHER_fraction_among_subsurface_carbon",0.4),
            ]:
                ep.append({"surface":surf,"time_ps":t,"metric":metric,"replicate_mean":val,
                           "replicate_ci95_low":max(0,val-0.02),"replicate_ci95_high":val+0.02,
                           "n_replicates":6,"subsurface_threshold_layers":0.5})
    csv("04_endpoint_core/endpoint_population_by_surface.csv", ep)

    # Endpoint confidence.
    conf_rows = []
    for ctx in ["O_TO_TP_RECONSTRUCTION","TP_TO_O_RECONSTRUCTION"]:
        for src_tier,dst_tier,status in [
            ("STRONG","STRONG","ENDPOINT_DIRECTION_CONFIRMED"),
            ("MODERATE","STRONG","ENDPOINT_DIRECTION_PROVISIONAL"),
            ("WEAK","MODERATE","ENDPOINT_DIRECTION_PROVISIONAL"),
        ]:
            conf_rows.append({
                "event_id":ctx+src_tier,"surface":"Fe100","replicate":"rep01",
                "event_context_original":ctx,"gateway_family":"CN7_FIRST",
                "direction_status":status,"source_confidence":src_tier,
                "destination_confidence":dst_tier
            })
    csv("14_endpoint_confidence/EVENT_ENDPOINT_CONFIDENCE.csv.gz", conf_rows)
    csv("14_endpoint_confidence/CONFIDENCE_ENDPOINT_CONFIDENCE_SUMMARY.csv",
        [{"event_context_original":"O_TO_TP_RECONSTRUCTION","gateway_family":"CN7_FIRST",
          "source_confidence":"STRONG","destination_confidence":"STRONG",
          "scientific_status_confidence":"x","event_count":1}])

    # Registration sensitivity.
    csv("08_path_statistics/transport_registration_sensitivity_by_surface.csv", [
        {"surface":s,"event_context":"O_TO_O_TRANSPORT",
         "endpoint_fit_ok_fraction_threshold":ff,"endpoint_fit_rms_max_A":rr,
         "replicate_mean_transport_count":1.0,"total_transport_count":6,
         "replicate_mean_subsurface_count":1.0,"total_subsurface_count":6,
         "replicate_support":6}
        for s in surfaces for ff,rr in [(0.7,0.3),(0.8,0.3)]
    ])


def _atomic_publication_regression() -> None:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        target = root / "figures"
        target.mkdir()
        (target / "old.txt").write_text("old", encoding="utf-8")

        def builder(staging: Path):
            (staging / "new.txt").write_text("new", encoding="utf-8")
            return {"ok": True}

        result = _atomic_publish_directory(target, builder)
        assert result["atomic_publish"] is True
        assert result["live_tree_rmtree_used"] is False
        assert (target / "new.txt").read_text(encoding="utf-8") == "new"
        assert not (target / "old.txt").exists()

        previous = Path(result["previous_publication"])
        assert previous.is_dir()
        assert (previous / "old.txt").read_text(encoding="utf-8") == "old"

        # A second publish must also succeed with a non-empty current target.
        result2 = _atomic_publish_directory(
            target,
            lambda staging: (
                (staging / "newer.txt").write_text("newer", encoding="utf-8")
                or {"ok": True}
            ),
        )
        assert (target / "newer.txt").is_file()
        assert Path(result2["previous_publication"]).is_dir()


def _paper_staging_regression(root: Path) -> None:
    import json

    with tempfile.TemporaryDirectory() as td:
        work = Path(td) / "output"
        work.mkdir(parents=True)

        # Minimal already-published trees.
        (work / "results").mkdir()
        (work / "results" / "PUBLICATION_MANIFEST.json").write_text(
            json.dumps({"schema_version": 2, "files": []}),
            encoding="utf-8",
        )
        (work / "figures").mkdir()
        (work / "figures" / "COMPLETE_FIGURE_MANIFEST.json").write_text(
            json.dumps({"schema_version": 2, "files": []}),
            encoding="utf-8",
        )
        (work / "audit").mkdir()
        (work / "audit" / "scientific_reference_audit.json").write_text(
            json.dumps({"pass": True}),
            encoding="utf-8",
        )

        # 1) The paper builder must accept a pre-created EMPTY staging directory.
        staging = work / ".paper_package.staging_unit"
        staging.mkdir()
        result = build_paper_package(work, root, destination=staging)
        assert result["file_count"] >= 1
        assert (staging / "PAPER_PACKAGE_MANIFEST.json").is_file()

        # Remove only this isolated unit-test staging tree.
        shutil.rmtree(staging)

        # 2) Atomic paper publication must work twice in succession.
        from .workflow import _publish_paper_atomic

        first = _publish_paper_atomic(work, work / "paper_package")
        assert first["atomic_publish"] is True
        assert (work / "paper_package" / "PAPER_PACKAGE_MANIFEST.json").is_file()

        second = _publish_paper_atomic(work, work / "paper_package")
        assert second["atomic_publish"] is True
        assert second["previous_publication"] is not None
        assert Path(second["previous_publication"]).is_dir()
        assert (work / "paper_package" / "PAPER_PACKAGE_MANIFEST.json").is_file()

def run_self_test() -> int:
    # Identity semantics, including conservative handling of missing nearest-7 context.
    core = (1, 2, 3, 4, 5, 6)
    context = (1, 2, 3, 4, 5, 6, 7)
    assert classify_identity(core, core, context)["identity_family"] == "SAME_CORE_REORIENTATION"
    assert classify_identity((1, 2, 3, 4, 5, 7), core, context)["identity_family"] == "FE_EXCHANGE"
    assert classify_identity((1, 2, 3, 4, 5, 6, 7), core, context)["identity_family"] == "PREEXISTING_SOURCE_TOP7_NEIGHBOR"
    assert classify_identity((1, 2, 3, 4, 5, 6, 8), core, context)["identity_family"] == "FE_ADDITION"
    assert classify_identity((1, 2, 3, 4, 5, 6, 8), core, ())["identity_family"] == "COMPLEX_IDENTITY"
    print("identity semantics      PASS")

    # Shape-map endpoints and macroepisode bridge semantics.
    D = 0.25
    lam, h = shape_map_coordinate(np.array([0.0, D]), np.array([D, 0.0]), D)
    assert np.allclose(lam, [0.0, 1.0]) and np.allclose(h, [0.0, 0.0])
    a = np.array([LABEL_O, LABEL_O, 0, LABEL_OTHER, LABEL_OTHER, 0, 0, LABEL_OTHER, 0, LABEL_TP, LABEL_TP], dtype=np.int8)
    assert len(build_other_macroepisodes_for_carbon(a, 0.01, 0.01)) == 2
    assert len(build_other_macroepisodes_for_carbon(a, 0.01, 0.02)) == 1
    print("shape/macroepisodes     PASS")

    # GS-NMD scheduler semantics from the user-confirmed 6 ps cycle:
    # 0-1 ps compression, 1-2 ps release, then 2-6 ps RMSD-MTD.
    policy = {"cycle_ps": 6.0, "nmd_window_ps": 2.0, "compression_window_ps": 1.0, "cycle_offset_ps": 0.0}
    t = np.array([0.0, 0.5, 1.0, 1.5, 2.0, 2.0005, 5.9, 6.0, 6.1])
    ph, cid, within = scheduler_phase(t, policy)
    assert ph.tolist() == [
        "NMD_COMPRESSION", "NMD_COMPRESSION", "NMD_RELEASE", "NMD_RELEASE",
        "NMD_RELEASE", "RMSD_MTD_ACTIVE", "RMSD_MTD_ACTIVE",
        "NMD_COMPRESSION", "NMD_COMPRESSION",
    ]
    ctx = _interval_context(ph, cid, t, 6, 8)
    assert ctx["phase_class"] == "RMSD_INITIATED_RELAXATION_PERSISTENT"
    assert ctx["persists_rmsd_to_relaxation"] is True
    print("GS-NMD phase policy     PASS")

    # Regression test for the GS-NMD within-cycle audit gate.
    cycle_invariants = {
        "cases_30": True,
        "phase_audit_pass": True,
        "eligible_clear_otp_reconstructed": True,
        "otp_gateway_parse_failures_zero": True,
        "no_mechanism_recomputation": True,
        "raw_md_rerun": False,
    }
    assert _within_cycle_audit_pass(cycle_invariants) is True
    bad = dict(cycle_invariants)
    bad["raw_md_rerun"] = True
    assert _within_cycle_audit_pass(bad) is False
    bad = dict(cycle_invariants)
    bad["eligible_clear_otp_reconstructed"] = False
    assert _within_cycle_audit_pass(bad) is False
    print("GS-NMD cycle release    PASS")

    # Deterministic low-level numerical smoke checks.
    rng = np.random.default_rng(20260911)
    vectors = rng.normal(size=(64, 6, 3))
    q4 = q4_from_vectors(vectors)
    assert q4.shape == (64,) and np.all(np.isfinite(q4))
    distances = np.sort(rng.uniform(1.7, 4.0, size=(64, 8)), axis=1)
    shell, dominance, gaps = rank_gap_state(distances, 0.01, 0.0)
    assert shell.shape == (64,) and dominance.shape == (64,) and gaps.shape == (64, 3)
    assert set(np.unique(shell)).issubset({0, 5, 6, 7})
    print("numerical core smoke    PASS")

    # Frozen production-summary regression.
    root = Path(__file__).resolve().parents[2]
    fixture = root / "tests" / "data" / "frozen_engine"
    with tempfile.TemporaryDirectory() as td:
        engine = Path(td) / "engine"
        shutil.copytree(fixture, engine)
        result = run_frozen_reference_audit(engine, root, outdir=Path(td) / "audit")
        assert result["pass"], [item for item in result["checks"] if not item["pass"]]
    print("frozen reference        PASS")

    # Complete-reporting smoke: add minimal validated baseline products to the
    # frozen mechanism fixture and ensure the expanded publisher/figures work.
    with tempfile.TemporaryDirectory() as td:
        engine = Path(td) / "engine"
        shutil.copytree(fixture, engine)
        _write_reporting_fixture(engine)
        public = Path(td) / "results"
        pub = publish_complete_results(engine, public)
        assert pub["schema_version"] == 3
        assert (public / "kinetics" / "kinetics_summary_by_surface.csv").is_file()
        figs = generate_baseline_figures(engine, Path(td) / "baseline_figures")
        assert figs["figure_file_count"] == 6
    print("complete reporting      PASS")
    _atomic_publication_regression()
    print("atomic publication      PASS")
    _paper_staging_regression(root)
    print("paper staging publish   PASS")

    _clean_runtime_gate(root)
    print("clean runtime source    PASS")
    print(f"FeC-Path {VERSION} self-test PASS")
    return 0
