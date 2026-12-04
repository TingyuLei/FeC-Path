from __future__ import annotations

import shutil
from pathlib import Path
from typing import Any

from ..provenance import sha256_file, write_json


def _copytree_if_present(source: Path, target: Path) -> None:
    if source.is_dir():
        shutil.copytree(source, target, dirs_exist_ok=True)


def _copy_filtered_files(source_root: Path, destination_root: Path, keep) -> None:
    if not source_root.is_dir():
        return
    for p in sorted(source_root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(source_root)
        if keep(p, rel):
            target = destination_root / rel
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(p, target)


def build_paper_package(
    output_root: Path,
    package_root: Path,
    destination: Path | None = None,
) -> dict[str, Any]:
    output = Path(output_root).resolve()
    package = Path(package_root).resolve()
    root = Path(destination).resolve() if destination is not None else output / "paper_package"
    if root.exists():
        if not root.is_dir():
            raise NotADirectoryError(root)
        if any(root.iterdir()):
            raise FileExistsError(
                f"Paper-package staging directory must be empty when pre-created by the atomic publisher: {root}"
            )
    else:
        root.mkdir(parents=True, exist_ok=False)

    for rel in ("figures", "source_data", "tables", "methods", "captions", "manifests", "provenance", "plotting_scripts"):
        (root / rel).mkdir(parents=True, exist_ok=True)

    _copytree_if_present(output / "results", root / "tables" / "published_results")

    def figure_keep(p: Path, rel: Path) -> bool:
        parts = set(rel.parts)
        if p.suffix.lower() == ".png":
            return True
        if p.name in {
            "CAPTIONS.md",
            "FIGURE_INDEX.csv",
            "FIGURE_SPECS.json",
            "COMPLETE_FIGURE_MANIFEST.json",
            "BASELINE_FIGURE_MANIFEST.json",
            "FIGURE_MANIFEST.json",
        }:
            return True
        if "figure_manifests" in parts:
            return True
        return False

    _copy_filtered_files(output / "figures", root / "figures", figure_keep)

    for sub in ("main", "diagnostic_baseline", "diagnostic_mechanism"):
        source = output / "figures" / sub / "source_tables"
        if source.is_dir():
            _copytree_if_present(source, root / "source_data" / sub)

    for script_name in ("replot_from_source_data.py", "replot_main_from_source_data.py"):
        plot_script = output / "figures" / "plotting_scripts" / script_name
        if plot_script.is_file():
            shutil.copy2(plot_script, root / "plotting_scripts" / script_name)

    captions = output / "figures" / "CAPTIONS.md"
    if captions.is_file():
        shutil.copy2(captions, root / "captions" / "ALL_FIGURE_CAPTIONS.md")
    for p in [
        output / "results" / "PUBLICATION_MANIFEST.json",
        output / "figures" / "COMPLETE_FIGURE_MANIFEST.json",
        output / "audit" / "scientific_reference_audit.json",
    ]:
        if p.is_file():
            shutil.copy2(p, root / "manifests" / p.name)

    contract = package / "docs" / "SCIENTIFIC_CONTRACT_CN.md"
    if contract.is_file():
        shutil.copy2(contract, root / "methods" / "Scientific_contract_CN.md")
    for src_name, dst_name in [
        ("PUBLICATION_TERMINOLOGY_CN.md", "Publication_terminology_CN.md"),
        ("GSNMD_PHASE_AUDIT_CN.md", "GSNMD_phase_audit_CN.md"),
    ]:
        src = package / "docs" / src_name
        if src.is_file():
            shutil.copy2(src, root / "methods" / dst_name)

    methods = {
        "Methods_kinetics.md": """# Carburization kinetics

Facet-dependent carburization kinetics are calculated independently of the mechanism classification. Public outputs include first-passage summaries, RMST, penetration time series, depth distributions, pairwise facet tests, and depth-threshold sensitivity. Protocol time is the biased GS-NMD protocol time and is not interpreted as experimental real time.
""",
        "Methods_endpoints.md": """# Endpoint structural classification and confidence

O, TP, resolved non-O/TP Fe-C coordination environments (internal frozen label OTHER), and unresolved frame/stable-state labels are defined by the calibrated local six-Fe structural layer. Endpoint confidence is a separate full-run quality layer (STRONG / MODERATE / WEAK) and does not define shell CN or Fe identity.
""",
        "Methods_mechanism.md": """# Mechanism layers

Local CFe6 geometry, rank-gap shell CN, Fe identity relative to the source six-Fe core, carbon motion/event existence, endpoint confidence, and shell physicality remain independent. Same-six CN6 is permitted. CN7 is not equivalent to new Fe addition. Source-nearest7 context is an identity context, not chemical coordination.
""",
        "Methods_non_otp_and_shape.md": """# Resolved Non-O/TP type configurations and O-TP shape map

The frozen computational labels are retained only for regression/provenance: internal `OTHER` maps to **Non-O/TP type**, and internal `UNRESOLVED` maps to **Other**. `Other` is the geometric-screening exclusion class; it is not the `Other non-ideal` subtype within `Non-O/TP type`. The descriptive subtypes of `Non-O/TP type` are **Distorted TP-like**, **O-TP intermediate**, and **Other non-ideal**. These are descriptive local Fe-C coordination environments rather than newly declared lattice sites. lambda_OTP is a project-specific coordinate in the calibrated O/TP template space; it is not a SHAPE/CShM value and not a Bailar twist angle.
""",
        "Methods_gsnmd_phase.md": """# GS-NMD scheduler context and effective relaxation

The user-confirmed production scheduler is a 6 ps cycle with a 2 ps NMD interval followed by a 4 ps RMSD-MTD interval. In the supplied implementation, the NMD interval contains an approximately 1 ps compressed-boundary branch followed by an approximately 1 ps released-boundary branch. For carbon already captured below the surface and no longer interacting with the pulse boundary, the NMD interval is interpreted as an effective post-acceleration relaxation window. The phase audit adds temporal context only and does not recompute geometry, shell CN, Fe identity, or event existence. RMSD-only observations are not automatically labeled unphysical; persistence into the subsequent relaxation window is treated as stronger evidence of structural persistence.
""",
        "Methods_reporting.md": """# Reporting and provenance

The public results tree contains validated baseline layers, the current frozen mechanism layer, and the GS-NMD temporal validation layers. Historical path-gateway diagnostics remain only in the internal engine workspace and are not promoted into the clean publication tree. Large per-frame/per-event binary products remain in the internal engine workspace and are indexed rather than duplicated into the paper package.

Figure publication is PNG-only in this package. Replotting is supported through exported source-data CSV files, per-figure JSON manifests, and a reusable replot script.
""",
    }
    for name, text in methods.items():
        (root / "methods" / name).write_text(text.rstrip() + "\n", encoding="utf-8")

    (root / "methods" / "External_DFT_figure_note.md").write_text(
        "# External DFT/electronic figure\n\nThe trajectory-to-figure workflow generates Main Figures 1-6. The manuscript DFT/electronic figure is independent of the GS-NMD trajectory pipeline and must be assembled from the separately validated DFT energy/charge/COHP source data. FeC-Path does not fabricate or infer those external data.\n",
        encoding="utf-8",
    )

    media_status = {
        "representative_snapshots": (
            "historical baseline snapshot selection remains in the engine workspace; not automatically promoted as final-mechanism exemplars"
        ),
        "continuous_movies": (
            "not rebuilt under the final taxonomy; historical movie selection depended on superseded gateway labels"
        ),
        "policy": (
            "Media must be re-selected from the frozen final mechanism before being used as mechanistic evidence in the manuscript."
        ),
    }
    write_json(root / "provenance" / "MEDIA_STATUS.json", media_status)

    readme = """# FeC-Path complete paper-analysis package

This package combines:

- validated facet-dependent carburization kinetics;
- calibration and registration/depth robustness;
- stable endpoint populations and endpoint-confidence quality;
- current frozen geometry/identity/motion mechanism analysis;
- non-O/TP Fe-C coordination-environment analysis (internal frozen label OTHER);
- O-TP shape-map and non-O/TP macroepisode analysis;
- GS-NMD scheduler-phase, relaxation-persistence, and 6-ps within-cycle onset-rate audits;
- main paper figures plus baseline/mechanism diagnostic figure source data;
- replotting support from exported source-data tables;
- frozen scientific-reference audit.

Historical gateway-family diagnostics remain only in the internal engine workspace and are not promoted into this clean paper package.

The internal engine workspace is intentionally not duplicated here.
Figures are distributed as PNG only; every generated figure is accompanied by source-data tables and manifests.
"""
    (root / "README.md").write_text(readme, encoding="utf-8")

    files = []
    for p in sorted(root.rglob("*")):
        if p.is_file() and p.name != "PAPER_PACKAGE_MANIFEST.json":
            files.append(
                {
                    "file": str(p.relative_to(root)),
                    "sha256": sha256_file(p),
                    "size_bytes": int(p.stat().st_size),
                }
            )
    write_json(
        root / "PAPER_PACKAGE_MANIFEST.json",
        {
            "schema_version": 3,
            "file_count": len(files),
            "files": files,
        },
    )
    return {
        "paper_package": str(root),
        "file_count": len(files),
    }
