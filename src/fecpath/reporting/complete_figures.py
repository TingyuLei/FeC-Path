from __future__ import annotations

import json
import shutil
from pathlib import Path
from typing import Any

import pandas as pd

from ..provenance import sha256_file, write_json
from .figures import generate_final_figures
from .baseline_figures import generate_baseline_figures
from .main_figures import generate_main_figures


def generate_complete_figures(
    engine_root: Path,
    outdir: Path,
    overwrite: bool = True,
) -> dict[str, Any]:
    engine = Path(engine_root).resolve()
    root = Path(outdir).resolve()
    if root.exists() and overwrite:
        shutil.rmtree(root)
    root.mkdir(parents=True, exist_ok=True)

    main = generate_main_figures(engine, root / "main")
    baseline = generate_baseline_figures(engine, root / "diagnostic_baseline")
    mechanism = generate_final_figures(engine, outdir=root / "diagnostic_mechanism", overwrite=True)

    caption_parts = []
    all_specs: list[dict[str, Any]] = []
    for sub in ("main", "diagnostic_baseline", "diagnostic_mechanism"):
        p = root / sub / "CAPTIONS.md"
        if p.is_file():
            caption_parts.append(f"# {sub.capitalize()} figures\n\n" + p.read_text(encoding="utf-8"))
        spec = root / sub / "FIGURE_SPECS.json"
        if spec.is_file():
            payload = json.loads(spec.read_text(encoding="utf-8"))
            all_specs.extend(payload.get("figures", []))
    (root / "CAPTIONS.md").write_text("\n\n".join(caption_parts) + "\n", encoding="utf-8")
    write_json(root / "FIGURE_SPECS.json", {"figures": all_specs, "format_policy": "png-only"})
    pd.DataFrame([
        {
            "figure_id": spec["figure_id"],
            "category": spec["category"],
            "png_file": str({"main":"main","baseline":"diagnostic_baseline","mechanism":"diagnostic_mechanism"}.get(spec["category"], spec["category"])) + "/" + spec["png_file"],
            "source_tables": ";".join(str({"main":"main","baseline":"diagnostic_baseline","mechanism":"diagnostic_mechanism"}.get(spec["category"], spec["category"])) + "/" + x for x in spec["source_tables"]),
            "caption": spec["caption"],
        }
        for spec in all_specs
    ]).to_csv(root / "FIGURE_INDEX.csv", index=False)

    plotting_dir = root / "plotting_scripts"
    plotting_dir.mkdir(exist_ok=True)
    template = Path(__file__).with_name("replot_from_source_data.py")
    shutil.copy2(template, plotting_dir / "replot_from_source_data.py")
    main_template = Path(__file__).with_name("replot_main_from_source_data.py")
    shutil.copy2(main_template, plotting_dir / "replot_main_from_source_data.py")

    files = []
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        if p.name == "COMPLETE_FIGURE_MANIFEST.json":
            continue
        files.append(
            {
                "file": str(p.relative_to(root)),
                "sha256": sha256_file(p),
                "size_bytes": int(p.stat().st_size),
            }
        )

    manifest = {
        "schema_version": 4,
        "main_figure_file_count": main["figure_file_count"],
        "baseline_diagnostic_figure_file_count": baseline["figure_file_count"],
        "mechanism_diagnostic_figure_file_count": mechanism["figure_file_count"],
        "policy": (
            "Main paper figures are assembled from validated trajectory-derived layers including GS-NMD temporal context. "
            "Diagnostic figures remain separate. Historical path-gateway tables are not used as the final mechanism taxonomy."
        ),
        "output_format_policy": "png-only",
        "replotting_support": "source-data CSV + figure manifest + replot script provided",
        "files": files,
    }
    write_json(root / "COMPLETE_FIGURE_MANIFEST.json", manifest)
    return {
        "figure_dir": str(root),
        "main": main,
        "baseline_diagnostics": baseline,
        "mechanism_diagnostics": mechanism,
        "total_manifest_files": len(files),
    }
