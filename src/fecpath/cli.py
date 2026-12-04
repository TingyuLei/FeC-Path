from __future__ import annotations

import argparse
import json
from pathlib import Path

from .project import initialize_project, run_preflight
from .science import VERSION
from .selftest import run_self_test
from .workflow import analyze, audit, figures, gsnmd_audit, pack, publish, resume, run, status


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="fecpath",
        description="FeC-Path integrated MD-to-mechanism analysis",
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"FeC-Path {VERSION}",
    )
    sub = parser.add_subparsers(dest="cmd", required=True)

    analyze_parser = sub.add_parser(
        "analyze",
        help="one-click analysis: full 30-case science run when complete, otherwise a partial demo",
    )
    analyze_parser.add_argument("input", type=Path, help="trajectory root or an existing project")
    analyze_parser.add_argument("--output", type=Path, required=True)
    analyze_parser.add_argument("--project", type=Path)
    analyze_parser.add_argument("--workers", type=int, default=30)
    analyze_parser.add_argument("--no-figures", action="store_true", help="skip figures in the full 30-case workflow; the demo is data-only")

    init_parser = sub.add_parser("init", help="initialize an analysis project")
    init_parser.add_argument("project", type=Path)
    init_parser.add_argument("--trajectory-root", type=Path)
    init_parser.add_argument("--copy-inputs", action="store_true")

    preflight_parser = sub.add_parser("preflight", help="validate project inputs")
    preflight_parser.add_argument("project", type=Path)
    preflight_parser.add_argument("--partial", action="store_true", help="allow fewer than 30 cases")

    run_parser = sub.add_parser("run", help="run the complete analysis workflow")
    run_parser.add_argument("project", type=Path)
    run_parser.add_argument("--output", type=Path)
    run_parser.add_argument("--workers", type=int, default=30)
    run_parser.add_argument("--no-figures", action="store_true", help="skip figures in the full workflow; the partial demo is data-only")
    run_parser.add_argument("--partial", action="store_true", help="run a partial demo when fewer than 30 cases exist")

    resume_parser = sub.add_parser("resume", help="resume a validated partial run")
    resume_parser.add_argument("project", type=Path)
    resume_parser.add_argument("--output", type=Path, required=True)
    resume_parser.add_argument("--workers", type=int, default=30)

    gsnmd_parser = sub.add_parser("gsnmd-audit", help="add GS-NMD phase/persistence and 6-ps within-cycle onset context to an existing validated engine")
    gsnmd_parser.add_argument("output", type=Path)
    gsnmd_parser.add_argument("--policy", type=Path, help="optional JSON phase-policy overrides")

    for name, help_text in (
        ("status", "show workflow status"),
        ("audit", "run frozen scientific-reference audit"),
        ("publish", "rebuild complete public results, figures, and paper package from the validated engine"),
        ("figures", "regenerate complete baseline + mechanism figures and source data"),
    ):
        command = sub.add_parser(name, help=help_text)
        command.add_argument("output", type=Path)

    pack_parser = sub.add_parser("pack", help="create a science or full audit archive")
    pack_parser.add_argument("output", type=Path)
    pack_parser.add_argument("--archive", type=Path)
    pack_parser.add_argument("--profile", choices=("slim", "paper", "full"), default="slim")
    pack_parser.add_argument("--full", action="store_true", help="deprecated alias for --profile full")

    sub.add_parser("self-test", help="run installation and scientific-contract tests")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    if args.cmd == "analyze":
        result = analyze(
            args.input,
            args.output,
            args.project,
            args.workers,
            make_figures=not args.no_figures,
        )
    elif args.cmd == "init":
        result = initialize_project(args.project, args.trajectory_root, args.copy_inputs)
    elif args.cmd == "preflight":
        result = run_preflight(args.project, allow_partial=args.partial)
    elif args.cmd == "run":
        result = run(
            args.project,
            args.output,
            args.workers,
            make_figures=not args.no_figures,
            allow_partial=args.partial,
        )
    elif args.cmd == "resume":
        result = resume(args.project, args.output, args.workers)
    elif args.cmd == "status":
        result = status(args.output)
    elif args.cmd == "gsnmd-audit":
        result = gsnmd_audit(args.output, args.policy)
    elif args.cmd == "audit":
        result = audit(args.output)
    elif args.cmd == "publish":
        result = publish(args.output)
    elif args.cmd == "figures":
        result = figures(args.output)
    elif args.cmd == "pack":
        result = pack(args.output, args.archive, args.full, args.profile)
    elif args.cmd == "self-test":
        return run_self_test()
    else:  # pragma: no cover - argparse guarantees this branch is unreachable.
        raise AssertionError(args.cmd)

    print(json.dumps(result, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
