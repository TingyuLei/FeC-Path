from __future__ import annotations

import hashlib
import json
import os
import shutil
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable


def utc_stamp() -> str:
    return datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S')


def now_iso() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def write_json(path: Path, data: Any) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(data, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')


def control_dir(output: Path) -> Path:
    p = Path(output) / '.fecpath'
    p.mkdir(parents=True, exist_ok=True)
    return p


def marker_path(output: Path, stage: str) -> Path:
    p = control_dir(output) / 'stages'
    p.mkdir(parents=True, exist_ok=True)
    return p / f'{stage}.json'


def mark_stage(output: Path, stage: str, payload: dict[str, Any]) -> None:
    write_json(marker_path(output, stage), {
        'stage': stage,
        'status': 'PASS',
        'completed_utc': now_iso(),
        'payload': payload,
    })


def stage_done(output: Path, stage: str) -> bool:
    p = marker_path(output, stage)
    if not p.is_file():
        return False
    try:
        return json.loads(p.read_text(encoding='utf-8')).get('status') == 'PASS'
    except Exception:
        return False


def log_stage(output: Path, stage: str, status: str, message: str = '') -> None:
    p = control_dir(output) / 'WORKFLOW_HISTORY.tsv'
    with p.open('a', encoding='utf-8') as f:
        f.write(f'{now_iso()}\t{stage}\t{status}\t{message}\n')


def atomic_publish_directory(final_dir: Path, builder: Callable[[Path], Any]) -> tuple[Any, Path | None]:
    """Build a directory off to the side and publish it by rename.

    Existing scientific output is never recursively deleted before the new
    result has completed.  If a previous directory exists it is preserved as
    `.previous_<timestamp>` until the caller explicitly removes it.
    """
    final_dir = Path(final_dir).resolve()
    final_dir.parent.mkdir(parents=True, exist_ok=True)
    tmp = final_dir.parent / f'.{final_dir.name}.tmp_{os.getpid()}_{utc_stamp()}'
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    try:
        result = builder(tmp)
    except Exception:
        # Retain the failed temporary directory for diagnosis.
        failed = final_dir.parent / f'.{final_dir.name}.failed_{utc_stamp()}'
        try:
            tmp.rename(failed)
        except Exception:
            failed = tmp
        raise

    backup = None
    if final_dir.exists():
        backup = final_dir.parent / f'{final_dir.name}.previous_{utc_stamp()}'
        final_dir.rename(backup)
    tmp.rename(final_dir)
    return result, backup


def directory_manifest(root: Path) -> dict[str, Any]:
    root = Path(root).resolve()
    files = []
    for p in sorted(x for x in root.rglob('*') if x.is_file()):
        files.append({
            'path': str(p.relative_to(root)),
            'size_bytes': int(p.stat().st_size),
            'sha256': sha256_file(p),
        })
    return {'root': str(root), 'file_count': len(files), 'files': files}
