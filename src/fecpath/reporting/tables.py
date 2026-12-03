from __future__ import annotations

from pathlib import Path
from .complete import publish_complete_results


def publish_tables(engine_root: Path, public_root: Path) -> dict:
    """Compatibility name; now publishes the complete validated result tree."""
    return publish_complete_results(engine_root, public_root)
