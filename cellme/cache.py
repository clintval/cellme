"""The local cache that lets cellme rebuild a cell line's truth track offline."""

import json
import os
from pathlib import Path
from typing import Any


def cache_root() -> Path:
    """
    Return the root directory of cellme's cache.

    Returns:
        ``$XDG_CACHE_HOME/cellme``, or ``~/.cache/cellme`` when the variable is unset.
    """
    root = os.environ.get("XDG_CACHE_HOME") or str(Path.home() / ".cache")
    return Path(root) / "cellme"


def read_json(path: Path) -> Any | None:
    """
    Read a cached JSON document.

    Args:
        path: The path of the cached document.

    Returns:
        The decoded document, or None when it is not cached.
    """
    if not path.is_file():
        return None
    return json.loads(path.read_text())


def write_json(path: Path, payload: Any) -> None:
    """
    Write a JSON document to the cache atomically, creating its directory.

    The document is written to a sibling partial file and renamed into place, so
    an interrupted write never leaves a truncated document behind.

    Args:
        path: The path of the cached document.
        payload: The JSON-serializable document.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".part")
    partial.write_text(json.dumps(payload))
    partial.replace(path)
