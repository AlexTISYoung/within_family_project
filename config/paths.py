"""Portable path expansion shared by analysis entry points and JSON manifests.

Set WF_* environment variables before running an analysis.  Repository-relative
defaults keep an unconfigured checkout usable for local tests and saved results.
Unknown variables fail early instead of silently opening a literal placeholder.
"""
from __future__ import annotations

import json
import os
import re
from pathlib import Path
from typing import Any, Mapping

_VARIABLE = re.compile(r"\$(?:\{([A-Za-z_][A-Za-z0-9_]*)\}|([A-Za-z_][A-Za-z0-9_]*))")
_ROOT = Path(__file__).resolve().parents[1]


def path_environment(environ: Mapping[str, str] | None = None) -> dict[str, str]:
    values = dict(os.environ if environ is None else environ)
    defaults = {
        "WF_PROJECT_ROOT": str(_ROOT),
        "WF_DATA_ROOT": "${WF_PROJECT_ROOT}/data",
        "WF_REFERENCE_ROOT": "${WF_DATA_ROOT}/references",
        "WF_TOOLS_ROOT": "${WF_PROJECT_ROOT}/external",
        "WF_RESULTS_ROOT": "${WF_PROJECT_ROOT}/processed",
        "WF_MANUSCRIPT_DIR": "${WF_PROJECT_ROOT}/manuscript",
    }
    for name, default in defaults.items():
        raw = values.get(name) or default
        values[name] = _expand_string(raw, values, trail=(name,))
    return values


def _expand_string(value: str, values: Mapping[str, str], trail: tuple[str, ...] = ()) -> str:
    def replace(match: re.Match[str]) -> str:
        name = match.group(1) or match.group(2)
        if name in trail:
            raise ValueError("Cyclic path variable: " + " -> ".join((*trail, name)))
        if name not in values or not values[name]:
            raise ValueError(f"Set environment variable {name} before using this input path")
        return _expand_string(str(values[name]), values, (*trail, name))
    return os.path.expanduser(_VARIABLE.sub(replace, value))


def expand_paths(value: Any, environ: Mapping[str, str] | None = None) -> Any:
    """Expand variables recursively while preserving numeric and other JSON types."""
    values = path_environment(environ)

    def visit(item: Any) -> Any:
        if isinstance(item, str):
            return _expand_string(item, values)
        if isinstance(item, list):
            return [visit(child) for child in item]
        if isinstance(item, dict):
            return {key: visit(child) for key, child in item.items()}
        return item

    return visit(value)


def project_path(value: str | Path) -> str:
    """Return an expanded path string (also accepts complete shell commands)."""
    return expand_paths(str(value))


def load_manifest(path: str | Path) -> Any:
    with open(project_path(path), encoding="utf-8") as handle:
        return expand_paths(json.load(handle))


if __name__ == "__main__":
    import argparse
    import shlex

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shell", action="store_true", help="Print safely quoted shell exports")
    args = parser.parse_args()
    resolved = {key: value for key, value in path_environment().items() if key.startswith("WF_")}
    if args.shell:
        for key, value in resolved.items():
            print(f"export {key}={shlex.quote(value)}")
    else:
        print(json.dumps(resolved, indent=2))
