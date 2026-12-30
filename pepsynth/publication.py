"""Publish related files together after generation and validation succeed."""

from pathlib import Path
from shutil import copy2


def publish_files(outputs: dict[Path, Path]) -> None:
    """Replace staged files in order, rolling back ordinary filesystem failures.

    Keys are files in private temporary directories on the destination filesystems.
    Callers put their manifest or primary document last. This does not provide
    isolation from concurrent writers or recovery from a process crash.
    """
    if len({p.resolve() for p in outputs.values()}) != len(outputs):
        raise ValueError("Output paths must be distinct")
    previous: dict[Path, Path] = {}
    for staged, dest in outputs.items():
        if not staged.is_file():
            raise FileNotFoundError(f"Missing staged file {staged}")
        if dest.is_symlink() or (dest.exists() and not dest.is_file()):
            raise ValueError(f"Expected a regular output file at {dest}")
        if dest.exists():
            backup = staged.with_name(staged.name + ".previous")
            copy2(dest, backup)
            previous[dest] = backup

    published = []
    try:
        for staged, dest in outputs.items():
            staged.replace(dest)
            published.append(dest)
    except OSError:
        for dest in reversed(published):
            if dest in previous:
                previous[dest].replace(dest)
            else:
                dest.unlink()
        raise
