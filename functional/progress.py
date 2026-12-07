"""Progress reporting shared by functional typing adapters and their callers."""

from collections.abc import Callable
from typing import TextIO

# Arguments: number of assemblies processed, total assemblies, status message.
type TypingProgressCallback = Callable[[int, int, str], None]


def print_typing_progress(
    completed: int, total: int, message: str, *, stream: TextIO | None = None
) -> None:
    """Write a progress event to stdout (or the supplied stream) immediately."""
    print(f"[functional {completed}/{total}] {message}", file=stream, flush=True)
