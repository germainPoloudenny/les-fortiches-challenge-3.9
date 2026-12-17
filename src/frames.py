"""Record paired numerical arrays only when building the offline viewer."""

from contextvars import ContextVar
from pathlib import Path
import numpy as np

destination: ContextVar[Path | None] = ContextVar("destination", default=None)


def capture(name: str, first: np.ndarray, second: np.ndarray) -> None:
    folder = destination.get()
    if folder is None:
        return
    if (
        first.shape != second.shape
        or first.shape not in ((224, 224), (256, 256))
        or not np.isfinite([first, second]).all()
    ):
        raise ValueError(f"Invalid image pair {name}")
    with (folder / (name + ".npy")).open("xb") as f:
        np.save(f, np.stack([first, second]), allow_pickle=False)
