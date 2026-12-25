from contextlib import contextmanager
from importlib.resources import files
from pathlib import Path


def asset(name):
    return files("probe_sequencing").joinpath(name)


@contextmanager
def workdir(destination):
    """Reserve a new output directory. Interrupted runs are clearly marked."""
    root = Path(destination).absolute()
    root.mkdir(parents=True, exist_ok=False)
    marker = root / "INCOMPLETE"
    marker.write_text("Do not use partial results. Retry in a new directory.\n")
    yield root
    marker.write_text("All requested steps finished.\n")
    marker.rename(root / "COMPLETE")
