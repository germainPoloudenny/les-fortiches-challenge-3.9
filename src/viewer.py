from pathlib import Path
import sys
import tempfile
from frames import destination
from audit import run


def build(folder, checks):
    with tempfile.TemporaryDirectory() as tmp:
        token = destination.set(Path(tmp))
        try:
            run(folder, checks)
        finally:
            destination.reset(token)
        from display import render

        render(Path(tmp), folder)


if __name__ == "__main__":
    build(Path(sys.argv[1]), sys.argv[2:])
