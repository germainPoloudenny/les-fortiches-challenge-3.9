"""Close all pipes owned by the pinned headless kit transport."""

from contextlib import contextmanager


@contextmanager
def microscope():
    import temview_kit as tk

    tem = tk.connect()
    with tem._t._p, tem:
        yield tem
