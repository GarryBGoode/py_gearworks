"""Headless stand-in for ocp_vscode: records what the examples show."""

SHOWN = []


def show(*objs, **kwargs):
    SHOWN.extend(objs)


def show_object(obj, *args, **kwargs):
    SHOWN.append(obj)


def show_all(*args, **kwargs):
    pass


def _noop(*args, **kwargs):
    pass


set_port = set_defaults = reset_defaults = reset_show = show_clear = _noop


class Animation:
    def __init__(self, *args, **kwargs):
        pass

    def add_track(self, *args, **kwargs):
        pass

    def animate(self, *args, **kwargs):
        pass


class _Enum:
    def __getattr__(self, name):
        return name


Camera = Collapse = _Enum()

__all__ = [
    "show", "show_object", "show_all", "set_port", "set_defaults",
    "reset_defaults", "reset_show", "show_clear", "Animation", "Camera",
    "Collapse",
]
