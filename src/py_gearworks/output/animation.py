"""Animations of gears in ocp_vscode.

The gears are found by their labels among the paths of the last `show()`, so it doesn't
matter how they were grouped.
"""

import warnings
from collections.abc import Sequence
from typing import Any

import numpy as np

from py_gearworks.engine.gear import Gear
from py_gearworks.pairs.stage import GearStage

STEPS_PER_TOOTH = 30
"""Keyframes for each tooth of motion."""


def animate_gears(
    stage: GearStage,
    labels: Sequence[str] | None = None,
    teeth: float = 1.0,
    seconds_per_tooth: float = 1.0,
    animation: Any = None,
) -> Any:
    """Turn the gears of a pair or planetary set in ocp_vscode, after a `show()`.

    Every gear moves by the same number of teeth, racks slide. With whole teeth, the
    repeated animation looks continuous. The carrier of a planetary set stands still.

    The viewer turns a part around its own location. `build_parts` puts that on the axis
    of the gear, but booleans (e.g. a bore) reset it to the origin.

    Parameters
    ----------
    stage : GearStage
        The pair or planetary set that the shown gears were built from.
    labels : sequence of str or None
        The labels of the parts, as given to `build_parts`. None: the default ones.
        If a label is there more than once, add the group: ``"left/gear1"``.
    teeth : float
        How far the gears move, in tooth pitches. Negative: in the other direction.
    seconds_per_tooth : float
        Time for one tooth pitch, in seconds.
    animation : ocp_vscode.Animation or None
        Add the tracks to this one, to play them together with others. None: a new one.

    Returns
    -------
    ocp_vscode.Animation
        Already playing.

    Examples
    --------
    >>> from ocp_vscode import show  # doctest: +SKIP
    >>> from py_gearworks.pairs import SpurGearPair
    >>> pair = SpurGearPair((12, 30), module=2, width=10)
    >>> show(*pair.build_parts())  # doctest: +SKIP
    >>> animation = animate_gears(pair)  # doctest: +SKIP
    """
    if teeth == 0 or seconds_per_tooth <= 0:
        raise ValueError(
            "teeth can't be 0 and seconds_per_tooth has to be positive, got "
            f"{teeth} and {seconds_per_tooth}."
        )
    motions = _gear_motions(stage, stage._part_labels(labels))
    if animation is None:
        from ocp_vscode import Animation

        animation = Animation()

    n_steps = int(np.ceil(abs(teeth) * STEPS_PER_TOOTH))
    times = np.linspace(0, abs(teeth) * seconds_per_tooth, n_steps + 1)
    pitches = np.linspace(0, teeth, n_steps + 1)
    missing = []
    for label, gear, direction in motions:
        path = find_path(animation.paths, label)
        if path is None:
            missing.append(label)
        else:
            action, values = gear_track(gear, direction * pitches)
            animation.add_track(path, action, times, values)
    if missing:
        message = f"No shown part is labelled {missing}. Paths: {animation.paths}."
        if len(missing) == len(motions):
            raise ValueError(message)
        warnings.warn(message, stacklevel=2)
    animation.animate(speed=1)
    return animation


def gear_track(gear: Gear, pitches: np.ndarray) -> tuple[str, np.ndarray]:
    """Return action and values of an animation track that moves a gear.

    Parameters
    ----------
    gear : Gear
    pitches : np.ndarray
        Shape (N,). How far the gear is moved, in tooth pitches: anti-clockwise around
        its axis, or in the +y direction of a rack.

    Returns
    -------
    action : str
        "rz" for gears and rings, "t" for racks.
    values : np.ndarray
        Shape (N,), angles in degrees, or shape (N, 3), positions in mm.
    """
    if gear.pitch_angle == 0:
        # the viewer moves parts along the axes of their group, not along their own
        along = gear.placement.rotation_matrix() @ [0, 1, 0]
        return "t", np.outer(pitches * np.pi * gear.scale, along)
    return "rz", np.degrees(pitches * gear.pitch_angle)


def find_path(paths: Sequence[str], label: str) -> str | None:
    """Path of the shown object with this label, or None.

    The outermost one, if an object with the label contains another one with it.
    """
    matches = [path for path in paths if f"/{path}".endswith(f"/{label}")]
    outer = [
        path
        for path in matches
        if not any(path.startswith(f"{other}/") for other in matches)
    ]
    if len(outer) > 1:
        raise ValueError(
            f"More than one shown part is labelled '{label}': {outer}. Give the parts "
            "different labels, or add the group to the label."
        )
    return outer[0] if outer else None


def _gear_motions(
    stage: GearStage, labels: Sequence[str]
) -> list[tuple[str, Gear, int]]:
    """Label, gear and direction of motion (1 or -1) of every gear."""
    motions: list[tuple[str, Gear, int]] = []
    direction = 1
    for member, label in zip(stage.gears(), labels, strict=True):
        planets = isinstance(member, tuple)
        gears = member if planets else (member,)
        # Each member meshes with the one before it. They turn in opposite directions,
        # but a ring turns with its pinion. A rack faces the pinion: its +y is opposite.
        if motions and gears[0].section.domain.bend.curvature >= 0:
            direction = -direction
        for number, gear in enumerate(gears, start=1):
            motions.append((f"{label}{number}" if planets else label, gear, direction))
    return motions
