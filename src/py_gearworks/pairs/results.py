"""Results of pairs and planetary sets. They don't change after they were read."""

from dataclasses import dataclass, fields
from typing import TYPE_CHECKING, Self, cast

import py_gearworks.curves as crv
from py_gearworks.mesh import Backlash, ContactCurves, GearMesh, InvoluteBacklash

if TYPE_CHECKING:  # build123d / OCP only when building
    from py_gearworks.output.cad import ContactShapes


@dataclass(frozen=True)
class BacklashValues:
    """Backlash of a pair, measured in the ways that every tooth form has.

    Always the total play, from touching on one side of the teeth to touching on the
    other. Negative if the teeth overlap.
    """

    coefficient: float
    """Arc gap on the operating pitch circles, module coefficient."""
    circumferential: float
    """The same arc in mm, in the transverse section.

    This is how far a rack can move while the pinion is held.
    """
    angle1: float
    """Angle gear 1 can turn while gear 2 is held, radians."""
    angle2: float
    """Angle gear 2 can turn while gear 1 is held, radians. 0 for a rack."""

    @classmethod
    def read(cls, backlash: Backlash) -> Self:
        """Read the values of the backlash of a mesh."""
        return cls(**{f.name: float(getattr(backlash, f.name)) for f in fields(cls)})


@dataclass(frozen=True)
class InvoluteBacklashValues(BacklashValues):
    """Backlash of an involute pair, measured in every way.

    See Also
    --------
    BacklashValues : The other attributes.
    """

    along_line_of_action: float
    """Gap between the inactive flanks in the transverse section, mm."""
    normal: float
    """The same gap perpendicular to the teeth, as a feeler gauge measures it, mm."""
    radial: float
    """How far the gears can move until the backlash is gone, in mm."""


class Contact:
    """Contact of the teeth of a pair, in one transverse section.

    Every method takes a position `w` along the width of gear 1, from 0 to 1. None is
    the middle of the common width.
    """

    def __init__(self, mesh: GearMesh):
        self._mesh = mesh

    def transverse_ratio(self, w: float | None = None) -> float:
        """Transverse contact ratio: how many pairs of teeth are in contact on average.

        See `GearMesh.transverse_contact_ratio`.
        """
        return self._mesh.transverse_contact_ratio(w)

    def curves(self, w: float | None = None) -> ContactCurves[crv.ArcCurve, crv.Curve]:
        """Circles of both gears, path of contact and line of action, by name.

        ``curves(0).circles[0].tip``, ``curves(0).common.path_of_contact[0]``,
        ``curves(0).common.operating_pitch[0]``. In world coordinates.
        `build_contact_curves` of the pair is the same in build123d.
        """
        return self._mesh.contact_curves(w)

    def path(self, w: float | None = None) -> tuple[crv.Curve, crv.Curve]:
        """Path of contact: where the primary and the secondary flanks touch.

        In world coordinates, see `GearMesh.path_of_contact`.
        """
        return self._mesh.path_of_contact(w)

    def line_of_action(self, w: float | None = None) -> tuple[crv.Curve, crv.Curve]:
        """Lines of action of the primary and the secondary flanks, involutes only.

        In world coordinates, see `GearMesh.line_of_action`.
        """
        return self._mesh.line_of_action(w)


class MeshResults:
    """What there is to know about two gears in mesh.

    A pair has all of this itself. A planetary set has one for each of its two meshes.
    """

    def __init__(self, mesh: GearMesh):
        self._mesh = mesh

    @property
    def ratio(self) -> float:
        """Turns of gear 1 for one turn of gear 2: z2 / z1."""
        return float(self._mesh.ratio)

    @property
    def backlash(self) -> BacklashValues:
        """The backlash, measured in every way that these teeth have."""
        return BacklashValues.read(self._mesh.backlash)

    @property
    def contact(self) -> Contact:
        """Contact ratio, path of contact, line of action."""
        return Contact(self._mesh)

    def build_contact_curves(self, w: float | None = None) -> "ContactShapes":
        """Build the path of contact and the circles of the gears in build123d.

        In the places of the gears, by name: ``build_contact_curves(0).circles[0].tip``,
        ``build_contact_curves(0).common.path_of_contact[0]``. All of them together are
        ``build_contact_curves(0).compound()``.

        Parameters
        ----------
        w : float or None
            Position along the width of gear 1, 0 to 1. None: middle of the common
            width. Slightly below 0 or above 1 puts the curves next to the gears,
            easier to see.
        """
        # local import: build123d / OCP only when building
        from py_gearworks.output.cad import contact_shapes

        return contact_shapes(self._mesh.contact_curves(w))


class CylindricalResults(MeshResults):
    """Results of two gears on parallel axes, or of a gear and a rack."""

    @property
    def center_distance(self) -> float:
        """Distance of the axes in mm.

        For a rack, from the axis of the pinion to the pitch line. Cycloid gears have
        only one: they only mesh where their pitch circles touch.
        """
        return self._mesh.backlash.center_distance


class InvoluteResults(CylindricalResults):
    """Results of two cylindrical involute gears, or of a gear and a rack."""

    @property
    def working_pressure_angle(self) -> float:
        """Transverse pressure angle where the gears really mesh, radians.

        It differs from the reference one if the gears are not at the center distance
        where their pitch circles touch.
        """
        return self._backlash.working_pressure_angle

    @property
    def backlash(self) -> InvoluteBacklashValues:
        """The backlash, measured in every way."""
        return InvoluteBacklashValues.read(self._backlash)

    @property
    def _backlash(self) -> InvoluteBacklash:
        return cast(InvoluteBacklash, self._mesh.backlash)
