"""CylindricalMesh and RackMesh: gears on parallel axes, gear and rack."""

import warnings

import numpy as np

from py_gearworks.defs import PI, RIGHT
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.gear import Gear
from py_gearworks.gearmath.backlash import internal_tip_clearance
from py_gearworks.mesh.backlash import InvoluteBacklash
from py_gearworks.mesh.base import (
    GearMesh,
    aligned_traces,
    check_bias,
    check_distance,
    direction_angle,
    mesh_yaw,
    not_in_mesh,
)
from py_gearworks.mesh.tooth_form import cylindrical_backlash


class CylindricalMesh(GearMesh):
    """Two spur or helical gears on parallel axes, involute or cycloid.

    Both are external, or one of them (either one) is a ring gear with internal teeth.

    The gears mesh at their reference sections, see `anchor` of the presets.

    The backlash starts as what the thinning of the gears gives: 0 without thinning. The
    center distance of involute gears follows the profile shifts for that. It can be
    changed through `backlash`. Cycloid gears have a fixed center distance.

    Parameters
    ----------
    gear1, gear2 : Gear
        Same module, matching tooth sides. Opposite helix angles, or the same with a
        ring.

    Examples
    --------
    >>> from py_gearworks.defs import UP
    >>> from py_gearworks.presets import SpurGear
    >>> gear1, gear2 = SpurGear(20, module=2), SpurGear(40, module=2)
    >>> mesh = CylindricalMesh(gear1, gear2)
    >>> mesh.backlash.normal = 0.05
    >>> gear2.placement = mesh.mating_placement(direction=UP)
    >>> round(float(gear2.placement.y), 4)
    60.0728
    """

    def __init__(self, gear1: Gear, gear2: Gear):
        for gear in (gear1, gear2):
            if gear.section.domain.bend.kappa == 0:
                raise ValueError("A CylindricalMesh can't have a rack, use RackMesh.")
        _check_cylindrical(gear1, gear2)
        backlash = cylindrical_backlash(gear1, gear2)
        super().__init__(gear1, gear2, backlash)

    def mating_placement(
        self,
        direction: np.ndarray = RIGHT,
        bias: float = 0.0,
        axial_offset: float = 0.0,
    ) -> Placement:
        """Placement of gear 2 in mesh with gear 1 where that is now.

        Parameters
        ----------
        direction : np.ndarray
            Shape (3,). From the center of gear 1 to the center of gear 2 in world
            coordinates, any length. The part along the axis is ignored. If nothing else
            is left, the X axis of gear 1. When a ring is placed on its pinion, the
            teeth meet on the opposite side.
        bias : float
            Where gear 2 is turned within the backlash: 0 is the middle, with 1 the
            primary flanks of both gears touch, with -1 the secondary ones.
        axial_offset : float
            Height of the reference section of gear 2 above that of gear 1, real length.
        """
        check_bias(bias)
        trace1, trace2 = aligned_traces(self.gear1, self.gear2, axial_offset)
        twist1 = trace1 / self.backlash.radius1
        twist2 = trace2 / self.backlash.radius2

        phi = direction_angle(self.gear1.placement, direction)
        pitch_angles = (
            g.section.domain.bend.pitch_angle for g in (self.gear1, self.gear2)
        )
        # Signed radii: from the center of gear 1, over the pitch point, to gear 2. The
        # teeth of gear 1 point along that, against the center distance with a ring.
        teeth1 = phi + PI if self.backlash.has_ring else phi
        yaw = twist1 + mesh_yaw(teeth1 - twist1, *pitch_angles) - twist2
        # towards -p of gear 2, which is the positive direction on a ring
        yaw -= bias * np.sign(self.backlash.radius2) * self.backlash.angle2 / 2

        if self.backlash.has_ring:
            self._warn_ring_interference()
        distance = self.backlash.center_distance
        x, y = distance * np.cos(phi), distance * np.sin(phi)
        relative = Placement(x=float(x), y=float(y), z=axial_offset, yaw=float(yaw))
        return self.gear1.placement * relative

    def _mesh_frame(self) -> tuple[Placement, Placement]:
        relative = _relative_placement(self.gear1, self.gear2)
        distance = self.backlash.center_distance
        actual = float(np.hypot(relative.x, relative.y))
        check_distance(actual, distance, self.backlash.module)
        phi = float(np.arctan2(relative.y, relative.x))
        if self.backlash.has_ring:
            # both centers are on the same side of the pitch point
            phi, distance = phi + PI, -distance
        frame = self.gear1.placement * Placement(yaw=phi)
        return frame, Placement(x=distance, z=relative.z, yaw=PI)

    def _warn_ring_interference(self) -> None:
        """Warn if the pinion hits the teeth of the ring beside the mesh."""
        pinion, ring = self.gear1, self.gear2
        if pinion.section.domain.bend.kappa < 0:
            pinion, ring = ring, pinion
        distance = self.backlash.center_distance
        if isinstance(self.backlash, InvoluteBacklash):
            cos_alpha = np.cos(self.backlash.pressure_angle)
            radii = []
            for gear in (pinion, ring):
                # the largest section, without end chamfers
                domain = gear.section_at(0.5).domain
                radii.append(abs(domain.r + domain.h_limits.h_a) * gear.scale)
            for gear in (pinion, ring):
                radii.append(abs(gear.section.domain.r) * gear.scale * cos_alpha)
            interferes = internal_tip_clearance(*radii, distance) < 0
            advice = "a smaller addendum"
        else:
            side = pinion.section.primary_side
            circles = side.rolling_radius_a + side.rolling_radius_d
            interferes = circles * pinion.scale > distance * (1 + 1e-9)
            advice = "rolling radii that add up to at most the center distance"
        if interferes:
            warnings.warn(
                "The tooth tips of the pinion and the ring collide beside the mesh. "
                f"Use a larger difference of tooth counts, or {advice}.",
                stacklevel=3,
            )


class RackMesh(GearMesh):
    """An external spur or helical gear and a rack, involute or cycloid.

    Either of them can be placed in mesh with the other. They mesh at their reference
    sections, see `anchor` of the presets.

    The backlash starts as what the thinning gives, as in a CylindricalMesh. The center
    distance is the one from the axis of the pinion to the pitch line of the rack. The
    length of the rack is not checked.

    Parameters
    ----------
    pinion, rack : Gear
        Same module, matching tooth sides, opposite helix angles. They are also gear1
        and gear2 of the pair.

    Examples
    --------
    >>> from py_gearworks.presets import SpurGear, SpurRack
    >>> pinion, rack = SpurGear(20, module=2), SpurRack(10, module=2)
    >>> mesh = RackMesh(pinion, rack)
    >>> pinion.placement = mesh.mating_pinion_placement(travel=10)
    >>> round(float(pinion.placement.x), 6), round(float(pinion.placement.y), 6)
    (20.0, 10.0)
    """

    def __init__(self, pinion: Gear, rack: Gear):
        if pinion.section.domain.bend.kappa == 0 or rack.section.domain.bend.kappa != 0:
            raise ValueError("A RackMesh needs a gear first, and a rack second.")
        if pinion.section.domain.bend.kappa < 0:
            raise ValueError("A ring gear can't mesh with a rack.")
        _check_cylindrical(pinion, rack)
        super().__init__(pinion, rack, cylindrical_backlash(pinion, rack))

    @property
    def pinion(self) -> Gear:
        """The gear, same as gear1."""
        return self.gear1

    @property
    def rack(self) -> Gear:
        """The rack, same as gear2."""
        return self.gear2

    @property
    def travel_per_turn(self) -> float:
        """How far the rack moves for one turn of the pinion."""
        return 2 * PI * self.backlash.radius1

    def mating_rack_placement(
        self,
        direction: np.ndarray = RIGHT,
        bias: float = 0.0,
        axial_offset: float = 0.0,
        teeth: int = 0,
    ) -> Placement:
        """Placement of the rack in mesh with the pinion where that is now.

        The tooth or gap at the origin of the rack is within half a pitch of the pinion.

        Parameters
        ----------
        direction : np.ndarray
            Shape (3,). From the pinion to the rack in world coordinates, any length.
            The part along the axis is ignored. If nothing else is left, the X axis of
            the pinion.
        bias : float
            Where the rack is moved within the backlash: 0 is the middle, with 1 the
            primary flanks of both touch (moved in the -Y direction of the rack), with
            -1 the secondary ones.
        axial_offset : float
            Height of the reference section of the rack above that of the pinion, real
            length.
        teeth : int
            Moves the rack by this many teeth in its +Y direction.
        """
        if int(teeth) != teeth:
            raise ValueError(f"The rack only meshes at whole teeth, got {teeth}.")
        check_bias(bias)
        trace1, trace2 = aligned_traces(self.pinion, self.rack, axial_offset)
        backlash = self.backlash
        phi = direction_angle(self.pinion.placement, direction)

        # Teeth of the pinion and the rack counted to the pitch point have to add up to
        # 1/2, as in mesh_yaw. The pitch point is at y = -shift on the rack.
        pitch = PI * backlash.module
        shift = phi * backlash.radius1 - trace1 - pitch / 2 - trace2
        shift = (shift + pitch / 2) % pitch - pitch / 2
        shift += teeth * pitch - bias * backlash.circumferential / 2

        distance = backlash.center_distance
        pitch_point = Placement(
            x=float(distance * np.cos(phi)),
            y=float(distance * np.sin(phi)),
            z=axial_offset,
            yaw=phi + PI,
        )
        return self.pinion.placement * pitch_point * Placement(y=float(shift))

    def mating_pinion_placement(
        self, travel: float = 0.0, bias: float = 0.0, axial_offset: float = 0.0
    ) -> Placement:
        """Placement of the pinion in mesh with the rack where that is now.

        Parameters
        ----------
        travel : float
            Position of the pinion along the rack, in the +Y direction from its origin,
            real length. The pinion rolls: it turns with the travel.
        bias : float
            Where the pinion is turned within the backlash: 0 is the middle, with 1 the
            primary flanks of both touch (turned clockwise), with -1 the secondary ones.
        axial_offset : float
            Height of the reference section of the pinion above that of the rack, real
            length.
        """
        check_bias(bias)
        trace1, trace2 = aligned_traces(self.pinion, self.rack, -axial_offset)
        backlash = self.backlash
        # the same tooth count, with the rack in the direction phi = pi - yaw
        pitch = PI * backlash.module
        yaw = PI - (pitch / 2 - (travel - trace2) + trace1) / backlash.radius1
        yaw -= bias * backlash.angle1 / 2
        relative = Placement(
            x=backlash.center_distance, y=travel, z=axial_offset, yaw=float(yaw)
        )
        return self.rack.placement * relative

    def _mesh_frame(self) -> tuple[Placement, Placement]:
        relative = _relative_placement(self.pinion, self.rack)
        # the teeth of the rack point towards the pinion
        to_rack = -relative.rotation_matrix()[:, 0]
        distance = self.backlash.center_distance
        actual = float(np.dot(relative.translation, to_rack))
        check_distance(actual, distance, self.backlash.module)
        phi = float(np.arctan2(to_rack[1], to_rack[0]))
        frame = self.pinion.placement * Placement(yaw=phi)
        return frame, Placement(x=distance, z=relative.z, yaw=PI)


def _relative_placement(gear1: Gear, gear2: Gear) -> Placement:
    """Placement of gear 2 in the frame of gear 1. Raises if it is tilted there."""
    relative = gear1.placement.invert() * gear2.placement
    if not np.isclose(relative.rotation_matrix()[2, 2], 1, rtol=0, atol=1e-9):
        raise not_in_mesh()
    return relative


def _check_cylindrical(gear1: Gear, gear2: Gear) -> None:
    """Raise if the gears can't be on parallel axes, or the rack along one."""
    for gear in (gear1, gear2):
        domain = gear.section.domain
        if domain.gamma != 0:
            raise ValueError("Bevel gears can't be in a cylindrical pair.")
    if gear1 is gear2:
        raise ValueError("A pair needs two separate gears, got the same one twice.")
    beta1, beta2 = (
        getattr(getattr(gear, "nominal", None), "helix_angle", None)
        for gear in (gear1, gear2)
    )
    if None in (beta1, beta2):
        return
    has_ring = any(g.section.domain.bend.kappa < 0 for g in (gear1, gear2))
    if not np.isclose(beta1, beta2 if has_ring else -beta2, rtol=0, atol=1e-6):
        needed = "A ring and its pinion need the same helix angle"
        if not has_ring:
            needed = "Mating gears and racks need opposite helix angles"
        raise NotImplementedError(
            f"{needed}, got {beta1} and {beta2}. Crossed helical gears are not "
            "supported yet."
        )
