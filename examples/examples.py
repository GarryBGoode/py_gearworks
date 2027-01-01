# Copyright 2026 Gergely Bencsik
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#     http://www.apache.org/licenses/LICENSE-2.0
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

from py_gearworks import *
from py_gearworks.engine import (
    CycloidToothSide,
    Gear,
    GearDomain,
    GearSection,
)
from py_gearworks.mesh import BevelMesh
from py_gearworks.output.cad import build_part
from py_gearworks.output.spline import placement_sampling
from py_gearworks.paramaps import PitchSurface, helical_paramap
from ocp_vscode import show, set_port
import logging
import numpy as np
from build123d import *

# These examples are meant to showcase the functionality of the library,
# and serve as manual testing templates for the developer.

logging.basicConfig(
    level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s"
)


def spur_gears():

    # create a pair of spur gears
    # tuple parameters are used for gear 1 and gear 2 in pair
    gearpair = SpurGearPair(
        number_of_teeth=(11, 23),
        module=3,
        width=(10, 8),
        profile_shift=(0.3, 0.0),
        backlash=0.1,  # backlash value
        backlash_type="normal",  # "normal" means mm distance along path of contact
        bias=-1,
        direction=UP,
        anchor=(0.5, 0.5),
        end_chamfer=(0.2, 0.2),  # chamfer on the end-faces, helps insertion
    )

    # generate build123d Part objects
    # debug here to check they are centered along Y
    gear_part_1, gear_part_2 = gearpair.build_parts()

    # change alignment direction to X (RIGHT)
    gearpair.targets.direction = RIGHT
    # set new profile shift
    gearpair.targets.profile_shift = (0.3, -0.1)
    # targets and actual values are separated within the structure
    print(f"Center distance target: {gearpair.targets.center_distance}")
    print(f"Center distance actual: {gearpair.center_distance}")

    # re-generate parts
    gear_part_1, gear_part_2 = gearpair.build_parts()

    # get py_gearworks gear objects
    gear1, gear2 = gearpair.gears()

    # reference circles of a gear, by name: tip, pitch, root, base
    print(f"Tip radius of gear 1: {gear1.circles(0).tip.radius}")
    # the same and the contact curves of the pair, as build123d objects
    contact_curves = gearpair.build_contact_curves()
    tip_circle_1 = contact_curves.circles[0].tip
    tip_circle_2 = contact_curves.circles[1].tip
    path_of_contact = contact_curves.common.path_of_contact[0]
    # contact_curves.compound() has all of them together

    # center-bores are recommended to be added separately via build123d workflow
    # center_location_top is a build123d location object
    # multiplying with a location means placement at that location
    hole_obj_1 = gear1.center_location(1) * Hole(radius=2, depth=gear1.width)
    gear_part_1 = gear_part_1.cut(hole_obj_1)
    hole_obj_2 = gear2.center_location(1) * Hole(radius=2, depth=gear2.width)
    gear_part_2 = gear_part_2.cut(hole_obj_2)
    return (gear_part_1, gear_part_2, tip_circle_1, tip_circle_2, path_of_contact)


def gear_and_rack():
    m = 2
    # 10-tooth gear with 20-tooth rack
    pair = SpurRackPair(
        number_of_teeth=(10, 20),
        module=m,
        width=20.0,
        tip_fillet=0.1,
        backlash=0.1,
        backlash_type="normal",
        placed="rack",  # placement is the one of the rack, middle tooth on x axis
        pinion_travel=m * PI * 5,  # pinion moves +y 5 teeth worth of distance
        end_length=1,  # extension of rack beyond the last tooth, 1 pitch length
    )

    # build contact and reference circles and lines
    curves = pair.build_contact_curves(-0.01).compound()

    # in all rack-like pair tuples, the first part is the gear,the second is the rack
    gear_part, rack_part = pair.build_parts()

    pair2 = HelicalRackPair(
        number_of_teeth=(10, 20),
        module=m,  # normal module for helicals, not transverse
        width=20.0,
        tip_fillet=0.1,
        backlash=0.1,
        backlash_type="normal",  # backlash in normal direction (surface gap)
        placed="pinion",  # placement is the one of the pinion
        rack_tooth_offset=5,  # travel of the rack in -y direction
        end_length=1,
        helix_angle=PI / 6,
        herringbone=True,
        placement=Placement(x=m * 20),
    )

    gear_part2, rack_part2 = pair2.build_parts()
    return gear_part, rack_part, curves, gear_part2, rack_part2


def gear_and_ring():
    pair = SpurRingPair(
        number_of_teeth=(11, 20),
        module=2,
        width=4,
        addendum_coefficient=(1.0, 1.0),
        dedendum_coefficient=(1.2, 1.0),
        rim_thickness=1.0,
        profile_shift=(0.3, -0.3),
        root_fillet=(None, 0.05),
        tip_fillet=(0.15, 0.15),
        anchor=(0.5, 0.5),
        bias=1,
        backlash=0.1,
        direction=np.array([-1, 0, 0]),
    )
    contactline = pair.build_contact_lines()
    gear1, gear2 = pair.build_parts()
    return gear1, gear2, contactline


def spur_gear_backlash():
    # the same gears with 3 kinds of backlash
    common = dict(
        number_of_teeth=(7, 25),
        module=4,
        width=5,
        profile_shift=(0.7, 0.3),
        direction=RIGHT,
        bias=1.0,
    )
    # full teeth, touching on both sides
    tight = SpurGearPair(**common, thinning=0, backlash=0)
    print(f"Center distance without backlash: {tight.center_distance}")

    # backlash from thinner teeth: the center distance is given, thinning is calculated
    thin = SpurGearPair(
        **common,
        thinning=None,
        center_distance=tight.center_distance,
        backlash=0.1,
        backlash_type="normal",
    )
    print(f"Thinning of the gears: {thin.thinning}")

    # backlash from the distance: the teeth are given, the center distance is not
    apart = SpurGearPair(
        **common,
        thinning=0,
        backlash=0.1,
        backlash_type="normal",
        placement=Placement(y=-100),
    )
    print(f"Center distance with backlash: {apart.center_distance}")

    return (*thin.build_parts(), *apart.build_parts())


def mesh_offsets():
    # this example tests the mesh_to() function with different axial offsets
    # the key question is if angular adjustment due to helix angle is correct

    # anchor=0.5: gears are positioned by the middle of their width
    common = dict(width=5, anchor=0.5)
    gear0 = HelicalGear(12, helix_angle=PI / 4, width=50, anchor=0.5)
    gear1 = HelicalGear(16, helix_angle=-PI / 4, **common)
    gear2 = HelicalGear(8, helix_angle=-PI / 4, **common)
    gear3 = HelicalGear(20, helix_angle=-PI / 4, **common)
    # a ring has the same helix angle as the gear inside of it
    gear4 = HelicalRingGear(50, helix_angle=PI / 4, **common)

    gear1.mesh_to(gear0, direction=LEFT, axial_offset=-25 + 2.5, backlash=0.1, bias=-1)
    gear2.mesh_to(gear0, direction=RIGHT, axial_offset=5, backlash=0.1, bias=-1)
    gear3.mesh_to(gear0, direction=UP, axial_offset=20, backlash=0.1, bias=-1)
    gear4.mesh_to(gear0, direction=RIGHT, axial_offset=-25 + 2.5, backlash=0.1, bias=-1)
    return [gear.build_part() for gear in (gear0, gear1, gear2, gear3, gear4)]


def helical_gears(): ...


# cross helicals not implemented at the moment


def worm_approx(): ...


# cross helicals not implemented at the moment


def planetary_helical_gear():
    m = 2

    # planetary set with unconventional tooth numbers
    # nearest conventional tooth-set for 3 planets would be 9, 33, 75
    # planets are still placed close to evenly (but not exactly evenly)
    # around the sun gear
    planetset = HelicalPlanetarySet(
        number_of_teeth=(7, 33, 75),
        number_of_planets=3,
        module=m,
        width=15,
        helix_angle=15 * PI / 180,
        bias=1,
        backlash=0.1,
        backlash_type="along_line_of_action",
        thinning=0,
        profile_shift=(0.5, None, 0.0),
        # None values indicate parameters that will be solved for, to satisfy backlash
        # Multiple None shifts will result in equal value after solving for backlash
    )

    print(f"Profile shift of sun, planet, ring: {planetset.profile_shift}")
    print(
        f"Backlash of planet ring: {planetset.planet_ring.backlash.along_line_of_action}"
    )
    print(
        f"Backlash of planet sun: {planetset.sun_planet.backlash.along_line_of_action}"
    )

    print(f"Thinning of planet: {planetset.gears()[1][1].nominal.thinning}")
    print(f"Thinning of sun: {planetset.gears()[0].nominal.thinning}")
    print(f"Thinning of ring: {planetset.gears()[2].nominal.thinning}")
    print(f"Shift of sun: {planetset.profile_shift[0]}")
    print(f"Shift of planet: {planetset.profile_shift[1]}")
    print(f"Shift of ring: {planetset.profile_shift[2]}")

    gears_1 = planetset.build_parts()

    # close to 1:2 ratio with a large number of planets
    planetset2 = HelicalPlanetarySet(
        number_of_teeth=(41, 19, 80),
        module=m,
        width=15,
        helix_angle=15 * PI / 180,
        bias=1,
        backlash=0.1,
        backlash_type="along_line_of_action",
        thinning=0,
        profile_shift=(0.0, None, 0.0),
        placement=Placement(x=m * 80 + 20),
    )
    # maximum number is calculated based on the available space for planets
    # after object has been created
    planetset2.targets.number_of_planets = planetset2.max_number_of_planets
    print(f"Number of planets: {planetset2.targets.number_of_planets}")
    # shift of planets was solved for satisfying backlash
    print(f"Shift of planet in set 2: {planetset2.profile_shift[1]}")
    print(
        f"Ratio sun to carrier:{planetset2.ratio(driver='sun', driven='carrier', fixed='ring')}"
    )
    print(
        f"Ratio sun to ring:{planetset2.ratio(driver='sun', driven='ring', fixed='carrier')}"
    )
    gears_2 = planetset2.build_parts()

    return [gears_1, gears_2]


def bevel_gear():

    num_teeth_1 = 21
    num_teeth_2 = 10
    beta = PI / 6

    width = 10
    # module
    m = 2
    # half cone angle
    # this calculation ensures that bevels will generate a 90 degree axial angle

    pair = BevelGearPair(
        number_of_teeth=(num_teeth_1, num_teeth_2),
        module=m,
        width=width,
        shaft_angle=PI / 2,
        spiral_angle=beta,
        trace_curvature=0.1,
        bias=1,
    )

    gear1, gear2 = pair.gears()

    with BuildPart() as gear1_builder:
        insert(gear1.build_part())
        with Locations([gear1.face_location(1)]):
            Cylinder(2, 2, align=(Align.CENTER, Align.CENTER, Align.MIN))

        with Locations([gear1.face_location(0)]):
            cone_angle_bottom = gear1.pitch_surface.gamma
            # Rhe r_o is the radius where the spherical surface ends and transitions to
            # a flat circle.
            # Index [0] in the radii_data_array represents the bottom.
            r0 = gear1.circles(0).outside.radius
            h = 2
            r1 = r0 - h / np.tan(cone_angle_bottom)
            # bottom location still points up, aligned with the gear,
            # so the cone1 is positioned under the local XY plane
            Cone(r1, r0, h, align=(Align.CENTER, Align.CENTER, Align.MAX))
            Hole(1, depth=None)

    with BuildPart() as gear2_builder:
        insert(gear2.build_part())
        with Locations([gear2.face_location(1)]):
            Cylinder(3, 4, align=(Align.CENTER, Align.CENTER, Align.MIN))
            Hole(1, depth=None)

    gear_part_1 = gear1_builder.part
    gear_part_2 = gear2_builder.part

    contact_lines = pair.build_contact_lines()
    contact_curves = pair.build_contact_curves(-0.01).compound()
    return (gear_part_1, gear_part_2, contact_curves, contact_lines)


def cycloid_gear():

    # Cycloids need to specify rolling radii.
    # The inside radius is specified per gear.
    # The outside radius is adapted to the other gear.
    # Setting r=num_teeth/4 gives straight lines on the lower half of teeth.
    pair = CycloidGearPair(
        number_of_teeth=(12, 22),
        rolling_radius=(12 / 4, 22 / 4),
        # module is a scaling factor for cycloids too
        # Diameter = number_of_teeth * module
        module=2,
        width=2,
        addendum_coefficient=1.25,
        dedendum_coefficient=1.4,
        root_fillet=0.1,
    )
    gear_part_1, gear_part_2 = pair.build_parts()
    # reference circles and path of contact are available for cycloids too
    ref_curves = pair.build_contact_curves(0).compound()
    # Contact ratio is also available for cycloids.
    print(f"Contact ratio: {pair.contact.transverse_ratio()}")
    return (gear_part_1, gear_part_2, ref_curves)


def cycloid_bearing():

    # I saw something like this in a video, someone used 3d printed rollers
    # in the shape of herringbone bevel gears for a self-locking thrust bearing.
    # He used involute gears, but I think cycloid is better.
    # There is no preset for cycloid bevels, so these are made from engine parts.
    n1 = 6 * 11
    n2 = 6
    width = 10

    def herringbone_bevel(number_of_teeth, cone_angle, helix_angle):
        gamma = cone_angle / 2
        # The cycloids end 2 rolling radii from the pitch circle, half a module here.
        # The limits are beyond that, so the two sides of a tooth meet in the lobes.
        domain = GearDomain.create_external(
            number_of_teeth, gamma, h_a=0.6, h_d=-0.6, h_o=-1.2
        )
        side = CycloidToothSide(rolling_radius_a=0.25, rolling_radius_d=0.25)
        pitch = PitchSurface.cone(domain.bend.kappa, gamma, width)
        law = pitch.gen_paramap() + helical_paramap(
            helix_angle, pitch, herringbone=True
        )
        return Gear(GearSection(domain, side), law)

    # the cone angles for a shaft angle of 90 degrees
    cone_angle_1, cone_angle_2 = cone_angle_from_teeth(n1, n2)
    gear1 = herringbone_bevel(n1, cone_angle_1, PI / 4)
    gear2 = herringbone_bevel(n2, cone_angle_2, -PI / 4)
    gear2.placement = BevelMesh(gear1, gear2).mating_placement(direction=RIGHT)

    # the stations of the width law include the apex of the herringbone
    return tuple(
        build_part(gear, placement_sampling(gear, gear.width_law.stations))
        for gear in (gear1, gear2)
    )


if __name__ == "__main__":
    set_port(3939)
    # default deviation is 0.1, default angular tolerance is 0.2.
    # Lower values result in higher resulution.
    show(bevel_gear(), deviation=0.05, angular_tolerance=0.1)
