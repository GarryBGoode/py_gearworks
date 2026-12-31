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
from py_gearworks.engine import Placement
from py_gearworks.pairs import (
    BevelGearPair,
    CycloidGearPair,
    HelicalGearPair,
    HelicalRackPair,
    SpurGearPair,
    SpurRackPair,
    SpurRingPair,
)
from py_gearworks.pairs.planetary import HelicalPlanetarySet
from ocp_vscode import show, set_port
import time
import logging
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
        fixed="rack",  # rack is fixed, middle tooth on x axis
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
        fixed="pinion",  # pinion is fixed, rack moves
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
    gear1, gear2 = pair.build_parts()
    return gear1, gear2


def spur_gear_backlash():
    module = 4
    backlash = 0.1

    # backlash assigned to tooth width
    # half of it to gear_1, half to gear_2
    gear_1 = SpurGear(
        number_of_teeth=7,
        module=module,
        profile_shift=0.7,
        height=5,
        backlash=backlash / 2,
    )
    gear_2 = SpurGear(
        number_of_teeth=25,
        module=module,
        profile_shift=0.3,
        height=5,
        backlash=backlash / 2,
    )
    # mesh gears together with backlash consideration
    # when no backlash parameter is given here,
    # the sum of the gear backlash values will be used
    gear_2.mesh_to(gear_1, target_dir=RIGHT, angle_bias=1.0)
    print(
        f"Center distance with backlash: {np.linalg.norm(gear_2.center - gear_1.center)}"
    )

    gear_part_1 = gear_1.build_part()
    gear_part_2 = gear_2.build_part()

    # move gear_1
    gear_1.center = DOWN * gear_2.addendum_radius * 2
    # update mesh, with zero backlash this time
    gear_2.mesh_to(gear_1, target_dir=RIGHT, backlash=0.0, angle_bias=1.0)
    print(
        f"Center distance without backlash: {np.linalg.norm(gear_2.center - gear_1.center)}"
    )

    gear_part_21 = gear_1.build_part()
    gear_part_22 = gear_2.build_part()

    return (
        gear_part_1,
        gear_part_2,
        gear_part_21,
        gear_part_22,
    )


def mesh_offsets():
    # this example tests the mesh_to() function with different axial offsets
    # the key question is if angular adjustment due to helix angle is correct

    gear0 = HelicalGear(number_of_teeth=12, helix_angle=PI / 4, height=50, z_anchor=0.5)
    gear1 = HelicalGear(number_of_teeth=16, helix_angle=-PI / 4, height=5, z_anchor=0.5)
    gear2 = HelicalGear(number_of_teeth=8, helix_angle=-PI / 4, height=5, z_anchor=0.5)
    gear3 = HelicalGear(number_of_teeth=20, helix_angle=-PI / 4, height=5, z_anchor=0.5)
    gear4 = HelicalRingGear(
        number_of_teeth=50, helix_angle=PI / 4, height=5, z_anchor=0.5
    )

    gear1.mesh_to(
        gear0, target_dir=LEFT, axial_offset=-25 + 2.5, backlash=0.1, angle_bias=-1
    )
    gear2.mesh_to(gear0, target_dir=RIGHT, axial_offset=5, backlash=0.1, angle_bias=-1)
    gear3.mesh_to(gear0, target_dir=UP, axial_offset=20, backlash=0.1, angle_bias=-1)
    gear4.mesh_to(
        gear0, target_dir=RIGHT, axial_offset=-25 + 2.5, backlash=0.1, angle_bias=-1
    )

    gear_part_0 = gear0.build_part()
    gear_part_1 = gear1.build_part()
    gear_part_2 = gear2.build_part()
    gear_part_3 = gear3.build_part()
    gear_part_4 = gear4.build_part()
    return [gear_part_0, gear_part_1, gear_part_2, gear_part_3, gear_part_4]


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
    return (gear_part_1, gear_part_2, pair.build_contact_curves(0).compound())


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
    n1 = 6 * 11
    n2 = 6
    height = 10

    gamma = np.arctan2(n1, n2)
    gamma2 = np.pi / 2 - gamma
    gear1 = CycloidGear(
        number_of_teeth=n1,
        height=height,
        cone_angle=gamma * 2,
        inside_cycloid_coefficient=1 / n1 / 2,
        outside_cycloid_coefficient=1 / n1 / 2,
        addendum_coefficient=4,
        dedendum_coefficient=4,
        helix_angle=PI / 4,
        tip_truncation=0,
        herringbone=True,
    )
    gear2 = CycloidGear(
        number_of_teeth=n2,
        height=height,
        cone_angle=gamma2 * 2,
        inside_cycloid_coefficient=1 / n2 / 2,
        outside_cycloid_coefficient=1 / n2 / 2,
        addendum_coefficient=4,
        dedendum_coefficient=4,
        helix_angle=-PI / 4,
        tip_truncation=0,
        herringbone=True,
    )

    gear2.adapt_cycloid_radii(gear1)

    gear2.mesh_to(gear1, target_dir=RIGHT)

    gear_part_2 = gear2.build_part()
    gear_part_1 = gear1.build_part()

    return (gear_part_1, gear_part_2)


if __name__ == "__main__":
    set_port(3939)
    # default deviation is 0.1, default angular tolerance is 0.2.
    # Lower values result in higher resulution.
    show(gear_and_ring(), deviation=0.05, angular_tolerance=0.1)
