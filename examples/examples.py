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
    m = 1
    gear1 = HelicalGear(
        number_of_teeth=13,
        module=m,
        helix_angle=PI / 6,
        height=10,
        profile_shift=0.3,
        herringbone=True,
    )
    rack1 = HelicalRack(
        number_of_teeth=41,
        module=m,
        helix_angle=PI / 6,
        height=12,
        herringbone=True,
    )
    # racks can mesh to gears, but gears can't (yet) mesh to racks
    # axial offset used to center the rack, adjust for different heights (10 vs 12)
    # automatic alignment of herringbone geometry is not supported yet
    rack1.mesh_to(gear1, target_dir=RIGHT, axial_offset=-1)

    gear2 = SpurGear(number_of_teeth=20, module=m, height=10, backlash=0.05)
    gear2.center = LEFT * 150
    rack2 = InvoluteRack(number_of_teeth=40, module=m, height=14, backlash=0.05)
    # offset parameter moves the rack further along
    # axial offset shifts rack relative to gear's axial direction
    rack2.mesh_to(
        gear2, target_dir=RIGHT, offset=0, backlash=0.2, angle_bias=1, axial_offset=-2
    )

    gear_part_1 = gear1.build_part()
    rack_part_1 = rack1.build_part()
    gear_part_2 = gear2.build_part()
    rack_part_2 = rack2.build_part()
    return (gear_part_1, rack_part_1, gear_part_2, rack_part_2)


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


def helical_gears():
    # a test of helical gears meshing with different helix angles
    # z_anchor=0.5 places the gear symmetrically on the XY plane, makes meshing easier
    helix_angle = 30 * PI / 180
    start = time.time()
    gear0 = HelicalGear(number_of_teeth=12, helix_angle=0, height=15, z_anchor=0.5)
    gear1 = HelicalGear(
        number_of_teeth=12, helix_angle=helix_angle, height=15, z_anchor=0.5
    )
    gear2 = HelicalGear(number_of_teeth=24, helix_angle=0, height=15, z_anchor=0.5)
    gear3 = HelicalGear(
        number_of_teeth=12, helix_angle=helix_angle, height=15, z_anchor=0.5
    )
    gear4 = HelicalGear(
        number_of_teeth=24, helix_angle=helix_angle, height=15, z_anchor=0.5
    )
    gear1.mesh_to(gear2, target_dir=LEFT)
    gear0.mesh_to(gear1, target_dir=LEFT)
    gear3.mesh_to(gear2, target_dir=RIGHT)
    gear4.mesh_to(gear3, target_dir=RIGHT)
    gear_part_0 = gear0.build_part()
    gear_part_1 = gear1.build_part()
    gear_part_2 = gear2.build_part()
    gear_part_3 = gear3.build_part()
    gear_part_4 = gear4.build_part()
    print(f"gear build time: {time.time() - start}")
    return [gear_part_0, gear_part_1, gear_part_2, gear_part_3, gear_part_4]


def worm_approx():
    # this example is stressing the helical gear geometry a bit, and approximates
    # a worm drive
    gear0 = HelicalGear(
        number_of_teeth=3, helix_angle=PI / 2 * 0.85, height=20, z_anchor=0.5
    )
    gear1 = HelicalGear(
        number_of_teeth=45, helix_angle=PI / 2 * 0.15, height=10, z_anchor=0.5
    )
    gear0.mesh_to(gear1, target_dir=RIGHT)
    gear_part_0 = gear0.build_part()
    gear_part_1 = gear1.build_part()
    return [gear_part_0, gear_part_1]


def planetary_helical_gear():
    m = 2

    planetset = HelicalPlanetarySet(
        number_of_teeth=(8, 33, 78),
        module=m,
        width=15,
        helix_angle=15 * PI / 180,
        profile_shift=(0.8, 0.6, 0.0),
        bias=1,
        backlash=0.1,
    )

    print(
        f"Backlash of planet ring: {planetset.planet_ring.backlash.along_line_of_action}"
    )
    print(
        f"Backlash of planet sun: {planetset.sun_planet.backlash.along_line_of_action}"
    )

    gears = planetset.build_parts()
    return gears

    # # this example is for playing around with planetary gearsets
    # # PlanetaryGearset class can adjust positioning of planets for any tooth number
    # # due to involute geometry, profile shifting is possible to some extent,
    # # and the number of teeth on planets don't necessarily need to align with radius constraints

    # n_ring = 105
    # n_sun = 10

    # # total profile shifts have to follow:
    # # shift_sun + 2*shift_planet - shift_ring = -shift_tooth
    # # e.g. shift_tooth = -1 means 1 planet is 1 tooth smaller which needs to be covered by profile shifts
    # shift_tooth = np.mod(n_ring - n_sun, 2) * 0.5 - 2
    # shift_sun = 0.5
    # shift_ring = -0.3
    # n_planet = int(np.floor((n_ring - n_sun) / 2 + shift_tooth))
    # shift_planet = (-shift_tooth - shift_sun + shift_ring) / 2
    # beta = 15 * PI / 180
    # herringbone = True

    # height = 15
    # # this hacky correction needs a better treatment later
    # angle_correction = PI / n_ring * ((n_planet + 1) % 2)

    # gearset = PlanetaryGearset(n_sun, n_ring, n_planet, 1)
    # gearset.num_planets = gearset.max_num_planets(addendum_ratio=1.1 + shift_planet)

    # gear_ring = HelicalRingGear(
    #     number_of_teeth=n_ring,
    #     module=m,
    #     height=height,
    #     helix_angle=beta,
    #     angle=angle_correction,
    #     herringbone=herringbone,
    #     profile_shift=shift_ring,
    # )
    # gear_sun = HelicalGear(
    #     number_of_teeth=n_sun,
    #     module=m,
    #     height=height,
    #     helix_angle=-beta,
    #     herringbone=herringbone,
    #     profile_shift=shift_sun,
    # )
    # gear_planet1 = HelicalGear(
    #     number_of_teeth=n_planet,
    #     module=m,
    #     height=height,
    #     helix_angle=beta,
    #     herringbone=herringbone,
    #     profile_shift=shift_planet,
    # )

    # # when number of teeth on ring and sun are not divisible by number of planets,
    # # the planets will not be perfectly evenly distributed
    # # this functions returns the best possible distribution of planets
    # angles = gearset.get_planet_angles_distributed()

    # start = time.time()
    # planets_cad = []
    # for i in range(gearset.num_planets):
    #     gear_planet1.mesh_to(gear_sun, target_dir=rotate_vector(RIGHT, angles[i]))
    #     planets_cad.append(gear_planet1.build_part())
    # gear_sun_cad = gear_sun.build_part()
    # gear_ring_cad = gear_ring.build_part()
    # print(f"gear build time: {time.time() - start}")

    # return (
    #     gear_ring_cad,
    #     gear_sun_cad,
    #     *planets_cad,
    # )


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


def bevel_chain():
    # This example is meant to showcase and test the mesh_to function for bevel gears.
    gear = BevelGear(
        number_of_teeth=10,
        cone_angle=PI / 4,
        profile_shift=0.0,
        height=5,
        module=1.5,
    )
    n_gears = 6
    gears = [gear.copy() for i in range(n_gears)]
    angles = np.linspace(0, PI, n_gears)
    for i in range(1, n_gears):
        gears[i].mesh_to(gears[i - 1], target_dir=rotate_vector(RIGHT, angles[i]))
    gear_parts = [gear.build_part() for gear in gears]
    return gear_parts


def fishbone_bevels():
    # This example was meant to stress the library a bit, and to generate
    # interlocking bevel gears. In theory it should be possible to design them in a way
    # that they form a 'ball' that mechanically locks together.
    #
    # It is a bit slow to build the gear so time measurements are thrown in here
    start = time.time()

    num_teeth = 9
    # module
    m = 1
    # half cone angle
    gamma = PI / 4
    beta = 0.65

    gear_base = Gear(
        z_vals=np.array([0, 2, 4]),
        tooth_param=GearToothParam(num_teeth=num_teeth),
        cone=ConicData(cone_angle=gamma * 2),
        module=m,
    )

    gear_base.shape_recipe.limits.h_a = 1.0
    gear_base.shape_recipe.limits.h_d = 1.1
    gear_base.shape_recipe.limits.h_o = 1.6
    gear_base.shape_recipe.fillet.tip_reduction = 0.0
    gear_base.shape_recipe.fillet.tip_fillet = 0.1
    gear_base.shape_recipe.transform.angle = lambda z: np.abs(z - 2) * beta

    tooth_generator = InvoluteUndercutTooth(
        pressure_angle=35 * PI / 180,
        pitch_radius=gear_base.shape_recipe.tooth_generator.pitch_radius,
        pitch_intersect_angle=gear_base.shape_recipe.tooth_generator.pitch_intersect_angle,
        cone_angle=gamma * 2,
        ref_limits=gear_base.shape_recipe.limits,
        pitch_angle=gear_base.pitch_angle,
    )

    gear_base.shape_recipe.tooth_generator = tooth_generator

    gear_cad = GearBuilder(
        gear=gear_base,
        n_points_vert=4,
        n_points_hz=4,
        oversampling_ratio=2.5,
    )

    print(f"gear build time: {time.time() - start}")

    gear2 = gear_base.copy()
    gear2.mesh_to(gear_base, target_dir=rotate_vector(RIGHT, 0))
    gear3 = gear_base.copy()
    gear3.mesh_to(
        gear_base,
        target_dir=rotate_vector(
            RIGHT,
            np.round(2 * PI / 3 / gear_base.pitch_angle) * gear_base.pitch_angle,
        ),
    )
    gear4 = gear_base.copy()
    gear4.mesh_to(
        gear_base,
        target_dir=rotate_vector(
            RIGHT, np.round(4 * PI / 3 / gear_base.pitch_angle) * gear_base.pitch_angle
        ),
    )

    solid1 = gear_cad.part_transformed
    solid2 = apply_transform_part(gear_cad.solid.mirror(Plane.XZ), gear2.transform)
    solid3 = apply_transform_part(gear_cad.solid.mirror(Plane.XZ), gear3.transform)
    solid4 = apply_transform_part(gear_cad.solid.mirror(Plane.XZ), gear4.transform)
    solid5 = solid1.rotate(Axis((0, 0, gear_base.center_sphere[2]), (0, 1, 0)), 180)
    # export_step(solid1,"fishbone_bevel_left.step")
    # solid1b = solid1.mirror(Plane.XZ)
    # export_step(solid1b,"fishbone_bevel_right.step")
    return (solid1, solid2, solid3, solid4, solid5)


def cycloid_gear():
    # The cycloid coefficients determine the radius of the rolling circle
    # relative to the pitch circle.
    # The inside coefficient of 0.5 means the rolling circle is half the pitch circle.
    # This is special for cycloidal gears, for an insider rolling circle with half the
    # radius results in a straight line.
    gear1 = CycloidGear(
        number_of_teeth=12,
        inside_cycloid_coefficient=0.5,
        height=4,
    )
    gear2 = CycloidGear(
        number_of_teeth=22,
        inside_cycloid_coefficient=0.5,
        height=4,
    )
    # Cycloid gears need to have the same rolling radii to mesh properly.
    # This function adapts the outside rolling circle of both gears to match.
    gear1.adapt_cycloid_radii(gear2)
    gear1.mesh_to(gear2, target_dir=UP)
    gear_part_1 = gear1.build_part()
    gear_part_2 = gear2.build_part()
    return (gear_part_1, gear_part_2)


def cycloid_drive():
    # This is a kind of experimental setup to test cycloids when the
    # addendum / dedendum limits cannot apply and the teeth are entirely cycloid curves.
    n = 17
    diff = 1
    beta = 3 * PI / 8 * 1
    h = 30
    c1 = 1 / 2 / (n - diff)
    c2 = 1 / 2 / (n)
    gear1 = CycloidGear(
        number_of_teeth=n - diff,
        inside_cycloid_coefficient=c1,
        outside_cycloid_coefficient=c1,
        tip_truncation=0.0,
        addendum_coefficient=c1 * n * 1.25,
        dedendum_coefficient=c1 * n * 1.25,
        cone_angle=0 * PI / 2,
        height=h,
        helix_angle=beta,
    )
    gear2 = CycloidGear(
        number_of_teeth=n,
        module=1.000,  # adding a little bit of clearance
        inside_cycloid_coefficient=c2,
        outside_cycloid_coefficient=c2,
        addendum_coefficient=c2 * n * 1.25,
        dedendum_coefficient=c2 * n * 1.25,
        tip_truncation=0.0,
        cone_angle=0 * PI / 2,
        inside_teeth=True,
        height=h,
        helix_angle=beta,
    )
    gear2.adapt_cycloid_radii(gear1)
    gear2.mesh_to(gear1, target_dir=RIGHT)
    gear_part_1 = gear1.build_part()
    gear_part_2 = gear2.build_part()
    return (gear_part_1, gear_part_2)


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
    show(planetary_helical_gear(), deviation=0.05, angular_tolerance=0.1)
