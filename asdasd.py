from py_gearworks import *
from build123d import export_step

gear_pair = SpurGearPair(number_of_teeth=(12, 25), module=1.2, width=5)
gear_part_1, gear_part_2 = gear_pair.build_parts()
export_step(gear_part_1, "gear1.step")
export_step(gear_part_2, "gear2.step")
