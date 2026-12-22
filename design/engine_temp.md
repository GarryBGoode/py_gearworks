Gear
- Answers questions about geometry of 3D Gear

GearSection
- Answers questions about geometry of 2D Gear (gear-section)

Gear = GearSection * Sweep according to WidthLaw


New conventions:
Unit-frame: lowest level, conventional reference frame
- Reference toot (tooth index 0) lies on origin
    - reference pitch-point on origin
    - addendum, dedendum is measured relative to this zero
- Y aligns with local pitch direction
- rotation center is to the left (-X) for normal gears
- rotation center is to the right (+X) for inside-ring gears
- inside ring tooth also lies on origin
- inside ring is defined by negative Bend (negative curvature)
- cone axis parallel to Z
- favor positive rotation
- reference profile
    - tooth starts with primary flank
        - on standard gear it's below x axis, starts at dedendum and goes to addendum
    - addendum arc
    - secondary flank
        - goes from addendum to dedendum
    - dedendum arc
    - inside-ring
        - primary tooth starts below X axis, propagates in roughly Y direction, but bends the other way
        - negative curvature then results in negative rotation angle
    - rack
        - ref tooth on origin, teeth go +Y
- continuous profile range (concept, not sure)
    - if ToothRange is [0,3], actual tooth curve (returned for upper layers for further prcessing) starts on x axis at around addendum height, repeats 3 times
        - curve sequence is more like... primary flank omitted, starts with addendum, then secondary, etc.
    - to get the standard tooth profile, ToothRange might need to be [-0.25,0.75] (actual value depends on flank geometry)
    - default tooth range might be [-0.5, +0.5]: tooth + 2x half dedendum-arc
    - issue this wants to solve: 
        - rack is clipped on a tooth or a gap? Do we add extra dedendum-gaps on both ends? 
        - Partial gear: clipped on tooth or gap? If gear is to be completed to circle, filler is addendum or dedendum arc? Same or different for inside-ring?
        - need flexibility on where exactly, what phase the incomplete gear starts and ends
    - issues...
        - reference profile is detached from returned boundary
        - might need helper, adjuster to put range limit exactly on root transition
            - however, if ToothRange describes tooth-count, it probably shouldn't change with WidthLaw
            - but e.g. undercut-to-dedendum point will slightly change with lead crowning
            - if limit is put on addendum/dedendum arc mid point, e.g. range [-0.5, +0.5]
                - need to avoid cutting arcs in half, results in unnecessary seam in CAD conversion
                - perhaps we need some post-processing utility for that 

unit gear frame: still module=1, but centered on gear-axis.

- Bend class
    - Represents curvature of gear
    - A bit of an inconvenient but foundational base class
    - Bend must be the same for Gear and all GearSections of Gear
        - possible issue: gamma might vary with GearSection, so Bend doesn't contain gamma
        - if Bend doesn't contain gamma, Bend can't exactly own gear-coordinate transform xyz->hpv cause the tilt depends on gamma
    - Bend.curvature: key parameter
        - value: 2/curvature
            - similar to tooth count, but can be 13.5 and -20, so non-integer and negative too
        - radius = 1/curvature (if not 0)
            - rack: curvature == 0
        - center: point = [-radius, 0,0] or [0,0,0]
        - pitch angle: pi*curvature
        - standard transform
            - shift origin to gear-center if not rack
            - do-nothing on rack
        - motion(1)
            - return a transform that moves exactly 1 tooth unit in unit-frame
        - gearmotion(1)
            - same as motion(1) but in unit gear frame
        - if curvature==0: rack
        - if curvature<0: inside-ring
        - check for complete gear
            - n_teeth == |value| (or at least within DELTA...)

- ToothRange class
    - upper and lower limit of teeth for patterning
    - or possibly lower limit + span, so that span can be checked to be whole number more easily, upper limit is a @property then



- Placement class
    - or perhaps Location, taken from build123d?
    - yaw, pitch, roll + translate x y z
    - in WidthLaw, only allowed yaw and z

- Scaling
    - uniform: basic case
    - scaling centered on gear-center, not cone apex (keep cone independent)
    - Scale + Placement convention
        - first scale, then rotate, then move


- Gear Domain
    - Answers question about gear's geometric nature in gear-unit space
    - Preferably all things, properties that are independent of actual tooth side geometry
        - contains or references
            - Bend
            - ToothRange
        - contains
            - h_a, h_d, h_o
            - gamma
        - does:
            - xyz to h,p,v
                - v is the normal direction out of surface
                    - almost the same as w, but w is normalized [0,1]
                - check possible for |v|<DELTA
            - h,p to xyz
            - phase query (probably the same as xyz-to-h,p and just mod-p)
        - Protocol
            - hpv_to_xyz()
                - in-surface checker
            - xyz_to_hpv()
            - curve generators for
                - pitch curve, addendum, dedendum, otherside
                    - full range
                    - 1-tooth range
                - endcap?
                    - lines that terminate rack or incomplete gear-arc
                - close-plug?
                    - arc that completes circle for incomplete gear
                    - not applicable to racks so maybe leave this out
            - unit-tooth-transform (Pattern Transform)
                - a method that moves 1 tooth over, applicable in xyz unit-space
            - phase_query()



- GearSection
    - Domain
    - Placement + Scale
        - Separate or combined (affine)?
        - conversions between user-space and unit-space
    - Tooth side generator
        - tooth flank generator (involute, cycloid, cut-sim)
        - fillet, chamfer params
            - these are modifiers for tooth side
    - Functions
        - generate profile
            - trim profile
                - h,p aware for deciding which areas to keep
            - apply mods: fillet / chamfer
            - generate profile elements and variants
                - full boundardy
                - 1 tooth unit
                - enclosed tooth unit with outside element
                - enclosed rack / partial gear profile with closing elements
        - Domain apis
            - Domain * Placement-Scale
            - all kinds of stuff Domain does, converted to normal (user?) space
- Gear
    - GearSection
        - Default gear section to be modified
    - Bend, ToothRange
        - copied or referenced common source of truth, has to be same for all sections
        - frozen dataclass?
    - Placement + Scale
        - independent of section, applies to whole gear
    - WidthLaw
        - modifiers of parameters in GearSection
    - Body
        - end-slice spec
        - w stations
            - not for fitting tweens, but for e.g. herringbone mid-station
            - places of topology change or sharp change in geometry
    - spec
        - parameters that drive the other stuff
        - Maybe core Gear does not need spec, but descendants implement it, such as SpurGear?
            - the native language of Gear is Bend, ToothRange, ToothSide generator that brings its own parameters
            - spec would be parameters that come from gear definition (tooth count, inside-ring type, etc.)