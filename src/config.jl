"""
    DEFAULT_LENGTH

Default length scale to fill `VoronoiCell` geometric tolerances.
"""
const DEFAULT_LENGTH = 1000.0

"""
    OPT_PART_PER_BLOCK

Default particles per block to aim for when populating a container object from an array.
"""
const OPT_PART_PER_BLOCK = 5.6 # from Voro++

"""
    DEFAULT_FACE_TOL

Default tolerance for planarity check on `VoronoiFaces` and `Polygon`.
"""
const DEFAULT_FACE_TOL = 1e-9  # conservative default for standalone polygons
