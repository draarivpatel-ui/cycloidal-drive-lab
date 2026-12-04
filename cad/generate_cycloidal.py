#!/usr/bin/env python3
"""Generate watertight binary STL files for a verified 10:1 cycloidal reducer.

The generator uses only the Python standard library.  It writes four printable
solids and a dimensions.json audit file beside this script.  All dimensions are
in millimetres.  The cycloidal disk profile is the inward normal offset of the
exact epitrochoid traced in the disk frame by the stationary ring-pin centers.
"""

import json
import math
import struct
from pathlib import Path

TAU = math.tau if hasattr(math, 'tau') else math.pi * 2.0
ROOT = Path(__file__).resolve().parent
EPS = 1.0e-12


def canonicalize_json(value):
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError('dimensions.json cannot contain a non-finite float')
        return float(format(value, '.12g'))
    if isinstance(value, list):
        return [canonicalize_json(item) for item in value]
    if isinstance(value, tuple):
        return [canonicalize_json(item) for item in value]
    if isinstance(value, dict):
        return dict((key, canonicalize_json(item)) for key, item in value.items())
    return value

# Verified reducer mathematics.
N_PINS = 11
N_LOBES = N_PINS - 1
RING_PITCH_RADIUS_MM = 36.0
RING_PIN_RADIUS_MM = 3.0
ECCENTRICITY_MM = 2.0
PIN_TO_LOBE_CLEARANCE_MM = 0.25
PROFILE_SAMPLES = 1440

# Print-fit and output-pin geometry.
OUTPUT_PIN_COUNT = 5
OUTPUT_PIN_DIAMETER_MM = 6.0
OUTPUT_PIN_RADIUS_MM = OUTPUT_PIN_DIAMETER_MM / 2.0
OUTPUT_PIN_ORBIT_RADIUS_MM = 20.0
OUTPUT_BORE_EXTRA_DIAMETER_MM = 0.30
OUTPUT_BORE_IDEAL_DIAMETER_MM = OUTPUT_PIN_DIAMETER_MM + 2.0 * ECCENTRICITY_MM + OUTPUT_BORE_EXTRA_DIAMETER_MM
OUTPUT_BORE_IDEAL_RADIUS_MM = OUTPUT_BORE_IDEAL_DIAMETER_MM / 2.0
CAM_RADIUS_MM = 8.0
CENTRAL_BORE_DIAMETRAL_CLEARANCE_MM = 0.25
CENTRAL_BORE_IDEAL_RADIUS_MM = CAM_RADIUS_MM + CENTRAL_BORE_DIAMETRAL_CLEARANCE_MM / 2.0
BORE_SEGMENTS = 72
INSCRIBED_BORE_COMPENSATION = 1.0 / math.cos(math.pi / BORE_SEGMENTS)
OUTPUT_BORE_POLYGON_RADIUS_MM = OUTPUT_BORE_IDEAL_RADIUS_MM * INSCRIBED_BORE_COMPENSATION
CENTRAL_BORE_POLYGON_RADIUS_MM = CENTRAL_BORE_IDEAL_RADIUS_MM * INSCRIBED_BORE_COMPENSATION

# Part heights and housing dimensions.
DISK_THICKNESS_MM = 5.0
HOUSING_FLOOR_THICKNESS_MM = 2.0
HOUSING_HEIGHT_MM = 9.0
HOUSING_OUTER_RADIUS_MM = 46.0
HOUSING_CAVITY_RADIUS_MM = RING_PITCH_RADIUS_MM + RING_PIN_RADIUS_MM + 1.20
HOUSING_CENTER_BORE_RADIUS_MM = 5.25
HOUSING_LOOP_SAMPLES = 512
HOUSING_PIN_SEGMENTS = 48

CARRIER_PLATE_THICKNESS_MM = 4.0
CARRIER_PIN_HEIGHT_MM = 8.0
CARRIER_OUTER_RADIUS_MM = 44.0
CARRIER_CENTER_CLEARANCE_RADIUS_MM = 10.75
CARRIER_SPACER_INNER_RADIUS_MM = 41.0
CARRIER_SPACER_HEIGHT_MM = 1.5
CARRIER_LOOP_SAMPLES = 192
CARRIER_PIN_SEGMENTS = 72

SHAFT_RADIUS_MM = 5.0
SHAFT_LOWER_HEIGHT_MM = 1.6
CAM_HEIGHT_MM = 6.0
CAM_TO_SHAFT_TRANSITION_HEIGHT_MM = 6.0
SHAFT_NECK_STRAIGHT_HEIGHT_MM = 2.0
DIAL_HEIGHT_MM = 6.0
ROUND_LOOP_SEGMENTS = 144
CAM_LOOP_SEGMENTS = 144
DIAL_LOOP_SEGMENTS = 144


def signed_area(points):
    total = 0.0
    for index, point in enumerate(points):
        following = points[(index + 1) % len(points)]
        total += point[0] * following[1] - following[0] * point[1]
    return total * 0.5


def subtract3(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def cross3(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def normal_for(a, b, c):
    normal = cross3(subtract3(b, a), subtract3(c, a))
    length = math.sqrt(normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2])
    if length <= 0.0:
        raise ValueError('zero-length triangle normal')
    return (normal[0] / length, normal[1] / length, normal[2] / length)


# The planar triangulator below is a compact adaptation of the ear slicing
# method popularized by the ISC-licensed mapbox earcut library.  It is included
# here so the generator remains self-contained and uses only the Python standard
# library.  The input loops produced above are clean, non-intersecting, and
# oriented: outer CCW, holes clockwise.
class TriNode(object):
    __slots__ = ('index', 'x', 'y', 'prev', 'next', 'steiner')

    def __init__(self, index, x, y):
        self.index = index
        self.x = x
        self.y = y
        self.prev = None
        self.next = None
        self.steiner = False


def insert_node(index, x, y, last):
    node = TriNode(index, x, y)
    if last is None:
        node.prev = node
        node.next = node
    else:
        node.next = last.next
        node.prev = last
        last.next.prev = node
        last.next = node
    return node


def remove_node(node):
    node.next.prev = node.prev
    node.prev.next = node.next


def linked_ring(points, start, end):
    if end - start < 3:
        return None
    last = None
    # Loops are authored in the required orientation already: the outer plate
    # boundary is CCW and pivot bore loops are clockwise.  Preserve that ordering.
    for index in range(start, end):
        point = points[index]
        last = insert_node(index, point[0], point[1], last)
    if last is not None and same_node_point(last, last.next):
        remove_node(last)
        last = last.next
    return last


def ear_area(p, q, r):
    # Negative for a counter-clockwise triangle; this is the orientation
    # convention used by the ear slicing recurrence below.
    return (q.y - p.y) * (r.x - q.x) - (q.x - p.x) * (r.y - q.y)


def same_node_point(a, b):
    return a.x == b.x and a.y == b.y


def filter_points(start, end=None):
    if start is None:
        return start
    if end is None:
        end = start
    node = start
    again = True
    while again or node != end:
        again = False
        if (not node.steiner and (same_node_point(node, node.next) or ear_area(node.prev, node, node.next) == 0.0)):
            remove_node(node)
            node = end = node.prev
            if node == node.next:
                return None
            again = True
        else:
            node = node.next
    return end


def point_in_ear_triangle(ax, ay, bx, by, cx, cy, px, py):
    return (
        (cx - px) * (ay - py) - (ax - px) * (cy - py) >= 0.0
        and (ax - px) * (by - py) - (bx - px) * (ay - py) >= 0.0
        and (bx - px) * (cy - py) - (cx - px) * (by - py) >= 0.0
    )


def is_ear(node):
    a = node.prev
    b = node
    c = node.next
    if ear_area(a, b, c) >= 0.0:
        return False
    scan = node.next.next
    while scan != node.prev:
        if (point_in_ear_triangle(a.x, a.y, b.x, b.y, c.x, c.y, scan.x, scan.y)
                and ear_area(scan.prev, scan, scan.next) >= 0.0):
            return False
        scan = scan.next
    return True


def earcut_linked(start, triangles, pass_number=0):
    if start is None:
        return
    ear = start
    stop = ear
    while ear.prev != ear.next:
        previous = ear.prev
        following = ear.next
        if is_ear(ear):
            triangles.append((previous.index, ear.index, following.index))
            remove_node(ear)
            ear = following.next
            stop = following.next
            continue
        ear = following
        if ear == stop:
            if pass_number == 0:
                earcut_linked(filter_points(ear), triangles, 1)
            elif pass_number == 1:
                ear = cure_local_intersections(ear, triangles)
                earcut_linked(ear, triangles, 2)
            elif pass_number == 2:
                split_earcut(ear, triangles)
            break


def segments_intersect(p1, q1, p2, q2):
    if (same_node_point(p1, q1) and same_node_point(p2, q2)) or (same_node_point(p1, q2) and same_node_point(p2, q1)):
        return True
    return ((ear_area(p1, q1, p2) > 0.0) != (ear_area(p1, q1, q2) > 0.0)
            and (ear_area(p2, q2, p1) > 0.0) != (ear_area(p2, q2, q1) > 0.0))


def locally_inside(a, b):
    if ear_area(a.prev, a, a.next) < 0.0:
        return ear_area(a, b, a.next) >= 0.0 and ear_area(a, a.prev, b) >= 0.0
    return ear_area(a, b, a.prev) < 0.0 or ear_area(a, a.next, b) < 0.0


def cure_local_intersections(start, triangles):
    node = start
    first = True
    while first or node != start:
        first = False
        a = node.prev
        b = node.next.next
        if (not same_node_point(a, b) and segments_intersect(a, node, node.next, b)
                and locally_inside(a, b) and locally_inside(b, a)):
            triangles.append((a.index, node.index, b.index))
            remove_node(node)
            remove_node(node.next)
            node = start = b
        node = node.next
    return node


def intersects_polygon(a, b):
    node = a
    first = True
    while first or node != a:
        first = False
        if (node.index != a.index and node.next.index != a.index
                and node.index != b.index and node.next.index != b.index
                and segments_intersect(node, node.next, a, b)):
            return True
        node = node.next
    return False


def middle_inside(a, b):
    node = a
    first = True
    inside = False
    px = (a.x + b.x) * 0.5
    py = (a.y + b.y) * 0.5
    while first or node != a:
        first = False
        if ((node.y > py) != (node.next.y > py)
                and px < (node.next.x - node.x) * (py - node.y) / (node.next.y - node.y) + node.x):
            inside = not inside
        node = node.next
    return inside


def valid_diagonal(a, b):
    return (a.next.index != b.index and a.prev.index != b.index
            and not intersects_polygon(a, b)
            and locally_inside(a, b) and locally_inside(b, a) and middle_inside(a, b))


def split_polygon(a, b):
    a2 = TriNode(a.index, a.x, a.y)
    b2 = TriNode(b.index, b.x, b.y)
    an = a.next
    bp = b.prev
    a.next = b
    b.prev = a
    a2.next = an
    an.prev = a2
    b2.next = a2
    a2.prev = b2
    bp.next = b2
    b2.prev = bp
    return b2


def split_earcut(start, triangles):
    a = start
    first_a = True
    while first_a or a != start:
        first_a = False
        b = a.next.next
        while b != a.prev:
            if a.index != b.index and valid_diagonal(a, b):
                c = split_polygon(a, b)
                a = filter_points(a, a.next)
                c = filter_points(c, c.next)
                earcut_linked(a, triangles)
                earcut_linked(c, triangles)
                return
            b = b.next
        a = a.next


def leftmost_node(start):
    node = start
    leftmost = start
    first = True
    while first or node != start:
        first = False
        if node.x < leftmost.x:
            leftmost = node
        node = node.next
    return leftmost


def find_hole_bridge(hole, outer_node):
    node = outer_node
    first = True
    hx = hole.x
    hy = hole.y
    qx = -float('inf')
    bridge = None
    while first or node != outer_node:
        first = False
        if hy <= node.y and hy >= node.next.y and node.next.y - node.y != 0.0:
            x = node.x + (hy - node.y) * (node.next.x - node.x) / (node.next.y - node.y)
            if x <= hx and x > qx:
                qx = x
                if x == hx:
                    if hy == node.y:
                        return node
                    if hy == node.next.y:
                        return node.next
                bridge = node if node.x < node.next.x else node.next
        node = node.next

    if bridge is None:
        return None
    if hx == qx:
        return bridge.prev

    stop = bridge
    mx = bridge.x
    my = bridge.y
    tangent_min = float('inf')
    node = bridge.next
    while node != stop:
        hx_or_qx = hx if hy < my else qx
        qx_or_hx = qx if hy < my else hx
        if (hx >= node.x and node.x >= mx
                and point_in_ear_triangle(hx_or_qx, hy, mx, my, qx_or_hx, hy, node.x, node.y)):
            tangent = abs(hy - node.y) / (hx - node.x)
            if (tangent < tangent_min or (tangent == tangent_min and node.x > bridge.x)) and locally_inside(node, hole):
                bridge = node
                tangent_min = tangent
        node = node.next
    return bridge


def eliminate_hole(hole, outer_node):
    bridge = find_hole_bridge(hole, outer_node)
    if bridge is not None:
        linked = split_polygon(bridge, hole)
        filter_points(linked, linked.next)


def eliminate_holes(points, hole_indices, outer_node):
    queue = []
    for position, start in enumerate(hole_indices):
        end = hole_indices[position + 1] if position + 1 < len(hole_indices) else len(points)
        hole_ring = linked_ring(points, start, end)
        if hole_ring == hole_ring.next:
            hole_ring.steiner = True
        queue.append(leftmost_node(hole_ring))
    queue.sort(key=lambda node: node.x)
    for hole in queue:
        eliminate_hole(hole, outer_node)
        outer_node = filter_points(outer_node, outer_node.next)
    return outer_node


def triangulate_face_with_holes(outer, holes):
    """Triangulate the oriented planar face without artificial overlapping slits."""
    points = list(outer)
    hole_indices = []
    for hole in holes:
        hole_indices.append(len(points))
        points.extend(hole['points'])
    outer_node = linked_ring(points, 0, len(outer))
    if outer_node is None:
        raise ValueError('outer plate loop cannot be linked for triangulation')
    if hole_indices:
        outer_node = eliminate_holes(points, hole_indices, outer_node)
    raw = []
    earcut_linked(outer_node, raw)
    if len(raw) != len(points) + 2 * len(hole_indices) - 2:
        raise ValueError('unexpected planar triangle count %d' % len(raw))

    expected_area = signed_area(outer) + sum(signed_area(hole['points']) for hole in holes)
    checked = []
    triangle_area = 0.0
    for a_index, b_index, c_index in raw:
        triangle_points = [points[a_index], points[b_index], points[c_index]]
        area = signed_area(triangle_points)
        if area < 0.0:
            b_index, c_index = c_index, b_index
            area = -area
        if area <= 1.0e-12:
            raise ValueError('ear triangulation emitted a degenerate planar triangle')
        triangle_area += area
        checked.append((a_index, b_index, c_index))
    if abs(triangle_area - expected_area) > max(1.0e-7, abs(expected_area) * 1.0e-9):
        raise ValueError('planar triangulation area mismatch: expected %.12f got %.12f' % (expected_area, triangle_area))
    return points, checked, expected_area

def add_triangle(triangles, a, b, c):
    normal = normal_for(a, b, c)
    if sum(component * component for component in normal) <= 0.0:
        raise ValueError('degenerate triangle')
    triangles.append((a, b, c))


def extrude_triangulated_face(planar_points, surface_triangles, outer, holes, thickness):
    triangles = []
    half = thickness / 2.0

    def point3(point, z):
        return (point[0], point[1], z)

    for a_index, b_index, c_index in surface_triangles:
        a2 = planar_points[a_index]
        b2 = planar_points[b_index]
        c2 = planar_points[c_index]
        add_triangle(triangles, point3(a2, half), point3(b2, half), point3(c2, half))
        add_triangle(triangles, point3(a2, -half), point3(c2, -half), point3(b2, -half))

    def add_side_wall(loop):
        count = len(loop)
        for index in range(count):
            following = (index + 1) % count
            b0 = point3(loop[index], -half)
            b1 = point3(loop[following], -half)
            t0 = point3(loop[index], half)
            t1 = point3(loop[following], half)
            add_triangle(triangles, b0, b1, t1)
            add_triangle(triangles, b0, t1, t0)

    # The outer loop is CCW.  Hole loops are already clockwise, so the same
    # local ordering correctly points their normals into the empty bore.
    add_side_wall(outer)
    for hole in holes:
        add_side_wall(hole['points'])
    return triangles



def write_binary_stl(path, triangles, header_text):
    count = len(triangles)
    header = header_text.encode('ascii')[:80].ljust(80, b' ')
    with path.open('wb') as output:
        output.write(header)
        output.write(struct.pack('<I', count))
        for a, b, c in triangles:
            normal = normal_for(a, b, c)
            output.write(struct.pack('<3f', *normal))
            output.write(struct.pack('<3f', *a))
            output.write(struct.pack('<3f', *b))
            output.write(struct.pack('<3f', *c))
            output.write(struct.pack('<H', 0))
    expected_bytes = 84 + count * 50
    if path.stat().st_size != expected_bytes:
        raise AssertionError('binary STL byte length mismatch for ' + path.name)
    return count


def mesh_volume(triangles):
    volume = 0.0
    for a, b, c in triangles:
        volume += (a[0] * (b[1] * c[2] - b[2] * c[1])
                   - a[1] * (b[0] * c[2] - b[2] * c[0])
                   + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6.0
    return volume



# ---------------------------------------------------------------------------
# Cycloidal-drive planar profiles and manifold solid builders
# ---------------------------------------------------------------------------


def polar(radius, angle):
    return (radius * math.cos(angle), radius * math.sin(angle))


def subtract2(a, b):
    return (a[0] - b[0], a[1] - b[1])


def cross2(a, b):
    return a[0] * b[1] - a[1] * b[0]


def distance2d(a, b):
    return math.hypot(a[0] - b[0], a[1] - b[1])


def rotate2(point, angle):
    c = math.cos(angle)
    s = math.sin(angle)
    return (point[0] * c - point[1] * s, point[0] * s + point[1] * c)


def regular_polygon_loop(center, radius, sides, start_angle=0.0, clockwise=False):
    direction = -1.0 if clockwise else 1.0
    points = []
    for index in range(sides):
        angle = start_angle + direction * TAU * index / sides
        points.append((center[0] + radius * math.cos(angle), center[1] + radius * math.sin(angle)))
    area = signed_area(points)
    if clockwise and area >= 0.0:
        raise ValueError('clockwise loop has the wrong orientation')
    if not clockwise and area <= 0.0:
        raise ValueError('counter-clockwise loop has the wrong orientation')
    return points


def circle_loop(center, radius, segments=ROUND_LOOP_SEGMENTS, start_angle=0.0, clockwise=False):
    return regular_polygon_loop(center, radius, segments, start_angle, clockwise)


def compensated_bore_loop(center, ideal_radius, segments=BORE_SEGMENTS, start_angle=0.0):
    circumradius = ideal_radius / math.cos(math.pi / segments)
    return {
        'points': regular_polygon_loop(center, circumradius, segments, start_angle, True),
        'ideal_radius_mm': ideal_radius,
        'polygon_circumradius_mm': circumradius,
        'segments': segments,
    }


def translate_triangles_z(triangles, dz):
    return [
        (
            (a[0], a[1], a[2] + dz),
            (b[0], b[1], b[2] + dz),
            (c[0], c[1], c[2] + dz),
        )
        for a, b, c in triangles
    ]


def add_planar_triangles(triangles, planar_points, surface_triangles, z, upward):
    for a_index, b_index, c_index in surface_triangles:
        a2 = planar_points[a_index]
        b2 = planar_points[b_index]
        c2 = planar_points[c_index]
        a = (a2[0], a2[1], z)
        b = (b2[0], b2[1], z)
        c = (c2[0], c2[1], z)
        if upward:
            add_triangle(triangles, a, b, c)
        else:
            add_triangle(triangles, a, c, b)


def add_simple_cap(triangles, loop, z, upward):
    planar_points, surface, _area = triangulate_face_with_holes(loop, [])
    add_planar_triangles(triangles, planar_points, surface, z, upward)
    return len(surface)


def add_holed_cap(triangles, outer, holes, z, upward):
    planar_points, surface, _area = triangulate_face_with_holes(outer, holes)
    add_planar_triangles(triangles, planar_points, surface, z, upward)
    return len(surface)


def add_side_wall(triangles, loop, z_bottom, z_top):
    """Add vertical walls.  CCW loops face outward; CW loops face into voids."""
    count = len(loop)
    for index in range(count):
        following = (index + 1) % count
        b0 = (loop[index][0], loop[index][1], z_bottom)
        b1 = (loop[following][0], loop[following][1], z_bottom)
        t0 = (loop[index][0], loop[index][1], z_top)
        t1 = (loop[following][0], loop[following][1], z_top)
        add_triangle(triangles, b0, b1, t1)
        add_triangle(triangles, b0, t1, t0)


def add_loft_wall(triangles, loop_bottom, z_bottom, loop_top, z_top):
    """Add a ruled wall between two equal-count CCW loops.

    The ordering matches add_side_wall, so a loop that expands upward produces
    the outward-and-downward surface needed for a support-free chamfered underside.
    """
    if len(loop_bottom) != len(loop_top):
        raise ValueError('lofted loops must have the same vertex count')
    count = len(loop_bottom)
    for index in range(count):
        following = (index + 1) % count
        b0 = (loop_bottom[index][0], loop_bottom[index][1], z_bottom)
        b1 = (loop_bottom[following][0], loop_bottom[following][1], z_bottom)
        t0 = (loop_top[index][0], loop_top[index][1], z_top)
        t1 = (loop_top[following][0], loop_top[following][1], z_top)
        add_triangle(triangles, b0, b1, t1)
        add_triangle(triangles, b0, t1, t0)


def extrude_face_zero_to_height(outer, holes, thickness):
    planar_points, surface, planar_area = triangulate_face_with_holes(outer, holes)
    triangles = extrude_triangulated_face(planar_points, surface, outer, holes, thickness)
    return translate_triangles_z(triangles, thickness / 2.0), planar_area, len(surface), len(planar_points)


# Exact cycloidal mathematics.  In the disk frame the center locus of one
# stationary pin is an epitrochoid.  Here t is input_angle / N_lobes:
#   x(t) = R cos(t) - e cos(N_pins t)
#   y(t) = R sin(t) - e sin(N_pins t)
# The printable disk is offset along the inward curve normal by r_p+clearance.

def cycloidal_base_point(t, ring_radius=RING_PITCH_RADIUS_MM,
                         eccentricity=ECCENTRICITY_MM, pin_count=N_PINS):
    return (
        ring_radius * math.cos(t) - eccentricity * math.cos(pin_count * t),
        ring_radius * math.sin(t) - eccentricity * math.sin(pin_count * t),
    )


def cycloidal_derivative(t, ring_radius=RING_PITCH_RADIUS_MM,
                         eccentricity=ECCENTRICITY_MM, pin_count=N_PINS):
    return (
        -ring_radius * math.sin(t) + eccentricity * pin_count * math.sin(pin_count * t),
        ring_radius * math.cos(t) - eccentricity * pin_count * math.cos(pin_count * t),
    )


def cycloidal_inward_normal(t, ring_radius=RING_PITCH_RADIUS_MM,
                            eccentricity=ECCENTRICITY_MM, pin_count=N_PINS):
    dx, dy = cycloidal_derivative(t, ring_radius, eccentricity, pin_count)
    length = math.hypot(dx, dy)
    if length <= EPS:
        raise ValueError('cycloidal center locus has a cusp; no valid normal')
    # For the CCW center locus at its rightmost point, (-dy, dx) points inward.
    return (-dy / length, dx / length)


def cycloidal_offset_point(t, ring_radius=RING_PITCH_RADIUS_MM,
                           eccentricity=ECCENTRICITY_MM, pin_count=N_PINS,
                           pin_radius=RING_PIN_RADIUS_MM,
                           clearance=PIN_TO_LOBE_CLEARANCE_MM):
    x, y = cycloidal_base_point(t, ring_radius, eccentricity, pin_count)
    nx, ny = cycloidal_inward_normal(t, ring_radius, eccentricity, pin_count)
    offset = pin_radius + clearance
    return (x + nx * offset, y + ny * offset)


def cycloidal_profile(samples=PROFILE_SAMPLES):
    if not ECCENTRICITY_MM * N_PINS < RING_PITCH_RADIUS_MM:
        raise ValueError('no-undercut condition failed: e * N_pins must be less than R')
    points = []
    for index in range(samples):
        points.append(cycloidal_offset_point(TAU * index / samples))
    if signed_area(points) <= 0.0:
        raise AssertionError('cycloidal disk profile is not counter-clockwise')
    return points


def output_bore_centers():
    return [polar(OUTPUT_PIN_ORBIT_RADIUS_MM, TAU * index / OUTPUT_PIN_COUNT)
            for index in range(OUTPUT_PIN_COUNT)]


def build_disk_mesh():
    outer = cycloidal_profile()
    central_hole = compensated_bore_loop((0.0, 0.0), CENTRAL_BORE_IDEAL_RADIUS_MM)
    holes = [central_hole]
    output_holes = []
    for center in output_bore_centers():
        hole = compensated_bore_loop(center, OUTPUT_BORE_IDEAL_RADIUS_MM)
        output_holes.append(hole)
        holes.append(hole)

    # Design-time separation checks keep the triangular face simple and printable.
    for center in output_bore_centers():
        center_radius = math.hypot(center[0], center[1])
        inner_edge = center_radius - OUTPUT_BORE_POLYGON_RADIUS_MM
        central_outer = CENTRAL_BORE_POLYGON_RADIUS_MM
        if inner_edge - central_outer < 3.0:
            raise AssertionError('output bore is too close to the central eccentric bore')
    min_outer_radius = min(math.hypot(point[0], point[1]) for point in outer)
    max_bore_outer = OUTPUT_PIN_ORBIT_RADIUS_MM + OUTPUT_BORE_POLYGON_RADIUS_MM
    if min_outer_radius - max_bore_outer < 3.0:
        raise AssertionError('output bore is too close to the cycloidal outer profile')

    triangles, planar_area, surface_count, planar_vertex_count = extrude_face_zero_to_height(
        outer, holes, DISK_THICKNESS_MM
    )
    radii = [math.hypot(point[0], point[1]) for point in outer]
    metadata = {
        'profile_points': len(outer),
        'min_radius_mm': min(radii),
        'max_radius_mm': max(radii),
        'planar_material_area_mm2': planar_area,
        'surface_triangles_per_cap': surface_count,
        'planar_vertices_total': planar_vertex_count,
        'central_bore': {
            'cam_radius_mm': CAM_RADIUS_MM,
            'ideal_inscribed_radius_mm': CENTRAL_BORE_IDEAL_RADIUS_MM,
            'ideal_inscribed_diameter_mm': CENTRAL_BORE_IDEAL_RADIUS_MM * 2.0,
            'polygon_circumradius_mm': CENTRAL_BORE_POLYGON_RADIUS_MM,
            'diametral_clearance_mm': CENTRAL_BORE_DIAMETRAL_CLEARANCE_MM,
            'segments': BORE_SEGMENTS,
        },
        'output_bores': {
            'count': OUTPUT_PIN_COUNT,
            'centers_mm': output_bore_centers(),
            'orbit_radius_mm': OUTPUT_PIN_ORBIT_RADIUS_MM,
            'pin_diameter_mm': OUTPUT_PIN_DIAMETER_MM,
            'ideal_inscribed_diameter_mm': OUTPUT_BORE_IDEAL_DIAMETER_MM,
            'ideal_inscribed_radius_mm': OUTPUT_BORE_IDEAL_RADIUS_MM,
            'diameter_formula': 'D_out_pin + 2e + 0.30 mm',
            'polygon_circumradius_mm': OUTPUT_BORE_POLYGON_RADIUS_MM,
            'segments': BORE_SEGMENTS,
        },
    }
    return triangles, metadata


def housing_outer_loop(samples=HOUSING_LOOP_SAMPLES):
    points = []
    for index in range(samples):
        angle = TAU * index / samples
        radius = (HOUSING_OUTER_RADIUS_MM
                  + 0.65 * math.cos(4.0 * angle)
                  + 0.20 * math.cos(8.0 * angle + 0.15))
        points.append(polar(radius, angle))
    if signed_area(points) <= 0.0:
        raise AssertionError('housing outer loop is not counter-clockwise')
    return points


def build_ring_housing_mesh():
    outer = housing_outer_loop()
    cavity_ccw = circle_loop((0.0, 0.0), HOUSING_CAVITY_RADIUS_MM, HOUSING_LOOP_SAMPLES)
    cavity_cw = list(reversed(cavity_ccw))
    center_bore_ccw = circle_loop((0.0, 0.0), HOUSING_CENTER_BORE_RADIUS_MM, HOUSING_PIN_SEGMENTS)
    center_bore_cw = list(reversed(center_bore_ccw))

    pin_centers = [polar(RING_PITCH_RADIUS_MM, TAU * index / N_PINS) for index in range(N_PINS)]
    pin_loops_ccw = [
        circle_loop(center, RING_PIN_RADIUS_MM, HOUSING_PIN_SEGMENTS, TAU * index / N_PINS)
        for index, center in enumerate(pin_centers)
    ]
    pin_holes_cw = [list(reversed(loop)) for loop in pin_loops_ccw]

    # Every pin must sit entirely inside the circular cavity and leave a small
    # visible gap to the stationary wall.  The floor below connects the posts.
    for center in pin_centers:
        pin_outer = math.hypot(center[0], center[1]) + RING_PIN_RADIUS_MM
        if HOUSING_CAVITY_RADIUS_MM - pin_outer < 0.75:
            raise AssertionError('ring pin is too close to the cavity wall')

    z0 = 0.0
    z_floor = HOUSING_FLOOR_THICKNESS_MM
    z_top = HOUSING_HEIGHT_MM
    triangles = []

    # Flat bottom face of the floor plate, pierced only by the central shaft bore.
    add_holed_cap(triangles, outer, [{'points': center_bore_cw}], z0, False)
    add_side_wall(triangles, outer, z0, z_top)
    add_side_wall(triangles, center_bore_cw, z0, z_floor)

    # Exposed floor of the cycloidal cavity: inside the cavity wall, outside
    # the center bore and outside all eleven stationary pin posts.
    floor_holes = [{'points': center_bore_cw}] + [{'points': loop} for loop in pin_holes_cw]
    add_holed_cap(triangles, cavity_ccw, floor_holes, z_floor, True)

    # Circular stationary cavity wall and the eleven independent circular pin posts.
    add_side_wall(triangles, cavity_cw, z_floor, z_top)
    for loop in pin_loops_ccw:
        add_side_wall(triangles, loop, z_floor, z_top)
        add_simple_cap(triangles, loop, z_top, True)

    # Top annular deck of the stationary ring.  The entire cavity remains open;
    # pin caps are separate coplanar islands inside that opening.
    add_holed_cap(triangles, outer, [{'points': cavity_cw}], z_top, True)

    radii = [math.hypot(point[0], point[1]) for point in outer]
    metadata = {
        'pin_count': N_PINS,
        'pin_centers_mm': pin_centers,
        'pin_radius_mm': RING_PIN_RADIUS_MM,
        'pin_diameter_mm': RING_PIN_RADIUS_MM * 2.0,
        'pin_height_above_floor_mm': z_top - z_floor,
        'floor_thickness_mm': HOUSING_FLOOR_THICKNESS_MM,
        'housing_height_mm': HOUSING_HEIGHT_MM,
        'cavity_radius_mm': HOUSING_CAVITY_RADIUS_MM,
        'center_bore_radius_mm': HOUSING_CENTER_BORE_RADIUS_MM,
        'outer_min_radius_mm': min(radii),
        'outer_max_radius_mm': max(radii),
        'pin_wall_gap_mm': HOUSING_CAVITY_RADIUS_MM - (RING_PITCH_RADIUS_MM + RING_PIN_RADIUS_MM),
    }
    return triangles, metadata


def carrier_outer_loop(samples=CARRIER_LOOP_SAMPLES):
    points = circle_loop((0.0, 0.0), CARRIER_OUTER_RADIUS_MM, samples)
    if signed_area(points) <= 0.0:
        raise AssertionError('output carrier outer loop is not counter-clockwise')
    return points


def build_output_carrier_mesh():
    outer = carrier_outer_loop()
    spacer_inner = circle_loop((0.0, 0.0), CARRIER_SPACER_INNER_RADIUS_MM, CARRIER_LOOP_SAMPLES)
    spacer_inner_cw = list(reversed(spacer_inner))
    center_hole = circle_loop((0.0, 0.0), CARRIER_CENTER_CLEARANCE_RADIUS_MM, CARRIER_PIN_SEGMENTS)
    center_hole_cw = list(reversed(center_hole))
    pin_centers = output_bore_centers()
    pin_loops = [
        circle_loop(center, OUTPUT_PIN_RADIUS_MM, CARRIER_PIN_SEGMENTS, TAU * index / OUTPUT_PIN_COUNT)
        for index, center in enumerate(pin_centers)
    ]
    pin_holes_cw = [{'points': list(reversed(loop))} for loop in pin_loops]

    if CARRIER_CENTER_CLEARANCE_RADIUS_MM >= OUTPUT_PIN_ORBIT_RADIUS_MM - OUTPUT_PIN_RADIUS_MM:
        raise AssertionError('carrier center clearance hole intersects the output-pin ring')
    if CARRIER_SPACER_INNER_RADIUS_MM <= OUTPUT_PIN_ORBIT_RADIUS_MM + OUTPUT_PIN_RADIUS_MM:
        raise AssertionError('carrier spacer ring intersects the output-pin ring')
    if CARRIER_SPACER_INNER_RADIUS_MM >= CARRIER_OUTER_RADIUS_MM:
        raise AssertionError('carrier spacer ring has no radial thickness')

    z0 = 0.0
    z_plate = CARRIER_PLATE_THICKNESS_MM
    z_spacer_top = z_plate + CARRIER_SPACER_HEIGHT_MM
    z_pin_top = z_plate + CARRIER_PIN_HEIGHT_MM

    triangles = []
    add_holed_cap(triangles, outer, [{'points': center_hole_cw}], z0, False)
    add_side_wall(triangles, outer, z0, z_spacer_top)
    add_side_wall(triangles, center_hole_cw, z0, z_plate)

    exposed_top_holes = [{'points': center_hole_cw}] + pin_holes_cw
    add_holed_cap(triangles, spacer_inner, exposed_top_holes, z_plate, True)
    for loop in pin_loops:
        add_side_wall(triangles, loop, z_plate, z_pin_top)
        add_simple_cap(triangles, loop, z_pin_top, True)

    add_side_wall(triangles, spacer_inner_cw, z_plate, z_spacer_top)
    add_holed_cap(triangles, outer, [{'points': spacer_inner_cw}], z_spacer_top, True)

    flip_reference_z_mm = HOUSING_HEIGHT_MM + z_spacer_top
    plate_underside_assembly_z_mm = flip_reference_z_mm - z_plate
    plate_top_assembly_z_mm = flip_reference_z_mm - z0
    pin_tip_assembly_z_mm = flip_reference_z_mm - z_pin_top
    spacer_seat_assembly_z_mm = flip_reference_z_mm - z_spacer_top
    pin_end_clearance_mm = pin_tip_assembly_z_mm - HOUSING_FLOOR_THICKNESS_MM
    pin_insertion_depth_mm = min(plate_underside_assembly_z_mm, HOUSING_FLOOR_THICKNESS_MM + DISK_THICKNESS_MM) - max(
        pin_tip_assembly_z_mm, HOUSING_FLOOR_THICKNESS_MM
    )
    if pin_end_clearance_mm <= 0.0:
        raise AssertionError('carrier pin tips do not clear the housing floor')
    if pin_insertion_depth_mm <= 3.0:
        raise AssertionError('carrier pin insertion depth is too small')

    metadata = {
        'pin_count': OUTPUT_PIN_COUNT,
        'pin_centers_mm': pin_centers,
        'pin_orbit_radius_mm': OUTPUT_PIN_ORBIT_RADIUS_MM,
        'pin_radius_mm': OUTPUT_PIN_RADIUS_MM,
        'pin_diameter_mm': OUTPUT_PIN_DIAMETER_MM,
        'pin_height_above_plate_mm': CARRIER_PIN_HEIGHT_MM,
        'plate_thickness_mm': CARRIER_PLATE_THICKNESS_MM,
        'outer_radius_nominal_mm': CARRIER_OUTER_RADIUS_MM,
        'center_clearance_radius_mm': CARRIER_CENTER_CLEARANCE_RADIUS_MM,
        'spacer_inner_radius_mm': CARRIER_SPACER_INNER_RADIUS_MM,
        'spacer_outer_radius_mm': CARRIER_OUTER_RADIUS_MM,
        'spacer_height_mm': CARRIER_SPACER_HEIGHT_MM,
        'pin_to_center_hole_ligament_mm': OUTPUT_PIN_ORBIT_RADIUS_MM - OUTPUT_PIN_RADIUS_MM - CARRIER_CENTER_CLEARANCE_RADIUS_MM,
        'pin_to_spacer_ligament_mm': CARRIER_SPACER_INNER_RADIUS_MM - (OUTPUT_PIN_ORBIT_RADIUS_MM + OUTPUT_PIN_RADIUS_MM),
        'print_flip_reference_z_mm': flip_reference_z_mm,
        'assembly_transform': 'z_assembly = print_flip_reference_z_mm - z_print; pins and spacer point downward',
        'plate_underside_assembly_z_mm': plate_underside_assembly_z_mm,
        'plate_top_assembly_z_mm': plate_top_assembly_z_mm,
        'pin_tip_assembly_z_mm': pin_tip_assembly_z_mm,
        'spacer_seat_assembly_z_mm': spacer_seat_assembly_z_mm,
        'pin_end_clearance_to_housing_floor_mm': pin_end_clearance_mm,
        'pin_insertion_depth_in_disk_mm': pin_insertion_depth_mm,
        'rotation_extraction': 'output_angle = -input_angle / N_lobes exactly',
    }
    return triangles, metadata


def dial_loop(samples=DIAL_LOOP_SEGMENTS):
    points = []
    for index in range(samples):
        angle = TAU * index / samples
        radius = 12.0 + 0.45 * math.cos(12.0 * angle)
        points.append(polar(radius, angle))
    if signed_area(points) <= 0.0:
        raise AssertionError('thumb dial loop is not counter-clockwise')
    return points


def build_eccentric_cam_mesh():
    shaft = circle_loop((0.0, 0.0), SHAFT_RADIUS_MM, ROUND_LOOP_SEGMENTS)
    shaft_hole_cw = list(reversed(shaft))
    cam_center = (ECCENTRICITY_MM, 0.0)
    cam = circle_loop(cam_center, CAM_RADIUS_MM, CAM_LOOP_SEGMENTS)
    dial = dial_loop()

    if len(shaft) != len(cam):
        raise AssertionError('shaft and cam loops must have equal vertex counts for the transition loft')
    if math.hypot(cam_center[0], cam_center[1]) + SHAFT_RADIUS_MM >= CAM_RADIUS_MM:
        raise AssertionError('shaft must be fully nested inside the cam footprint for a clean union')
    if SHAFT_RADIUS_MM >= min(math.hypot(point[0], point[1]) for point in dial) - 1.0:
        raise AssertionError('shaft must be fully nested inside the thumb dial footprint')

    # The STL is printed upside down relative to the assembly.  The scalloped
    # dial forms the flat bed face, the cam-to-shaft transition is a shallow
    # loft rather than a horizontal underside, and the functional cam shoulder
    # faces upward while printing.  Flipped over during assembly, that shoulder
    # becomes the positive axial stop on the housing floor.
    z0 = 0.0
    z_dial_top = z0 + DIAL_HEIGHT_MM
    z_neck_top = z_dial_top + SHAFT_NECK_STRAIGHT_HEIGHT_MM
    z_cam_bottom = z_neck_top + CAM_TO_SHAFT_TRANSITION_HEIGHT_MM
    z_cam_top = z_cam_bottom + CAM_HEIGHT_MM
    z_shaft_top = z_cam_top + SHAFT_LOWER_HEIGHT_MM

    shaft_transition_holes = [{'points': shaft_hole_cw}]
    triangles = []
    add_simple_cap(triangles, dial, z0, False)
    add_side_wall(triangles, dial, z0, z_dial_top)
    add_holed_cap(triangles, dial, shaft_transition_holes, z_dial_top, True)

    add_side_wall(triangles, shaft, z_dial_top, z_neck_top)
    add_loft_wall(triangles, shaft, z_neck_top, cam, z_cam_bottom)
    add_side_wall(triangles, cam, z_cam_bottom, z_cam_top)
    add_holed_cap(triangles, cam, shaft_transition_holes, z_cam_top, True)
    add_side_wall(triangles, shaft, z_cam_top, z_shaft_top)
    add_simple_cap(triangles, shaft, z_shaft_top, True)

    assembly_reference_z_mm = z_cam_top + HOUSING_FLOOR_THICKNESS_MM
    cam_assembly_z_min = assembly_reference_z_mm - z_cam_top
    cam_assembly_z_max = assembly_reference_z_mm - z_cam_bottom
    dial_underside_assembly_z_mm = assembly_reference_z_mm - z_dial_top
    dial_top_assembly_z_mm = assembly_reference_z_mm - z0
    shaft_tip_assembly_z_mm = assembly_reference_z_mm - z_shaft_top

    metadata = {
        'eccentricity_mm': ECCENTRICITY_MM,
        'cam_center_offset_xy_mm': cam_center,
        'cam_radius_mm': CAM_RADIUS_MM,
        'cam_axial_height_mm': CAM_HEIGHT_MM,
        'cam_z_range_print_mm': [z_cam_bottom, z_cam_top],
        'cam_z_range_assembly_mm': [cam_assembly_z_min, cam_assembly_z_max],
        'cam_shoulder_print_z_mm': z_cam_top,
        'cam_shoulder_assembly_z_mm': cam_assembly_z_min,
        'shaft_radius_mm': SHAFT_RADIUS_MM,
        'shaft_lower_height_mm': SHAFT_LOWER_HEIGHT_MM,
        'shaft_neck_straight_height_mm': SHAFT_NECK_STRAIGHT_HEIGHT_MM,
        'cam_to_shaft_transition_height_mm': CAM_TO_SHAFT_TRANSITION_HEIGHT_MM,
        'dial_radius_nominal_mm': 12.0,
        'dial_height_mm': DIAL_HEIGHT_MM,
        'total_height_mm': z_shaft_top,
        'print_orientation': 'dial flat on the build plate; the part is inverted relative to the assembly',
        'assembly_transform': 'z_assembly = assembly_reference_z_mm - z_print',
        'assembly_reference_z_mm': assembly_reference_z_mm,
        'dial_underside_assembly_z_mm': dial_underside_assembly_z_mm,
        'dial_top_assembly_z_mm': dial_top_assembly_z_mm,
        'shaft_tip_assembly_z_mm': shaft_tip_assembly_z_mm,
        'exact_center_distance_from_input_axis_mm': math.hypot(cam_center[0], cam_center[1]),
    }
    return triangles, metadata


# ---------------------------------------------------------------------------
# Design-time collision audits in the exact mechanism frame
# ---------------------------------------------------------------------------


def point_segment_distance(a, b, p):
    vx = b[0] - a[0]
    vy = b[1] - a[1]
    length2 = vx * vx + vy * vy
    if length2 <= EPS:
        return math.hypot(p[0] - a[0], p[1] - a[1])
    t = ((p[0] - a[0]) * vx + (p[1] - a[1]) * vy) / length2
    t = max(0.0, min(1.0, t))
    x = a[0] + t * vx
    y = a[1] + t * vy
    return math.hypot(p[0] - x, p[1] - y)


def prepare_star_boundary(profile):
    angles = []
    unwrapped = 0.0
    previous = None
    for index, point in enumerate(profile):
        angle = math.atan2(point[1], point[0]) % TAU
        if index == 0:
            unwrapped = angle
            if abs(angle) > 1.0e-9:
                raise AssertionError('profile parameterization must start on the positive x axis')
        else:
            delta = (angle - previous + math.pi) % TAU - math.pi
            unwrapped += delta
            if delta <= 0.0:
                raise AssertionError('cycloidal profile polar angle is not strictly increasing')
        angles.append(unwrapped)
        previous = angle
    final_delta = TAU - angles[-1]
    if final_delta <= 0.0:
        raise AssertionError('cycloidal profile polar angle does not close positively')
    return {'angles': angles, 'profile': profile}


def radial_boundary_radius(star, angle):
    profile = star['profile']
    angles = star['angles']
    count = len(profile)
    target = angle % TAU
    lo = 0
    hi = count
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if angles[mid] <= target:
            lo = mid
        else:
            hi = mid
    index = lo
    following = (index + 1) % count
    a = profile[index]
    b = profile[following]
    ux = math.cos(target)
    uy = math.sin(target)
    edge = (b[0] - a[0], b[1] - a[1])
    denominator = cross2(edge, (ux, uy))
    if abs(denominator) <= EPS:
        return min(math.hypot(a[0], a[1]), math.hypot(b[0], b[1]))
    fraction = -cross2(a, (ux, uy)) / denominator
    fraction = max(0.0, min(1.0, fraction))
    x = a[0] + edge[0] * fraction
    y = a[1] + edge[1] * fraction
    return math.hypot(x, y)


def build_segment_grid(profile, cell_size=1.0):
    grid = {}
    segments = []
    for index, a in enumerate(profile):
        b = profile[(index + 1) % len(profile)]
        segment_index = len(segments)
        segments.append((a, b))
        x0 = min(a[0], b[0])
        x1 = max(a[0], b[0])
        y0 = min(a[1], b[1])
        y1 = max(a[1], b[1])
        for ix in range(int(math.floor(x0 / cell_size)), int(math.floor(x1 / cell_size)) + 1):
            for iy in range(int(math.floor(y0 / cell_size)), int(math.floor(y1 / cell_size)) + 1):
                grid.setdefault((ix, iy), []).append(segment_index)
    return {'segments': segments, 'grid': grid, 'cell_size': cell_size}


def indexed_boundary_distance(point, index):
    best = float('inf')
    found = False
    for radius in (4.0, 8.0, 16.0, 48.0):
        cell = index['cell_size']
        ix0 = int(math.floor((point[0] - radius) / cell))
        ix1 = int(math.floor((point[0] + radius) / cell))
        iy0 = int(math.floor((point[1] - radius) / cell))
        iy1 = int(math.floor((point[1] + radius) / cell))
        candidates = set()
        for ix in range(ix0, ix1 + 1):
            for iy in range(iy0, iy1 + 1):
                candidates.update(index['grid'].get((ix, iy), ()))
        if candidates:
            found = True
            for candidate in candidates:
                a, b = index['segments'][candidate]
                best = min(best, point_segment_distance(a, b, point))
            # A segment outside the square search box cannot be closer than
            # that box radius.  If the best hit is within the radius, the
            # broad-phase result is exact rather than merely heuristic.
            if best <= radius:
                return best
    if not found:
        for a, b in index['segments']:
            best = min(best, point_segment_distance(a, b, point))
    return best


def signed_distance_to_cycloidal_outer(point, star, index):
    radius = math.hypot(point[0], point[1])
    boundary_radius = radial_boundary_radius(star, math.atan2(point[1], point[0]))
    distance = indexed_boundary_distance(point, index)
    return -distance if radius < boundary_radius else distance


def cycloidal_disk_collision_audit(poses=360):
    profile = cycloidal_profile()
    star = prepare_star_boundary(profile)
    index = build_segment_grid(profile)
    nearest_each_pose = []
    worst_clearance = float('inf')
    worst_record = None
    overlap_count = 0
    inside_count = 0
    center_distance_sum = 0.0

    for pose in range(poses):
        input_angle = TAU * pose / poses
        output_angle = -input_angle / N_LOBES
        disk_center = polar(ECCENTRICITY_MM, input_angle)
        pose_distances = []
        for pin_index in range(N_PINS):
            pin_angle = TAU * pin_index / N_PINS
            pin_world = polar(RING_PITCH_RADIUS_MM, pin_angle)
            relative = (pin_world[0] - disk_center[0], pin_world[1] - disk_center[1])
            pin_disk = rotate2(relative, -output_angle)
            signed_distance = signed_distance_to_cycloidal_outer(pin_disk, star, index)
            clearance = signed_distance - RING_PIN_RADIUS_MM
            center_distance_sum += signed_distance
            if signed_distance < 0.0:
                inside_count += 1
            if clearance < 0.0:
                overlap_count += 1
            pose_distances.append((clearance, signed_distance, pin_index, pin_disk))
            if clearance < worst_clearance:
                worst_clearance = clearance
                worst_record = {
                    'pose_index': pose,
                    'pin_index': pin_index,
                    'pin_in_disk_frame_mm': pin_disk,
                    'signed_center_to_boundary_mm': signed_distance,
                    'clearance_mm': clearance,
                }
        nearest_each_pose.append(min(item[0] for item in pose_distances))

    return {
        'poses_checked': poses,
        'pins_per_pose': N_PINS,
        'exact_output_angle_formula': 'output_angle = -input_angle / N_lobes',
        'minimum_pin_center_to_boundary_mm': worst_record['signed_center_to_boundary_mm'],
        'minimum_pin_to_lobe_clearance_mm': worst_clearance,
        'maximum_of_pose_nearest_clearance_mm': max(nearest_each_pose),
        'mean_pose_nearest_clearance_mm': sum(nearest_each_pose) / len(nearest_each_pose),
        'target_offset_clearance_mm': PIN_TO_LOBE_CLEARANCE_MM,
        'overlap_count': overlap_count,
        'pin_center_inside_profile_count': inside_count,
        'worst_case': worst_record,
        'zero_overlap_verified': overlap_count == 0 and inside_count == 0 and worst_clearance > 0.0,
    }


def point_in_clockwise_convex_polygon(point, polygon):
    for index, a in enumerate(polygon):
        b = polygon[(index + 1) % len(polygon)]
        edge = (b[0] - a[0], b[1] - a[1])
        rel = (point[0] - a[0], point[1] - a[1])
        if cross2(edge, rel) > 1.0e-10:
            return False
    return True


def output_pin_collision_audit(poses=360):
    bore_circumradius = OUTPUT_BORE_POLYGON_RADIUS_MM
    pin_circumradius = OUTPUT_PIN_RADIUS_MM
    worst_clearance = float('inf')
    worst_record = None
    overlap_count = 0
    outside_count = 0
    maximum_relative_radius = 0.0

    for pose in range(poses):
        input_angle = TAU * pose / poses
        output_angle = -input_angle / N_LOBES
        disk_center = polar(ECCENTRICITY_MM, input_angle)
        for pin_index in range(OUTPUT_PIN_COUNT):
            beta = TAU * pin_index / OUTPUT_PIN_COUNT
            output_pin_world = polar(OUTPUT_PIN_ORBIT_RADIUS_MM, beta + output_angle)
            relative_world = (output_pin_world[0] - disk_center[0], output_pin_world[1] - disk_center[1])
            pin_in_disk = rotate2(relative_world, -output_angle)
            bore_center = polar(OUTPUT_PIN_ORBIT_RADIUS_MM, beta)
            relative_center = (pin_in_disk[0] - bore_center[0], pin_in_disk[1] - bore_center[1])
            relative_radius = math.hypot(relative_center[0], relative_center[1])
            maximum_relative_radius = max(maximum_relative_radius, relative_radius)

            bore_loop = regular_polygon_loop(bore_center, bore_circumradius, BORE_SEGMENTS, 0.0, True)
            inside = point_in_clockwise_convex_polygon(pin_in_disk, bore_loop)
            boundary_distance = min(
                point_segment_distance(bore_loop[index], bore_loop[(index + 1) % len(bore_loop)], pin_in_disk)
                for index in range(len(bore_loop))
            )
            clearance = boundary_distance - pin_circumradius
            if not inside:
                outside_count += 1
                clearance = -boundary_distance - pin_circumradius
            if clearance < 0.0:
                overlap_count += 1
            if clearance < worst_clearance:
                worst_clearance = clearance
                worst_record = {
                    'pose_index': pose,
                    'pin_index': pin_index,
                    'relative_center_mm': relative_center,
                    'relative_center_radius_mm': relative_radius,
                    'pin_center_to_bore_boundary_mm': boundary_distance,
                    'clearance_mm': clearance,
                }

    return {
        'poses_checked': poses,
        'output_pins_per_pose': OUTPUT_PIN_COUNT,
        'bore_ideal_inscribed_diameter_mm': OUTPUT_BORE_IDEAL_DIAMETER_MM,
        'bore_diameter_formula': 'D_out_pin + 2e + 0.30 mm',
        'pin_diameter_mm': OUTPUT_PIN_DIAMETER_MM,
        'maximum_relative_center_radius_mm': maximum_relative_radius,
        'expected_relative_center_radius_mm': ECCENTRICITY_MM,
        'minimum_output_pin_to_bore_clearance_mm': worst_clearance,
        'theoretical_radial_clearance_mm': OUTPUT_BORE_EXTRA_DIAMETER_MM / 2.0,
        'outside_bore_count': outside_count,
        'overlap_count': overlap_count,
        'worst_case': worst_record,
        'zero_overlap_verified': overlap_count == 0 and outside_count == 0 and worst_clearance > 0.0,
    }


def output_carrier_axial_stack_audit(ring_metadata, cam_metadata, carrier_metadata):
    """Check the defined vertical assembly stack with conservative primitive clearances.

    Two plane contacts are intentional bearing/datums: the input cam shoulder on
    the housing floor and the carrier spacer ring on the housing top deck.  All
    other positive margins below are clearances, not contacts.
    """
    disk_bottom_z_mm = HOUSING_FLOOR_THICKNESS_MM
    disk_top_z_mm = disk_bottom_z_mm + DISK_THICKNESS_MM
    pin_tip_z_mm = carrier_metadata['pin_tip_assembly_z_mm']
    plate_top_z_mm = carrier_metadata['plate_top_assembly_z_mm']
    pin_insertion_depth_mm = carrier_metadata['pin_insertion_depth_in_disk_mm']
    pin_end_clearance_mm = carrier_metadata['pin_end_clearance_to_housing_floor_mm']
    dial_lift_clearance_mm = cam_metadata['dial_underside_assembly_z_mm'] - plate_top_z_mm
    cam_max_radius_about_input_axis_mm = ECCENTRICITY_MM + CAM_RADIUS_MM
    center_hole_cam_clearance_mm = CARRIER_CENTER_CLEARANCE_RADIUS_MM - cam_max_radius_about_input_axis_mm
    dial_minimum_radius_mm = 12.0 - 0.45
    dial_capture_overlap_mm = dial_minimum_radius_mm - CARRIER_CENTER_CLEARANCE_RADIUS_MM
    spacer_cavity_radial_clearance_mm = CARRIER_SPACER_INNER_RADIUS_MM - HOUSING_CAVITY_RADIUS_MM
    spacer_outer_support_margin_mm = ring_metadata['outer_min_radius_mm'] - CARRIER_OUTER_RADIUS_MM
    spacer_ring_pin_radial_clearance_mm = CARRIER_SPACER_INNER_RADIUS_MM - (RING_PITCH_RADIUS_MM + RING_PIN_RADIUS_MM)
    cam_to_output_pin_radial_clearance_mm = (
        OUTPUT_PIN_ORBIT_RADIUS_MM - OUTPUT_PIN_RADIUS_MM - cam_max_radius_about_input_axis_mm
    )
    input_shaft_bore_clearance_mm = HOUSING_CENTER_BORE_RADIUS_MM - SHAFT_RADIUS_MM
    input_shaft_tip_bottom_clearance_mm = cam_metadata['shaft_tip_assembly_z_mm']
    cam_bore_clearance_mm = CENTRAL_BORE_IDEAL_RADIUS_MM - CAM_RADIUS_MM
    full_lift_pin_engagement_mm = pin_insertion_depth_mm - dial_lift_clearance_mm

    clearances = {
        'pin_end_clearance_to_housing_floor_mm': pin_end_clearance_mm,
        'pin_insertion_depth_in_disk_mm': pin_insertion_depth_mm,
        'dial_to_carrier_top_lift_clearance_mm': dial_lift_clearance_mm,
        'pin_engagement_at_full_dial_capture_lift_mm': full_lift_pin_engagement_mm,
        'center_hole_to_cam_radial_clearance_mm': center_hole_cam_clearance_mm,
        'dial_capture_overlap_mm': dial_capture_overlap_mm,
        'spacer_to_cavity_wall_radial_clearance_mm': spacer_cavity_radial_clearance_mm,
        'spacer_outer_support_margin_on_housing_deck_mm': spacer_outer_support_margin_mm,
        'spacer_to_ring_pin_radial_clearance_mm': spacer_ring_pin_radial_clearance_mm,
        'cam_to_output_pin_radial_clearance_mm': cam_to_output_pin_radial_clearance_mm,
        'input_shaft_to_housing_bore_radial_clearance_mm': input_shaft_bore_clearance_mm,
        'input_shaft_tip_to_housing_bottom_clearance_mm': input_shaft_tip_bottom_clearance_mm,
        'cam_to_disk_center_bore_radial_clearance_mm': cam_bore_clearance_mm,
    }
    positive_checks_passed = all(value > 0.0 for value in clearances.values())
    return {
        'assembly_datums': {
            'housing_floor_top_z_mm': HOUSING_FLOOR_THICKNESS_MM,
            'housing_top_deck_z_mm': HOUSING_HEIGHT_MM,
            'disk_bottom_z_mm': disk_bottom_z_mm,
            'disk_top_z_mm': disk_top_z_mm,
            'cam_shoulder_z_mm': cam_metadata['cam_shoulder_assembly_z_mm'],
            'cam_shaft_tip_z_mm': cam_metadata['shaft_tip_assembly_z_mm'],
            'cam_z_range_mm': cam_metadata['cam_z_range_assembly_mm'],
            'dial_underside_z_mm': cam_metadata['dial_underside_assembly_z_mm'],
            'carrier_spacer_seat_z_mm': carrier_metadata['spacer_seat_assembly_z_mm'],
            'carrier_plate_underside_z_mm': carrier_metadata['plate_underside_assembly_z_mm'],
            'carrier_plate_top_z_mm': plate_top_z_mm,
            'carrier_pin_tip_z_mm': pin_tip_z_mm,
        },
        'assembly_order': [
            'seat the cycloidal disk on the housing floor between the stationary ring pins',
            'flip the output carrier and lower it until the outer spacer ring seats on the housing top deck',
            'insert the input shaft and eccentric cam through the carrier center hole until the cam shoulder seats on the housing floor',
        ],
        'retention_method': (
            'gravity seats the carrier spacer ring on the housing deck; after the input part is installed, '
            'the larger thumb dial captures the carrier center hole and limits lift while the pins remain engaged'
        ),
        'intentional_datum_contacts': [
            'cycloidal disk underside on the housing floor at z=2 mm',
            'input cam shoulder on the housing floor at z=2 mm',
            'carrier spacer annulus on the housing top deck at z=9 mm',
        ],
        'clearances_mm': clearances,
        'zero_unintended_collision_verified': positive_checks_passed,
    }


# ---------------------------------------------------------------------------
# Artifact writer
# ---------------------------------------------------------------------------


def generate():
    ring_triangles, ring_metadata = build_ring_housing_mesh()
    disk_triangles, disk_metadata = build_disk_mesh()
    cam_triangles, cam_metadata = build_eccentric_cam_mesh()
    carrier_triangles, carrier_metadata = build_output_carrier_mesh()

    volumes = {
        'ring_housing': mesh_volume(ring_triangles),
        'disk': mesh_volume(disk_triangles),
        'eccentric_cam': mesh_volume(cam_triangles),
        'output_carrier': mesh_volume(carrier_triangles),
    }
    for name, volume in volumes.items():
        if volume <= 0.0:
            raise AssertionError(name + ' mesh has non-positive signed volume')

    counts = {
        'ring_housing': write_binary_stl(
            ROOT / 'cycloidal_ring_housing_11p.stl', ring_triangles,
            'CycloidalDriveLab stationary 11-pin ring housing'),
        'disk': write_binary_stl(
            ROOT / 'cycloidal_disk_10lobe.stl', disk_triangles,
            'CycloidalDriveLab 10-lobe offset epitrochoid disk'),
        'eccentric_cam': write_binary_stl(
            ROOT / 'cycloidal_eccentric_cam.stl', cam_triangles,
            'CycloidalDriveLab exact 2 mm eccentric input cam'),
        'output_carrier': write_binary_stl(
            ROOT / 'cycloidal_output_carrier.stl', carrier_triangles,
            'CycloidalDriveLab five-pin output carrier'),
    }

    disk_collision = cycloidal_disk_collision_audit(360)
    output_collision = output_pin_collision_audit(360)
    if not disk_collision['zero_overlap_verified']:
        raise AssertionError('disk-to-ring-pin collision audit failed')
    if not output_collision['zero_overlap_verified']:
        raise AssertionError('output-pin-to-bore collision audit failed')
    axial_stack = output_carrier_axial_stack_audit(ring_metadata, cam_metadata, carrier_metadata)
    if not axial_stack['zero_unintended_collision_verified']:
        raise AssertionError('output-carrier axial-stack audit failed')

    dimensions = {
        'schema': 'cycloidaldrivelab.dimensions.v3',
        'units': 'mm',
        'mechanism': {
            'name': 'CycloidalDriveLab verified parametric cycloidal speed reducer',
            'N_pins': N_PINS,
            'N_lobes': N_LOBES,
            'exact_reduction_ratio': '10:1',
            'exact_reduction_ratio_numeric': float(N_LOBES),
            'signed_output_over_input': -1.0 / N_LOBES,
            'output_angle_equation': 'output_angle = -input_angle / N_lobes',
            'ring_pitch_radius_R_mm': RING_PITCH_RADIUS_MM,
            'ring_pin_radius_r_p_mm': RING_PIN_RADIUS_MM,
            'eccentricity_e_mm': ECCENTRICITY_MM,
            'pin_to_lobe_clearance_mm': PIN_TO_LOBE_CLEARANCE_MM,
            'epitrochoid_center_locus': {
                'parameter': 't = input_angle / N_lobes in the disk frame',
                'x_t': 'x(t) = R cos(t) - e cos(N_pins t)',
                'y_t': 'y(t) = R sin(t) - e sin(N_pins t)',
                'dx_dt': 'dx/dt = -R sin(t) + e N_pins sin(N_pins t)',
                'dy_dt': 'dy/dt = R cos(t) - e N_pins cos(N_pins t)',
                'inward_normal': 'n_in(t) = (-dy/dt, dx/dt) / hypot(dx/dt, dy/dt)',
                'printable_profile': '(x, y) + n_in * (r_p + 0.25 mm)',
            },
            'no_undercut_check': {
                'condition': 'e * N_pins < R',
                'e_times_N_pins_mm': ECCENTRICITY_MM * N_PINS,
                'R_mm': RING_PITCH_RADIUS_MM,
                'margin_mm': RING_PITCH_RADIUS_MM - ECCENTRICITY_MM * N_PINS,
                'passed': ECCENTRICITY_MM * N_PINS < RING_PITCH_RADIUS_MM,
            },
        },
        'verification': {
            'disk_to_ring_pin_collision_audit': disk_collision,
            'output_pin_to_bore_collision_audit': output_collision,
            'output_carrier_axial_stack_audit': axial_stack,
            'inscribed_bore_compensation': {
                'segments': BORE_SEGMENTS,
                'circumradius_multiplier': INSCRIBED_BORE_COMPENSATION,
                'reason': 'regular polygon flats remain tangent to the specified ideal bore circle',
            },
        },
        'parts': {
            'ring_housing': dict(ring_metadata, stl={
                'file': 'cycloidal_ring_housing_11p.stl',
                'triangles': counts['ring_housing'],
                'bytes': 84 + counts['ring_housing'] * 50,
                'signed_volume_mm3': volumes['ring_housing'],
            }),
            'disk': dict(disk_metadata, stl={
                'file': 'cycloidal_disk_10lobe.stl',
                'triangles': counts['disk'],
                'bytes': 84 + counts['disk'] * 50,
                'signed_volume_mm3': volumes['disk'],
                'thickness_mm': DISK_THICKNESS_MM,
            }),
            'eccentric_cam': dict(cam_metadata, stl={
                'file': 'cycloidal_eccentric_cam.stl',
                'triangles': counts['eccentric_cam'],
                'bytes': 84 + counts['eccentric_cam'] * 50,
                'signed_volume_mm3': volumes['eccentric_cam'],
            }),
            'output_carrier': dict(carrier_metadata, stl={
                'file': 'cycloidal_output_carrier.stl',
                'triangles': counts['output_carrier'],
                'bytes': 84 + counts['output_carrier'] * 50,
                'signed_volume_mm3': volumes['output_carrier'],
            }),
        },
        'print_settings': {
            'material': 'PLA or PETG',
            'layer_height_mm': 0.2,
            'first_layer_height_mm': 0.24,
            'nozzle_diameter_mm': 0.4,
            'perimeters': 4,
            'top_solid_layers': 5,
            'bottom_solid_layers': 4,
            'infill_percent': 35,
            'brim_mm': 3,
            'orientation': 'all four parts print in the exported flat orientation with zero support material',
            'post_print_fit_note': 'do not scale the STL files; the bore polygons already include print compensation',
        },
    }

    (ROOT / 'dimensions.json').write_text(json.dumps(canonicalize_json(dimensions), indent=2, sort_keys=True) + '\n', encoding='ascii')
    print('Generated CycloidalDriveLab CAD artifacts:')
    print('  cycloidal_ring_housing_11p.stl: %d triangles' % counts['ring_housing'])
    print('  cycloidal_disk_10lobe.stl: %d triangles' % counts['disk'])
    print('  cycloidal_eccentric_cam.stl: %d triangles' % counts['eccentric_cam'])
    print('  cycloidal_output_carrier.stl: %d triangles' % counts['output_carrier'])
    print('  dimensions.json: disk clearance %.6f mm, output-pin clearance %.6f mm' % (
        disk_collision['minimum_pin_to_lobe_clearance_mm'],
        output_collision['minimum_output_pin_to_bore_clearance_mm'],
    ))


if __name__ == '__main__':
    generate()
