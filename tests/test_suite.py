"""Complete verification suite for CycloidalDriveLab.

The suite uses only the Python standard library.  It verifies generated binary
STL geometry, exact cycloidal kinematics and collision behavior, axial
assembly datums, and static offline/privacy hygiene.  Browser smoke tests are
opt-in so the default suite is completely non-browser.
"""

from __future__ import print_function

import ast
import base64
import functools
import hashlib
import http.server
import json
import math
import os
import re
import socket
import socketserver
import shutil
import struct
import subprocess
import sys
import tempfile
import threading
import time
import unittest
import urllib.parse
import urllib.request
from contextlib import contextmanager
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CAD = ROOT / 'cad'
CHROME_DEFAULT = Path('/Applications/Google Chrome.app/Contents/MacOS/Google Chrome')
TAU = math.pi * 2.0


# ---------------------------------------------------------------------------
# Binary STL helpers
# ---------------------------------------------------------------------------


def read_binary_stl(path):
    data = path.read_bytes()
    if len(data) < 84 or (len(data) - 84) % 50 != 0:
        raise AssertionError(path.name + ' has an invalid binary STL byte length')
    declared = struct.unpack('<I', data[80:84])[0]
    if declared != (len(data) - 84) // 50:
        raise AssertionError(path.name + ' triangle count does not match byte length')
    triangles = []
    offset = 84
    for _ in range(declared):
        normal = struct.unpack_from('<3f', data, offset)
        offset += 12
        vertices = []
        for _vertex in range(3):
            vertices.append(struct.unpack_from('<3f', data, offset))
            offset += 12
        attribute = struct.unpack_from('<H', data, offset)[0]
        offset += 2
        triangles.append({'normal': normal, 'vertices': vertices, 'attribute': attribute})
    if offset != len(data):
        raise AssertionError(path.name + ' has trailing bytes')
    return {'data': data, 'count': declared, 'triangles': triangles}


def sub3(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def cross3(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def norm3(v):
    return math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])


def signed_volume(vertices):
    a, b, c = vertices
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    ) / 6.0


def welded_vertex_key(point):
    return tuple(round(value, 6) for value in point)


def welded_topology_report(mesh):
    """Weld binary-STL vertices and count shells and edge topology defects."""
    vertex_ids = {}
    faces = []
    degenerate_count = 0
    for triangle in mesh['triangles']:
        ids = []
        cross = cross3(
            sub3(triangle['vertices'][1], triangle['vertices'][0]),
            sub3(triangle['vertices'][2], triangle['vertices'][0]),
        )
        if norm3(cross) <= 1.0e-12:
            degenerate_count += 1
        for point in triangle['vertices']:
            key = welded_vertex_key(point)
            if key not in vertex_ids:
                vertex_ids[key] = len(vertex_ids)
            ids.append(vertex_ids[key])
        faces.append(tuple(ids))

    edge_faces = {}
    directed_edges = {}
    for face_index, ids in enumerate(faces):
        for edge_index in range(3):
            a = ids[edge_index]
            b = ids[(edge_index + 1) % 3]
            key = (a, b) if a <= b else (b, a)
            edge_faces.setdefault(key, []).append(face_index)
            directed_edges[(a, b)] = directed_edges.get((a, b), 0) + 1

    boundary_edges = sum(1 for face_list in edge_faces.values() if len(face_list) == 1)
    nonmanifold_edges = sum(1 for face_list in edge_faces.values() if len(face_list) > 2)
    inconsistently_oriented_edges = 0
    for edge, count in directed_edges.items():
        if count != 1 or directed_edges.get((edge[1], edge[0]), 0) != 1:
            inconsistently_oriented_edges += 1

    face_adjacency = [set() for _ in faces]
    for face_list in edge_faces.values():
        if len(face_list) == 2:
            first, second = face_list
            face_adjacency[first].add(second)
            face_adjacency[second].add(first)
    seen = set()
    shell_count = 0
    for face_index in range(len(faces)):
        if face_index in seen:
            continue
        shell_count += 1
        stack = [face_index]
        seen.add(face_index)
        while stack:
            current = stack.pop()
            for neighbor in face_adjacency[current]:
                if neighbor not in seen:
                    seen.add(neighbor)
                    stack.append(neighbor)

    return {
        'welded_vertices': len(vertex_ids),
        'shell_count': shell_count,
        'boundary_edges': boundary_edges,
        'nonmanifold_edges': nonmanifold_edges,
        'inconsistently_oriented_edges': inconsistently_oriented_edges,
        'degenerate_triangles': degenerate_count,
    }


def print_orientation_report(mesh):
    """Measure z minimum, planar bed contact, and FDM downward-overhang area."""
    zmin = min(
        vertex[2]
        for triangle in mesh['triangles']
        for vertex in triangle['vertices']
    )
    bed_contact_area = 0.0
    over45_area = 0.0
    maximum_downward_angle = 0.0
    downward_triangle_count = 0
    for triangle in mesh['triangles']:
        a, b, c = triangle['vertices']
        cross = cross3(sub3(b, a), sub3(c, a))
        length = norm3(cross)
        if length <= 1.0e-12:
            continue
        area = length * 0.5
        normal = (cross[0] / length, cross[1] / length, cross[2] / length)
        if normal[2] >= 0.0:
            continue
        downward_triangle_count += 1
        is_bed_triangle = all(abs(vertex[2] - zmin) <= 1.0e-5 for vertex in triangle['vertices'])
        if is_bed_triangle:
            bed_contact_area += area
            continue
        horizontal = math.hypot(normal[0], normal[1])
        angle = math.degrees(math.atan2(-normal[2], horizontal))
        maximum_downward_angle = max(maximum_downward_angle, angle)
        if angle > 45.0 + 1.0e-7:
            over45_area += area
    return {
        'zmin_mm': zmin,
        'bed_contact_area_mm2': bed_contact_area,
        'over45_area_mm2': over45_area,
        'maximum_downward_angle_deg': maximum_downward_angle,
        'downward_triangle_count': downward_triangle_count,
    }


# ---------------------------------------------------------------------------
# Minimal Chrome DevTools Protocol harness, stdlib only
# ---------------------------------------------------------------------------


def chrome_executable():
    configured = Path(os.environ.get('CHROME_PATH', str(CHROME_DEFAULT)))
    if not configured.is_file():
        raise unittest.SkipTest('Chrome is unavailable for browser smoke tests')
    return configured


class WebSocketConnection(object):
    """Minimal RFC 6455 client sufficient for loopback Chrome DevTools messages."""

    def __init__(self, url, timeout=5.0):
        prefix = 'ws' + '://'
        if not url.startswith(prefix):
            raise ValueError('only websocket URLs are supported')
        rest = url[len(prefix):]
        hostport, _slash, path = rest.partition('/')
        host, _colon, port_text = hostport.partition(':')
        if host not in ('127.0.0.1', 'localhost'):
            raise ValueError('only loopback websocket URLs are supported')
        self.sock = socket.create_connection((host, int(port_text)), timeout=timeout)
        key = base64.b64encode(os.urandom(16)).decode('ascii')
        request = (
            'GET /' + path + ' HTTP/1.1\r\n'
            'Host: ' + hostport + '\r\n'
            'Upgrade: websocket\r\n'
            'Connection: Upgrade\r\n'
            'Sec-WebSocket-Key: ' + key + '\r\n'
            'Sec-WebSocket-Version: 13\r\n\r\n'
        )
        self.sock.sendall(request.encode('ascii'))
        response = self._read_http_headers()
        status = response.split(b'\r\n', 1)[0]
        if b' 101' not in status:
            raise ConnectionError('websocket upgrade failed: ' + status.decode('latin1', 'replace'))

    def _read_http_headers(self):
        data = b''
        while b'\r\n\r\n' not in data:
            chunk = self.sock.recv(4096)
            if not chunk:
                raise ConnectionError('websocket closed during upgrade')
            data += chunk
            if len(data) > 16384:
                raise ConnectionError('websocket upgrade response too large')
        return data

    def _read_exactly(self, count):
        data = b''
        while len(data) < count:
            chunk = self.sock.recv(count - len(data))
            if not chunk:
                raise ConnectionError('websocket closed unexpectedly')
            data += chunk
        return data

    def _send_frame(self, opcode, payload):
        length = len(payload)
        if length < 126:
            header = bytes(bytearray([0x80 | opcode, 0x80 | length]))
        elif length < 65536:
            header = bytes(bytearray([0x80 | opcode, 0x80 | 126])) + struct.pack('!H', length)
        else:
            header = bytes(bytearray([0x80 | opcode, 0x80 | 127])) + struct.pack('!Q', length)
        mask = os.urandom(4)
        masked = bytes(bytearray([value ^ mask[index % 4] for index, value in enumerate(bytearray(payload))]))
        self.sock.sendall(header + mask + masked)

    def send_json(self, value):
        self._send_frame(1, json.dumps(value, separators=(',', ':')).encode('utf-8'))

    def recv_json(self):
        fragments = b''
        started = False
        while True:
            first, second = self._read_exactly(2)
            final = bool(first & 0x80)
            opcode = first & 0x0f
            masked = bool(second & 0x80)
            length = second & 0x7f
            if length == 126:
                length = struct.unpack('!H', self._read_exactly(2))[0]
            elif length == 127:
                length = struct.unpack('!Q', self._read_exactly(8))[0]
            mask = self._read_exactly(4) if masked else b''
            payload = self._read_exactly(length)
            if masked:
                payload = bytes(bytearray([value ^ mask[index % 4] for index, value in enumerate(bytearray(payload))]))
            if opcode == 8:
                raise ConnectionError('websocket close frame received')
            if opcode == 9:
                self._send_frame(10, payload)
                continue
            if opcode == 10:
                continue
            if opcode in (1, 2):
                fragments = payload
                started = True
            elif opcode == 0 and started:
                fragments += payload
            else:
                continue
            if final:
                return json.loads(fragments.decode('utf-8'))

    def settimeout(self, timeout):
        self.sock.settimeout(timeout)

    def close(self):
        try:
            self._send_frame(8, b'')
        except Exception:
            pass
        self.sock.close()


class CDPSession(object):
    def __init__(self, websocket_url):
        self.connection = WebSocketConnection(websocket_url)
        self.next_id = 0
        self.events = []

    def call(self, method, params=None, timeout=10.0):
        self.next_id += 1
        message_id = self.next_id
        self.connection.send_json({'id': message_id, 'method': method, 'params': params or {}})
        deadline = time.monotonic() + timeout
        self.connection.settimeout(timeout)
        while time.monotonic() < deadline:
            try:
                message = self.connection.recv_json()
            except socket.timeout:
                continue
            if message.get('id') == message_id:
                if 'error' in message:
                    raise AssertionError(method + ' failed: ' + json.dumps(message['error']))
                return dict(message.get('result', {}))
            self.events.append(message)
        raise TimeoutError('timed out waiting for ' + method)

    def pump_events(self, duration):
        deadline = time.monotonic() + duration
        while time.monotonic() < deadline:
            remaining = deadline - time.monotonic()
            self.connection.settimeout(min(0.2, max(0.01, remaining)))
            try:
                self.events.append(self.connection.recv_json())
            except socket.timeout:
                pass
            except ConnectionError:
                raise

    def evaluate(self, expression, timeout=10.0):
        result = self.call('Runtime.evaluate', {
            'expression': expression,
            'returnByValue': True,
            'awaitPromise': True,
        }, timeout=timeout)
        if 'exceptionDetails' in result:
            details = result['exceptionDetails']
            text = details.get('text', 'evaluation exception')
            exception = details.get('exception', {})
            raise AssertionError(text + ': ' + str(exception.get('description', exception.get('value', ''))))
        return result.get('result', {}).get('value')

    def navigate(self, url):
        self.call('Page.navigate', {'url': url})

    def wait_until(self, expression, timeout=10.0, interval=0.1):
        deadline = time.monotonic() + timeout
        last_error = ''
        while time.monotonic() < deadline:
            try:
                value = self.evaluate(expression, timeout=2.0)
                if value:
                    return value
            except Exception as exc:
                last_error = str(exc)
            self.pump_events(interval)
        raise TimeoutError('condition did not become true: ' + expression + ('; last error ' + last_error if last_error else ''))

    def close(self):
        self.connection.close()


@contextmanager
def headless_chrome():
    chrome = chrome_executable()
    with tempfile.TemporaryDirectory(prefix='cycloidal-cdp-') as profile:
        command = [
            str(chrome), '--headless=new', '--disable-gpu', '--no-first-run',
            '--no-default-browser-check', '--disable-dev-shm-usage', '--mute-audio',
            '--disable-background-networking', '--disable-component-update', '--disable-sync',
            '--metrics-recording-only', '--deny-permission-prompts',
            '--user-data-dir=' + profile, '--remote-debugging-port=0', 'about:blank',
        ]
        proc = subprocess.Popen(command, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        session = None
        try:
            port_file = Path(profile) / 'DevToolsActivePort'
            deadline = time.monotonic() + 8.0
            while not port_file.is_file() and time.monotonic() < deadline:
                if proc.poll() is not None:
                    raise AssertionError('Chrome exited before opening DevTools')
                time.sleep(0.05)
            if not port_file.is_file():
                raise AssertionError('Chrome did not write DevToolsActivePort')
            port = port_file.read_text(encoding='utf-8').splitlines()[0].strip()
            endpoint = 'http' + '://127.0.0.1:' + port + '/json/list'
            targets = None
            deadline = time.monotonic() + 8.0
            while time.monotonic() < deadline:
                try:
                    targets = json.loads(urllib.request.urlopen(endpoint, timeout=1).read().decode('utf-8'))
                    break
                except Exception:
                    time.sleep(0.05)
            if targets is None:
                raise AssertionError('Chrome DevTools target list unavailable')
            pages = [target for target in targets if target.get('type') == 'page' and target.get('url') == 'about:blank']
            if not pages:
                raise AssertionError('Chrome page target unavailable')
            session = CDPSession(pages[0]['webSocketDebuggerUrl'])
            session.call('Runtime.enable')
            session.call('Page.enable')
            session.call('Log.enable')
            session.call('Network.enable')
            yield session
        finally:
            if session is not None:
                try:
                    session.close()
                except Exception:
                    pass
            if proc.poll() is None:
                proc.terminate()
                try:
                    proc.wait(timeout=4)
                except subprocess.TimeoutExpired:
                    proc.kill()
                    proc.wait(timeout=4)


class QuietRequestHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, format_string, *args):
        del format_string, args


class ReusableTCPServer(socketserver.TCPServer):
    allow_reuse_address = True


@contextmanager
def local_static_server():
    handler = functools.partial(QuietRequestHandler, directory=str(ROOT))
    server = ReusableTCPServer(('127.0.0.1', 0), handler)
    thread = threading.Thread(target=server.serve_forever)
    thread.daemon = True
    thread.start()
    try:
        yield 'http' + '://127.0.0.1:' + str(server.server_address[1]) + '/index.html'
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=3)


def browser_error_messages(events):
    errors = []
    for event in events:
        method = event.get('method')
        params = event.get('params', {})
        if method == 'Runtime.exceptionThrown':
            details = params.get('exceptionDetails', {})
            exception = details.get('exception', {})
            errors.append(details.get('text', 'exception') + ' ' + str(exception.get('description', exception.get('value', ''))))
        elif method == 'Runtime.consoleAPICalled' and params.get('type') in ('error', 'assert'):
            parts = []
            for argument in params.get('args', []):
                parts.append(str(argument.get('value', argument.get('description', ''))))
            errors.append('console ' + str(params.get('type')) + ': ' + ' '.join(parts))
        elif method == 'Log.entryAdded':
            entry = params.get('entry', {})
            if entry.get('level') == 'error':
                errors.append(str(entry.get('source', 'log')) + ': ' + str(entry.get('text', '')))
    return errors


def external_network_requests(events):
    external = []
    for event in events:
        if event.get('method') != 'Network.requestWillBeSent':
            continue
        url = event.get('params', {}).get('request', {}).get('url', '')
        parsed = urllib.parse.urlparse(url)
        if parsed.scheme in ('http', 'https') and parsed.hostname not in ('127.0.0.1', 'localhost'):
            external.append(url)
    return external


def demo_state_script():
    return """({
      startDisabled: document.getElementById('judge-demo').disabled,
      cancelDisabled: document.getElementById('cancel-demo').disabled,
      startText: document.getElementById('judge-demo').textContent,
      status: document.getElementById('demo-status').textContent,
      countdown: document.getElementById('demo-countdown').textContent,
      progress: document.getElementById('demo-progress').style.width,
      digest: document.getElementById('combined-digest').textContent,
      designDigest: document.getElementById('design-digest').textContent
    })"""




# ---------------------------------------------------------------------------
# Independent cycloidal kinematics and collision helpers
# ---------------------------------------------------------------------------

N_PINS = 11
N_LOBES = 10
RING_R = 36.0
PIN_R = 3.0
ECC = 2.0
PIN_CLEARANCE = 0.25
OUTPUT_PIN_COUNT = 5
OUTPUT_PIN_R = 3.0
OUTPUT_ORBIT_R = 20.0
OUTPUT_BORE_IDEAL_R = (6.0 + 2.0 * ECC + 0.30) / 2.0
TEST_BORE_SEGMENTS = 72
TEST_BORE_POLYGON_R = OUTPUT_BORE_IDEAL_R / math.cos(math.pi / TEST_BORE_SEGMENTS)
EPS2 = 1.0e-12


def polar2(radius, angle):
    return (radius * math.cos(angle), radius * math.sin(angle))


def rotate2d(point, angle):
    c = math.cos(angle)
    s = math.sin(angle)
    return (point[0] * c - point[1] * s, point[0] * s + point[1] * c)


def cross2d(a, b):
    return a[0] * b[1] - a[1] * b[0]


def cycloidal_test_profile(samples=1440):
    points = []
    for index in range(samples):
        t = TAU * index / samples
        x = RING_R * math.cos(t) - ECC * math.cos(N_PINS * t)
        y = RING_R * math.sin(t) - ECC * math.sin(N_PINS * t)
        dx = -RING_R * math.sin(t) + ECC * N_PINS * math.sin(N_PINS * t)
        dy = RING_R * math.cos(t) - ECC * N_PINS * math.cos(N_PINS * t)
        length = math.hypot(dx, dy)
        nx = -dy / length
        ny = dx / length
        points.append((x + nx * (PIN_R + PIN_CLEARANCE), y + ny * (PIN_R + PIN_CLEARANCE)))
    return points


def point_segment_distance2(a, b, p):
    vx = b[0] - a[0]
    vy = b[1] - a[1]
    length2 = vx * vx + vy * vy
    if length2 <= EPS2:
        return math.hypot(p[0] - a[0], p[1] - a[1])
    amount = ((p[0] - a[0]) * vx + (p[1] - a[1]) * vy) / length2
    amount = max(0.0, min(1.0, amount))
    x = a[0] + vx * amount
    y = a[1] + vy * amount
    return math.hypot(p[0] - x, p[1] - y)


def prepare_star_boundary(profile):
    angles = []
    unwrapped = 0.0
    previous = None
    for index, point in enumerate(profile):
        angle = math.atan2(point[1], point[0]) % TAU
        if index == 0:
            unwrapped = angle
        else:
            delta = (angle - previous + math.pi) % TAU - math.pi
            if delta <= 0.0:
                raise AssertionError('test profile is not star-shaped with increasing polar angle')
            unwrapped += delta
        angles.append(unwrapped)
        previous = angle
    return angles


def radial_boundary_radius2(profile, angles, angle):
    target = angle % TAU
    lo = 0
    hi = len(profile)
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if angles[mid] <= target:
            lo = mid
        else:
            hi = mid
    a = profile[lo]
    b = profile[(lo + 1) % len(profile)]
    ux = math.cos(target)
    uy = math.sin(target)
    edge = (b[0] - a[0], b[1] - a[1])
    denominator = cross2d(edge, (ux, uy))
    if abs(denominator) <= EPS2:
        return min(math.hypot(a[0], a[1]), math.hypot(b[0], b[1]))
    fraction = -cross2d(a, (ux, uy)) / denominator
    fraction = max(0.0, min(1.0, fraction))
    x = a[0] + edge[0] * fraction
    y = a[1] + edge[1] * fraction
    return math.hypot(x, y)


def build_test_segment_grid(profile, cell_size=1.0):
    segments = []
    grid = {}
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
    return segments, grid, cell_size


def exact_indexed_boundary_distance(point, grid_data):
    segments, grid, cell = grid_data
    best = float('inf')
    for radius in (4.0, 8.0, 16.0, 48.0):
        ix0 = int(math.floor((point[0] - radius) / cell))
        ix1 = int(math.floor((point[0] + radius) / cell))
        iy0 = int(math.floor((point[1] - radius) / cell))
        iy1 = int(math.floor((point[1] + radius) / cell))
        candidates = set()
        for ix in range(ix0, ix1 + 1):
            for iy in range(iy0, iy1 + 1):
                candidates.update(grid.get((ix, iy), ()))
        if candidates:
            for candidate in candidates:
                a, b = segments[candidate]
                best = min(best, point_segment_distance2(a, b, point))
            if best <= radius:
                return best
    if best != float('inf'):
        return best
    return min(point_segment_distance2(a, b, point) for a, b in segments)


def signed_distance_test_profile(point, profile, angles, grid_data):
    radius = math.hypot(point[0], point[1])
    boundary = radial_boundary_radius2(profile, angles, math.atan2(point[1], point[0]))
    distance = exact_indexed_boundary_distance(point, grid_data)
    return -distance if radius < boundary else distance


def disk_ring_collision_audit_test(poses=360):
    profile = cycloidal_test_profile()
    angles = prepare_star_boundary(profile)
    grid_data = build_test_segment_grid(profile)
    worst_clearance = float('inf')
    worst_center_distance = float('inf')
    overlap_count = 0
    inside_count = 0
    nearest_by_pose = []
    worst_pose = None
    for pose in range(poses):
        input_angle = TAU * pose / poses
        output_angle = -input_angle / N_LOBES
        center = polar2(ECC, input_angle)
        pose_nearest = float('inf')
        for pin_index in range(N_PINS):
            pin_world = polar2(RING_R, TAU * pin_index / N_PINS)
            relative = (pin_world[0] - center[0], pin_world[1] - center[1])
            pin_disk = rotate2d(relative, -output_angle)
            signed_distance = signed_distance_test_profile(pin_disk, profile, angles, grid_data)
            clearance = signed_distance - PIN_R
            if signed_distance < 0.0:
                inside_count += 1
            if clearance < 0.0:
                overlap_count += 1
            pose_nearest = min(pose_nearest, clearance)
            if clearance < worst_clearance:
                worst_clearance = clearance
                worst_center_distance = signed_distance
                worst_pose = (pose, pin_index, pin_disk)
        nearest_by_pose.append(pose_nearest)
    return {
        'overlap_count': overlap_count,
        'inside_count': inside_count,
        'minimum_clearance': worst_clearance,
        'minimum_center_distance': worst_center_distance,
        'maximum_pose_nearest': max(nearest_by_pose),
        'mean_pose_nearest': sum(nearest_by_pose) / len(nearest_by_pose),
        'worst_pose': worst_pose,
    }


def clockwise_regular_polygon(center, radius, sides):
    return [
        (center[0] + radius * math.cos(-TAU * index / sides),
         center[1] + radius * math.sin(-TAU * index / sides))
        for index in range(sides)
    ]


def point_in_clockwise_convex_polygon2(point, polygon):
    for index, a in enumerate(polygon):
        b = polygon[(index + 1) % len(polygon)]
        edge = (b[0] - a[0], b[1] - a[1])
        rel = (point[0] - a[0], point[1] - a[1])
        if cross2d(edge, rel) > 1.0e-10:
            return False
    return True


def output_pin_collision_audit_test(poses=360):
    worst_clearance = float('inf')
    overlap_count = 0
    outside_count = 0
    maximum_relative_radius = 0.0
    worst_pose = None
    for pose in range(poses):
        input_angle = TAU * pose / poses
        output_angle = -input_angle / N_LOBES
        disk_center = polar2(ECC, input_angle)
        for pin_index in range(OUTPUT_PIN_COUNT):
            beta = TAU * pin_index / OUTPUT_PIN_COUNT
            output_pin_world = polar2(OUTPUT_ORBIT_R, beta + output_angle)
            relative_world = (output_pin_world[0] - disk_center[0], output_pin_world[1] - disk_center[1])
            pin_disk = rotate2d(relative_world, -output_angle)
            bore_center = polar2(OUTPUT_ORBIT_R, beta)
            bore_loop = clockwise_regular_polygon(bore_center, TEST_BORE_POLYGON_R, TEST_BORE_SEGMENTS)
            inside = point_in_clockwise_convex_polygon2(pin_disk, bore_loop)
            boundary_distance = min(
                point_segment_distance2(bore_loop[index], bore_loop[(index + 1) % len(bore_loop)], pin_disk)
                for index in range(len(bore_loop))
            )
            clearance = boundary_distance - OUTPUT_PIN_R
            relative_center = (pin_disk[0] - bore_center[0], pin_disk[1] - bore_center[1])
            relative_radius = math.hypot(relative_center[0], relative_center[1])
            maximum_relative_radius = max(maximum_relative_radius, relative_radius)
            if not inside:
                outside_count += 1
                clearance = -boundary_distance - OUTPUT_PIN_R
            if clearance < 0.0:
                overlap_count += 1
            if clearance < worst_clearance:
                worst_clearance = clearance
                worst_pose = (pose, pin_index, relative_center, boundary_distance)
    return {
        'overlap_count': overlap_count,
        'outside_count': outside_count,
        'minimum_clearance': worst_clearance,
        'maximum_relative_radius': maximum_relative_radius,
        'worst_pose': worst_pose,
    }


def dot3(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def scale3(a, factor):
    return (a[0] * factor, a[1] * factor, a[2] * factor)


def rotate_z3(point, angle):
    c = math.cos(angle)
    s = math.sin(angle)
    return (point[0] * c - point[1] * s, point[0] * s + point[1] * c, point[2])


def mesh_triangle_vertices(mesh):
    return [triangle['vertices'] for triangle in mesh['triangles']]


def assembled_cycloidal_meshes(meshes, input_degrees):
    input_angle = math.radians(input_degrees)
    output_angle = -input_angle / N_LOBES
    disk_center = polar2(ECC, input_angle)

    def identity(point):
        return point

    def disk_transform(point):
        rotated = rotate_z3(point, output_angle)
        return (rotated[0] + disk_center[0], rotated[1] + disk_center[1], rotated[2] + 2.0)

    def cam_transform(point):
        x = point[0]
        y = -point[1]
        c = math.cos(input_angle)
        s = math.sin(input_angle)
        return (x * c - y * s, x * s + y * c, 22.0 - point[2])

    def carrier_transform(point):
        x = point[0]
        y = -point[1]
        c = math.cos(output_angle)
        s = math.sin(output_angle)
        return (x * c - y * s, x * s + y * c, 14.5 - point[2])

    transforms = {
        'ring_housing': identity,
        'disk': disk_transform,
        'eccentric_cam': cam_transform,
        'output_carrier': carrier_transform,
    }
    return dict(
        (key, [tuple(transforms[key](point) for point in triangle) for triangle in mesh_triangle_vertices(mesh)])
        for key, mesh in meshes.items()
    )


def triangle_axis_separated(triangle_a, triangle_b, axis):
    values_a = [dot3(point, axis) for point in triangle_a]
    values_b = [dot3(point, axis) for point in triangle_b]
    return max(values_a) < min(values_b) - 1.0e-10 or max(values_b) < min(values_a) - 1.0e-10


def projected_without_axis(point, drop_axis):
    if drop_axis == 0:
        return (point[1], point[2])
    if drop_axis == 1:
        return (point[0], point[2])
    return (point[0], point[1])


def coplanar_triangles_intersect(triangle_a, triangle_b, normal):
    drop_axis = max(range(3), key=lambda index: abs(normal[index]))
    projected_a = [projected_without_axis(point, drop_axis) for point in triangle_a]
    projected_b = [projected_without_axis(point, drop_axis) for point in triangle_b]
    for polygon in (projected_a, projected_b):
        for index in range(3):
            start = polygon[index]
            end = polygon[(index + 1) % 3]
            axis = (-(end[1] - start[1]), end[0] - start[0])
            values_a = [point[0] * axis[0] + point[1] * axis[1] for point in projected_a]
            values_b = [point[0] * axis[0] + point[1] * axis[1] for point in projected_b]
            if max(values_a) < min(values_b) - 1.0e-10 or max(values_b) < min(values_a) - 1.0e-10:
                return False
    return True


def triangles_intersect_3d(triangle_a, triangle_b):
    normal_a_raw = cross3(sub3(triangle_a[1], triangle_a[0]), sub3(triangle_a[2], triangle_a[0]))
    normal_b_raw = cross3(sub3(triangle_b[1], triangle_b[0]), sub3(triangle_b[2], triangle_b[0]))
    length_a = norm3(normal_a_raw)
    length_b = norm3(normal_b_raw)
    if length_a <= 1.0e-12 or length_b <= 1.0e-12:
        return False
    normal_a = scale3(normal_a_raw, 1.0 / length_a)
    normal_b = scale3(normal_b_raw, 1.0 / length_b)
    plane_offset = dot3(normal_a, triangle_a[0])
    coplanar = norm3(cross3(normal_a, normal_b)) <= 1.0e-7 and all(
        abs(dot3(normal_a, point) - plane_offset) <= 1.0e-7 for point in triangle_b
    )
    if coplanar:
        return coplanar_triangles_intersect(triangle_a, triangle_b, normal_a)

    edges_a = [
        sub3(triangle_a[1], triangle_a[0]),
        sub3(triangle_a[2], triangle_a[1]),
        sub3(triangle_a[0], triangle_a[2]),
    ]
    edges_b = [
        sub3(triangle_b[1], triangle_b[0]),
        sub3(triangle_b[2], triangle_b[1]),
        sub3(triangle_b[0], triangle_b[2]),
    ]
    axes = [normal_a, normal_b]
    for edge_a in edges_a:
        for edge_b in edges_b:
            axis = cross3(edge_a, edge_b)
            if norm3(axis) > 1.0e-11:
                axes.append(axis)
    for axis in axes:
        if triangle_axis_separated(triangle_a, triangle_b, axis):
            return False
    return True


def triangle_bounds(triangle):
    return (
        min(point[0] for point in triangle),
        min(point[1] for point in triangle),
        min(point[2] for point in triangle),
        max(point[0] for point in triangle),
        max(point[1] for point in triangle),
        max(point[2] for point in triangle),
    )


def union_bounds(first, second):
    return (
        min(first[0], second[0]),
        min(first[1], second[1]),
        min(first[2], second[2]),
        max(first[3], second[3]),
        max(first[4], second[4]),
        max(first[5], second[5]),
    )


def bounds_overlap(first, second):
    return (
        first[0] <= second[3] and second[0] <= first[3]
        and first[1] <= second[4] and second[1] <= first[4]
        and first[2] <= second[5] and second[2] <= first[5]
    )


class TriangleBVH(object):
    def __init__(self, triangles):
        self.triangles = triangles
        self.nodes = []
        self.root = self.build(list(range(len(triangles))))

    def build(self, indices):
        bounds = None
        for index in indices:
            triangle_box = triangle_bounds(self.triangles[index])
            bounds = triangle_box if bounds is None else union_bounds(bounds, triangle_box)
        node_index = len(self.nodes)
        self.nodes.append(None)
        if len(indices) <= 4:
            self.nodes[node_index] = (bounds, indices, None, None)
            return node_index
        spans = (bounds[3] - bounds[0], bounds[4] - bounds[1], bounds[5] - bounds[2])
        split_axis = max(range(3), key=lambda axis: spans[axis])
        indices.sort(key=lambda index: sum(point[split_axis] for point in self.triangles[index]) / 3.0)
        middle = len(indices) // 2
        left = self.build(indices[:middle])
        right = self.build(indices[middle:])
        self.nodes[node_index] = (bounds, [], left, right)
        return node_index

    def candidate_pairs(self, other):
        stack = [(self.root, other.root)]
        while stack:
            index_a, index_b = stack.pop()
            node_a = self.nodes[index_a]
            node_b = other.nodes[index_b]
            if not bounds_overlap(node_a[0], node_b[0]):
                continue
            leaf_a = node_a[2] is None
            leaf_b = node_b[2] is None
            if leaf_a and leaf_b:
                for triangle_a in node_a[1]:
                    for triangle_b in node_b[1]:
                        yield triangle_a, triangle_b
            elif leaf_a:
                stack.append((index_a, node_b[2]))
                stack.append((index_a, node_b[3]))
            elif leaf_b:
                stack.append((node_a[2], index_b))
                stack.append((node_a[3], index_b))
            else:
                stack.append((node_a[2], node_b[2]))
                stack.append((node_a[2], node_b[3]))
                stack.append((node_a[3], node_b[2]))
                stack.append((node_a[3], node_b[3]))


def nonhorizontal_triangles(triangles):
    return [
        triangle for triangle in triangles
        if max(point[2] for point in triangle) - min(point[2] for point in triangle) > 1.0e-7
    ]


def assembled_wall_collision_report(meshes, input_degrees):
    assembled = assembled_cycloidal_meshes(meshes, input_degrees)
    walls = dict((key, nonhorizontal_triangles(triangles)) for key, triangles in assembled.items())
    trees = dict((key, TriangleBVH(triangles)) for key, triangles in walls.items())
    names = sorted(walls)
    collisions = []
    candidate_count = 0
    pair_summaries = {}
    for first_index, first in enumerate(names):
        for second in names[first_index + 1:]:
            pair_count = 0
            pair_collisions = []
            for index_a, index_b in trees[first].candidate_pairs(trees[second]):
                pair_count += 1
                if triangles_intersect_3d(walls[first][index_a], walls[second][index_b]):
                    if len(pair_collisions) < 8:
                        pair_collisions.append((index_a, index_b))
            candidate_count += pair_count
            pair_summaries[(first, second)] = {
                'candidate_pairs': pair_count,
                'collisions': pair_collisions,
            }
            collisions.extend((first, second, item) for item in pair_collisions)
    return {
        'input_degrees': input_degrees,
        'candidate_count': candidate_count,
        'collisions': collisions,
        'pair_summaries': pair_summaries,
    }


# ---------------------------------------------------------------------------
# STL geometry tests
# ---------------------------------------------------------------------------


class StlGeometryTests(unittest.TestCase):
    FILES = {
        'ring_housing': 'cycloidal_ring_housing_11p.stl',
        'disk': 'cycloidal_disk_10lobe.stl',
        'eccentric_cam': 'cycloidal_eccentric_cam.stl',
        'output_carrier': 'cycloidal_output_carrier.stl',
    }
    EXPECTED_TRIANGLES = {
        'ring_housing': 6400,
        'disk': 7508,
        'eccentric_cam': 2300,
        'output_carrier': 3264,
    }
    EXPECTED_BYTES = {
        key: 84 + count * 50 for key, count in EXPECTED_TRIANGLES.items()
    }

    @classmethod
    def setUpClass(cls):
        cls.files = {key: CAD / name for key, name in cls.FILES.items()}
        cls.meshes = {}
        for key, path in cls.files.items():
            if not path.is_file():
                raise unittest.SkipTest('missing generated STL ' + path.name + '; run cad/generate_cycloidal.py')
            cls.meshes[key] = read_binary_stl(path)
        cls.dimensions = json.loads((CAD / 'dimensions.json').read_text(encoding='ascii'))

    def test_binary_stl_exact_byte_length_and_structure(self):
        for key, mesh in self.meshes.items():
            with self.subTest(mesh=key):
                self.assertEqual(self.EXPECTED_TRIANGLES[key], mesh['count'])
                self.assertEqual(self.EXPECTED_BYTES[key], len(mesh['data']))
                self.assertEqual(84 + mesh['count'] * 50, len(mesh['data']))
                self.assertGreater(mesh['count'], 1000)
                self.assertEqual(80, len(mesh['data'][:80]))
                for triangle in mesh['triangles']:
                    self.assertEqual(0, triangle['attribute'])
                    self.assertEqual(3, len(triangle['vertices']))

    def test_zero_degenerate_triangles_and_consistent_outward_normals(self):
        for key, mesh in self.meshes.items():
            with self.subTest(mesh=key):
                worst_error = 0.0
                for triangle in mesh['triangles']:
                    a, b, c = triangle['vertices']
                    cross = cross3(sub3(b, a), sub3(c, a))
                    length = norm3(cross)
                    self.assertGreater(length, 1.0e-10, 'degenerate triangle in ' + key)
                    geometric = (cross[0] / length, cross[1] / length, cross[2] / length)
                    stored = triangle['normal']
                    error = max(abs(geometric[index] - stored[index]) for index in range(3))
                    worst_error = max(worst_error, error)
                    self.assertLess(error, 5.0e-5, 'stored normal inconsistent with triangle winding')
                self.assertGreater(worst_error, 0.0, 'test did not inspect real normal rounding')

    def test_watertight_manifold_edges_exactly_two_triangles(self):
        for key, mesh in self.meshes.items():
            with self.subTest(mesh=key):
                undirected = {}
                directed = {}
                for triangle in mesh['triangles']:
                    vertices = triangle['vertices']
                    for edge_index in range(3):
                        a = vertices[edge_index]
                        b = vertices[(edge_index + 1) % 3]
                        directed[(a, b)] = directed.get((a, b), 0) + 1
                        undirected_key = (a, b) if a <= b else (b, a)
                        undirected[undirected_key] = undirected.get(undirected_key, 0) + 1
                bad_undirected = [edge for edge, count in undirected.items() if count != 2]
                bad_directed = []
                for edge, count in directed.items():
                    reverse = (edge[1], edge[0])
                    if count != 1 or directed.get(reverse, 0) != 1:
                        bad_directed.append(edge)
                self.assertEqual([], bad_undirected, 'non-manifold undirected edges')
                self.assertEqual([], bad_directed, 'oriented edge mismatch')
                self.assertEqual(mesh['count'] * 3 // 2, len(undirected))

    def test_direct_binary_stl_regression_single_shell_flat_bed_and_zero_overhang(self):
        for key, mesh in self.meshes.items():
            with self.subTest(mesh=key):
                topology = welded_topology_report(mesh)
                orientation = print_orientation_report(mesh)
                self.assertEqual(1, topology['shell_count'], 'part must be one face-connected shell')
                self.assertEqual(0, topology['boundary_edges'], 'part must have zero boundary edges')
                self.assertEqual(0, topology['nonmanifold_edges'], 'part must have zero non-manifold edges')
                self.assertEqual(0, topology['inconsistently_oriented_edges'], 'part must have consistent winding')
                self.assertEqual(0, topology['degenerate_triangles'], 'part must have zero degenerate triangles')
                self.assertAlmostEqual(0.0, orientation['zmin_mm'], places=6)
                self.assertGreater(orientation['bed_contact_area_mm2'], 1.0, 'part must have real planar bed contact')
                self.assertEqual(0.0, orientation['over45_area_mm2'], 'part must have zero over-45-degree overhang area')
                self.assertLessEqual(orientation['maximum_downward_angle_deg'], 45.0 + 1.0e-7)

    def test_positive_signed_volume_matches_dimensions_and_triangle_counts(self):
        for key, mesh in self.meshes.items():
            with self.subTest(mesh=key):
                expected = self.dimensions['parts'][key]['stl']
                volume = sum(signed_volume(triangle['vertices']) for triangle in mesh['triangles'])
                self.assertGreater(volume, 0.0)
                self.assertEqual(expected['triangles'], mesh['count'])
                self.assertEqual(expected['bytes'], len(mesh['data']))
                self.assertAlmostEqual(expected['signed_volume_mm3'], volume, delta=max(0.02, abs(volume) * 1.0e-5))

    def test_generator_regenerates_byte_identical_artifacts(self):
        artifacts = [CAD / name for name in self.FILES.values()] + [CAD / 'dimensions.json']
        before = {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in artifacts}
        with tempfile.TemporaryDirectory(prefix='cycloidal-generator-') as temporary:
            temporary_cad = Path(temporary)
            shutil.copy2(CAD / 'generate_cycloidal.py', temporary_cad / 'generate_cycloidal.py')
            subprocess.check_output(
                [sys.executable, str(temporary_cad / 'generate_cycloidal.py')],
                cwd=str(temporary_cad),
                stderr=subprocess.STDOUT,
                text=True,
            )
            after = {
                path.name: hashlib.sha256((temporary_cad / path.name).read_bytes()).hexdigest()
                for path in artifacts
            }
        self.assertEqual(before, after, 'generator output is not deterministic byte for byte')

    def test_exact_reducer_dimensions_ratio_undercut_bores_and_print_settings(self):
        data = self.dimensions
        mechanism = data['mechanism']
        self.assertEqual(11, mechanism['N_pins'])
        self.assertEqual(10, mechanism['N_lobes'])
        self.assertEqual('10:1', mechanism['exact_reduction_ratio'])
        self.assertEqual(10.0, mechanism['exact_reduction_ratio_numeric'])
        self.assertAlmostEqual(-0.1, mechanism['signed_output_over_input'], places=12)
        self.assertEqual('output_angle = -input_angle / N_lobes', mechanism['output_angle_equation'])
        self.assertEqual(36.0, mechanism['ring_pitch_radius_R_mm'])
        self.assertEqual(3.0, mechanism['ring_pin_radius_r_p_mm'])
        self.assertEqual(2.0, mechanism['eccentricity_e_mm'])
        self.assertEqual(0.25, mechanism['pin_to_lobe_clearance_mm'])
        check = mechanism['no_undercut_check']
        self.assertEqual('e * N_pins < R', check['condition'])
        self.assertEqual(22.0, check['e_times_N_pins_mm'])
        self.assertEqual(36.0, check['R_mm'])
        self.assertEqual(14.0, check['margin_mm'])
        self.assertTrue(check['passed'])
        bore = data['parts']['disk']['output_bores']
        self.assertEqual('D_out_pin + 2e + 0.30 mm', bore['diameter_formula'])
        self.assertAlmostEqual(10.3, bore['ideal_inscribed_diameter_mm'], places=12)
        self.assertEqual(5, bore['count'])
        compensation = data['verification']['inscribed_bore_compensation']
        self.assertEqual(72, compensation['segments'])
        self.assertGreater(compensation['circumradius_multiplier'], 1.0)
        self.assertIn('layer_height_mm', data['print_settings'])
        self.assertIn('zero support', data['print_settings']['orientation'])

    def test_cam_eccentricity_is_exactly_two_mm_in_stl(self):
        mesh = self.meshes['eccentric_cam']
        outer_cam_points = set()
        for triangle in mesh['triangles']:
            for vertex in triangle['vertices']:
                if abs(vertex[2] - 14.0) < 0.02:
                    outer_cam_points.add((vertex[0], vertex[1]))
        self.assertGreaterEqual(len(outer_cam_points), 100)
        min_x = min(point[0] for point in outer_cam_points)
        max_x = max(point[0] for point in outer_cam_points)
        min_y = min(point[1] for point in outer_cam_points)
        max_y = max(point[1] for point in outer_cam_points)
        center_x = (min_x + max_x) / 2.0
        center_y = (min_y + max_y) / 2.0
        self.assertAlmostEqual(2.0, center_x, delta=2.0e-5)
        self.assertAlmostEqual(0.0, center_y, delta=2.0e-5)
        radii = [math.hypot(point[0] - center_x, point[1] - center_y) for point in outer_cam_points]
        cam_radii = [radius for radius in radii if radius > 7.5]
        self.assertEqual(144, len(cam_radii), 'the outer eccentric cam loop should have 144 wall vertices')
        self.assertAlmostEqual(8.0, sum(cam_radii) / len(cam_radii), delta=3.0e-4)
        self.assertAlmostEqual(2.0, self.dimensions['parts']['eccentric_cam']['exact_center_distance_from_input_axis_mm'], places=12)

    def test_output_bore_inscribed_compensation_is_present_in_disk_stl(self):
        mesh = self.meshes['disk']
        center = (20.0, 0.0)
        bore_points = set()
        for triangle in mesh['triangles']:
            for vertex in triangle['vertices']:
                if abs(vertex[2] - 5.0) < 0.02:
                    radius = math.hypot(vertex[0] - center[0], vertex[1] - center[1])
                    if 4.8 <= radius <= 5.35:
                        bore_points.add((vertex[0], vertex[1]))
        self.assertEqual(72, len(bore_points), 'first output bore should expose one 72-sided boundary')
        ordered = sorted(bore_points, key=lambda point: math.atan2(point[1] - center[1], point[0] - center[0]) % TAU)
        inscribed = []
        for index, a in enumerate(ordered):
            b = ordered[(index + 1) % len(ordered)]
            inscribed.append(point_segment_distance2(a, b, center))
        self.assertAlmostEqual(5.15, min(inscribed), delta=2.0e-5)
        self.assertGreaterEqual(min(inscribed), 5.14999)


# ---------------------------------------------------------------------------
# Exact kinematics and collision tests
# ---------------------------------------------------------------------------


class CycloidalKinematicsCollisionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dimensions = json.loads((CAD / 'dimensions.json').read_text(encoding='ascii'))
        cls.disk_audit = disk_ring_collision_audit_test(360)
        cls.output_audit = output_pin_collision_audit_test(360)

    def test_exact_reduction_ratio_and_signed_output_equation(self):
        for input_degrees in (0.0, 1.0, 17.5, 90.0, 179.0, 360.0, 721.0):
            input_angle = math.radians(input_degrees)
            output_angle = -input_angle / N_LOBES
            self.assertAlmostEqual(-input_degrees / 10.0, math.degrees(output_angle), places=12)
        self.assertEqual('output_angle = -input_angle / N_lobes', self.dimensions['mechanism']['output_angle_equation'])
        self.assertAlmostEqual(-0.1, self.dimensions['mechanism']['signed_output_over_input'], places=12)

    def test_no_undercut_condition_is_exact_and_positive(self):
        self.assertLess(ECC * N_PINS, RING_R)
        self.assertEqual(22.0, ECC * N_PINS)
        self.assertEqual(14.0, RING_R - ECC * N_PINS)
        self.assertTrue(self.dimensions['mechanism']['no_undercut_check']['passed'])

    def test_zero_disk_to_ring_pin_overlap_across_360_poses(self):
        audit = self.disk_audit
        self.assertEqual(0, audit['inside_count'])
        self.assertEqual(0, audit['overlap_count'])
        self.assertGreater(audit['minimum_clearance'], 0.24)
        self.assertLess(audit['minimum_clearance'], 0.26)
        self.assertLess(audit['maximum_pose_nearest'], 0.26)
        recorded = self.dimensions['verification']['disk_to_ring_pin_collision_audit']
        self.assertEqual(360, recorded['poses_checked'])
        self.assertEqual(0, recorded['overlap_count'])
        self.assertEqual(0, recorded['pin_center_inside_profile_count'])
        self.assertTrue(recorded['zero_overlap_verified'])
        self.assertAlmostEqual(recorded['minimum_pin_to_lobe_clearance_mm'], audit['minimum_clearance'], delta=2.0e-9)
        self.assertAlmostEqual(3.25, audit['minimum_center_distance'], delta=0.003)

    def test_zero_output_pin_to_bore_overlap_across_360_poses(self):
        audit = self.output_audit
        self.assertEqual(0, audit['outside_count'])
        self.assertEqual(0, audit['overlap_count'])
        self.assertAlmostEqual(0.15, audit['minimum_clearance'], places=9)
        self.assertAlmostEqual(2.0, audit['maximum_relative_radius'], places=9)
        recorded = self.dimensions['verification']['output_pin_to_bore_collision_audit']
        self.assertEqual(360, recorded['poses_checked'])
        self.assertEqual(0, recorded['overlap_count'])
        self.assertEqual(0, recorded['outside_bore_count'])
        self.assertTrue(recorded['zero_overlap_verified'])
        self.assertAlmostEqual(recorded['minimum_output_pin_to_bore_clearance_mm'], audit['minimum_clearance'], delta=2.0e-9)
        self.assertAlmostEqual(0.15, recorded['theoretical_radial_clearance_mm'], places=12)

    def test_epitrochoid_reference_values_and_curvature_guards(self):
        first = cycloidal_test_profile(1440)[0]
        self.assertAlmostEqual(30.75, first[0], places=9)
        self.assertAlmostEqual(0.0, first[1], places=9)
        radii = [math.hypot(point[0], point[1]) for point in cycloidal_test_profile(1440)]
        self.assertAlmostEqual(30.75, min(radii), places=8)
        self.assertAlmostEqual(34.75, max(radii), places=8)
        center_locus_radius_min = RING_R - ECC
        center_locus_radius_max = RING_R + ECC
        self.assertEqual(34.0, center_locus_radius_min)
        self.assertEqual(38.0, center_locus_radius_max)


class AxialAssemblyStackTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dimensions = json.loads((CAD / 'dimensions.json').read_text(encoding='ascii'))
        cls.stack = cls.dimensions['verification']['output_carrier_axial_stack_audit']

    def test_output_carrier_stack_has_exact_datums_spacer_insertion_and_end_clearance(self):
        datums = self.stack['assembly_datums']
        self.assertEqual(2.0, datums['housing_floor_top_z_mm'])
        self.assertEqual(9.0, datums['housing_top_deck_z_mm'])
        self.assertEqual(2.0, datums['disk_bottom_z_mm'])
        self.assertEqual(7.0, datums['disk_top_z_mm'])
        self.assertEqual(2.0, datums['cam_shoulder_z_mm'])
        self.assertEqual([2.0, 8.0], datums['cam_z_range_mm'])
        self.assertEqual(9.0, datums['carrier_spacer_seat_z_mm'])
        self.assertEqual(10.5, datums['carrier_plate_underside_z_mm'])
        self.assertEqual(14.5, datums['carrier_plate_top_z_mm'])
        self.assertEqual(2.5, datums['carrier_pin_tip_z_mm'])
        clearances = self.stack['clearances_mm']
        self.assertAlmostEqual(1.5, self.dimensions['parts']['output_carrier']['spacer_height_mm'], places=12)
        self.assertAlmostEqual(4.5, clearances['pin_insertion_depth_in_disk_mm'], places=12)
        self.assertAlmostEqual(0.5, clearances['pin_end_clearance_to_housing_floor_mm'], places=12)

    def test_output_carrier_retention_and_zero_collision_clearances_are_positive(self):
        self.assertTrue(self.stack['zero_unintended_collision_verified'])
        self.assertIn('thumb dial captures the carrier', self.stack['retention_method'])
        self.assertEqual(3, len(self.stack['assembly_order']))
        clearances = self.stack['clearances_mm']
        for name, value in sorted(clearances.items()):
            with self.subTest(clearance=name):
                self.assertGreater(value, 0.0)
        self.assertAlmostEqual(1.5, clearances['dial_to_carrier_top_lift_clearance_mm'], places=12)
        self.assertAlmostEqual(3.0, clearances['pin_engagement_at_full_dial_capture_lift_mm'], places=12)
        self.assertAlmostEqual(0.75, clearances['center_hole_to_cam_radial_clearance_mm'], places=12)
        self.assertAlmostEqual(0.8, clearances['dial_capture_overlap_mm'], places=12)
        self.assertAlmostEqual(2.0, clearances['spacer_to_ring_pin_radial_clearance_mm'], places=12)
        self.assertAlmostEqual(0.25, clearances['input_shaft_to_housing_bore_radial_clearance_mm'], places=12)
        self.assertAlmostEqual(0.125, clearances['cam_to_disk_center_bore_radial_clearance_mm'], places=12)

    def test_input_cam_print_orientation_preserves_the_assembly_shoulder_without_overhang(self):
        cam = self.dimensions['parts']['eccentric_cam']
        self.assertEqual('dial flat on the build plate; the part is inverted relative to the assembly', cam['print_orientation'])
        self.assertEqual([14.0, 20.0], cam['cam_z_range_print_mm'])
        self.assertEqual([2.0, 8.0], cam['cam_z_range_assembly_mm'])
        self.assertEqual(2.0, cam['cam_shoulder_assembly_z_mm'])
        self.assertEqual(16.0, cam['dial_underside_assembly_z_mm'])
        self.assertEqual(21.6, cam['total_height_mm'])


class AssembledMeshCollisionTests(unittest.TestCase):
    FILES = {
        'ring_housing': 'cycloidal_ring_housing_11p.stl',
        'disk': 'cycloidal_disk_10lobe.stl',
        'eccentric_cam': 'cycloidal_eccentric_cam.stl',
        'output_carrier': 'cycloidal_output_carrier.stl',
    }

    @classmethod
    def setUpClass(cls):
        cls.meshes = {key: read_binary_stl(CAD / name) for key, name in cls.FILES.items()}
        cls.dimensions = json.loads((CAD / 'dimensions.json').read_text(encoding='ascii'))

    def test_assembled_wall_triangles_have_zero_collisions_at_representative_poses(self):
        total_candidates = 0
        for input_degrees in (0.0, 117.0):
            with self.subTest(input_degrees=input_degrees):
                report = assembled_wall_collision_report(self.meshes, input_degrees)
                total_candidates += report['candidate_count']
                self.assertEqual([], report['collisions'])
                for pair, summary in sorted(report['pair_summaries'].items()):
                    with self.subTest(pair=pair):
                        self.assertEqual([], summary['collisions'])
        self.assertGreater(total_candidates, 30000)

    def test_assembled_mesh_datums_center_hole_and_environment_clearance_are_real(self):
        assembled = assembled_cycloidal_meshes(self.meshes, 0.0)
        z_values = {
            key: [point[2] for triangle in triangles for point in triangle]
            for key, triangles in assembled.items()
        }
        self.assertAlmostEqual(0.0, min(z_values['ring_housing']), delta=2.0e-5)
        self.assertAlmostEqual(9.0, max(z_values['ring_housing']), delta=2.0e-5)
        self.assertAlmostEqual(2.0, min(z_values['disk']), delta=2.0e-5)
        self.assertAlmostEqual(7.0, max(z_values['disk']), delta=2.0e-5)
        self.assertAlmostEqual(0.4, min(z_values['eccentric_cam']), delta=2.0e-5)
        self.assertAlmostEqual(22.0, max(z_values['eccentric_cam']), delta=2.0e-5)
        self.assertAlmostEqual(2.5, min(z_values['output_carrier']), delta=2.0e-5)
        self.assertAlmostEqual(14.5, max(z_values['output_carrier']), delta=2.0e-5)
        self.assertGreater(min(z_values['eccentric_cam']), min(z_values['ring_housing']))
        self.assertAlmostEqual(0.5, min(z_values['output_carrier']) - 2.0, delta=2.0e-5)

        plate_vertices = [
            point for triangle in assembled['output_carrier'] for point in triangle
            if 10.5 - 1.0e-5 <= point[2] <= 14.5 + 1.0e-5
        ]
        plate_radii = [math.hypot(point[0], point[1]) for point in plate_vertices]
        center_hole_radius = min(plate_radii)
        self.assertAlmostEqual(10.75, center_hole_radius, delta=3.0e-5)
        hole_wall_vertices = [
            point for point in plate_vertices
            if abs(math.hypot(point[0], point[1]) - 10.75) < 2.0e-4
        ]
        self.assertGreaterEqual(len(hole_wall_vertices), 100)

        dial_vertices = [
            point for triangle in assembled['eccentric_cam'] for point in triangle
            if 16.0 - 1.0e-5 <= point[2] <= 22.0 + 1.0e-5
        ]
        outer_dial_radii = [
            math.hypot(point[0], point[1]) for point in dial_vertices
            if math.hypot(point[0], point[1]) > 10.0
        ]
        self.assertAlmostEqual(11.55, min(outer_dial_radii), delta=3.0e-4)
        self.assertGreater(min(outer_dial_radii) - center_hole_radius, 0.75)
        self.assertAlmostEqual(1.5, 16.0 - max(z_values['output_carrier']), delta=2.0e-5)
        clearances = self.dimensions['verification']['output_carrier_axial_stack_audit']['clearances_mm']
        self.assertAlmostEqual(0.4, clearances['input_shaft_tip_to_housing_bottom_clearance_mm'], places=12)


# ---------------------------------------------------------------------------
# Browser smoke tests
# ---------------------------------------------------------------------------


@unittest.skipUnless(os.environ.get('CYCLOIDAL_RUN_BROWSER_TESTS') == '1', 'browser smoke tests are opt-in and disabled by default')
class BrowserSmokeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        chrome_executable()

    def assert_clean_browser(self, browser):
        self.assertEqual([], browser_error_messages(browser.events), 'browser emitted JavaScript/console errors')
        self.assertEqual([], external_network_requests(browser.events), 'page emitted external network requests')

    def test_initial_render_math_digest_guard_and_force_diagram_are_clean(self):
        with local_static_server() as url, headless_chrome() as browser:
            browser.call('Emulation.setDeviceMetricsOverride', {'width': 320, 'height': 700, 'deviceScaleFactor': 2, 'mobile': True})
            browser.navigate(url)
            browser.wait_until("document.readyState === 'complete' && document.getElementById('status-line').textContent.includes('Meshing audit ready')", timeout=12)
            browser.pump_events(0.25)
            state = browser.evaluate("""({
              status: document.getElementById('status-line').textContent,
              innerWidth: window.innerWidth,
              documentWidth: Math.max(document.documentElement.scrollWidth, document.body.scrollWidth),
              horizontalOverflow: Math.max(document.documentElement.scrollWidth, document.body.scrollWidth) - window.innerWidth,
              rangeHeights: Array.from(document.querySelectorAll('input[type="range"]')).map(function(input) { return input.getBoundingClientRect().height; }),
              eyebrowCount: document.querySelectorAll('.eyebrow, .section-kicker').length,
              digest: document.getElementById('design-digest').textContent,
              pins: document.getElementById('pin-count-output').textContent,
              ratio: document.getElementById('ratio-output').textContent,
              signedRatio: document.getElementById('signed-ratio-output').textContent,
              bore: document.getElementById('output-bore-output').textContent,
              relativeOrbit: document.getElementById('relative-orbit-output').textContent,
              outputClearance: document.getElementById('output-clearance-output').textContent,
              undercut: document.getElementById('undercut-status').textContent,
              geometry: document.getElementById('geometry-status').textContent,
              force: document.getElementById('contact-force-output').textContent,
              motion: document.getElementById('motion-readout').textContent,
              canvasWidth: document.getElementById('cycloid-canvas').width,
              shaAbc: CycloidalMath.sha256Hex('abc'),
              jsOutputAngle: CycloidalMath.outputAngle(20 * Math.PI, {}),
              jsClearance: CycloidalMath.outputPinClearance({}),
              jsOffsetZero: CycloidalMath.cycloidalOffsetPoint(0, {}),
              resources: performance.getEntriesByType('resource').map(function(entry) { return entry.name; })
            })""")
            self.assertIn('10 lobes, 11 pins, exact 10:1 reducer', state['status'])
            self.assertEqual(320, state['innerWidth'])
            self.assertEqual(320, state['documentWidth'])
            self.assertEqual(0, state['horizontalOverflow'])
            self.assertEqual(0, state['eyebrowCount'])
            self.assertTrue(all(height >= 24 for height in state['rangeHeights']), state['rangeHeights'])
            self.assertRegex(state['digest'], r'^[0-9a-f]{64}$')
            self.assertEqual('11 pins', state['pins'])
            self.assertEqual('10:1', state['ratio'])
            self.assertEqual('-0.1', state['signedRatio'])
            self.assertEqual('10.3 mm', state['bore'])
            self.assertEqual('2 mm radius', state['relativeOrbit'])
            self.assertEqual('0.15 mm', state['outputClearance'])
            self.assertIn('PASS', state['undercut'])
            self.assertIn('22 mm < R = 36 mm', state['undercut'])
            self.assertIn('margin 14 mm', state['undercut'])
            self.assertIn('PASS', state['geometry'])
            self.assertIn('nearest ring pin', state['force'])
            self.assertIn('output carrier -0.1 turn', state['motion'])
            self.assertGreaterEqual(state['canvasWidth'], 360)
            self.assertEqual('ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad', state['shaAbc'])
            self.assertAlmostEqual(-2.0 * math.pi, state['jsOutputAngle'], places=12)
            self.assertAlmostEqual(0.15, state['jsClearance'], places=12)
            self.assertAlmostEqual(30.75, state['jsOffsetZero']['x'], places=9)
            self.assertAlmostEqual(0.0, state['jsOffsetZero']['y'], places=9)
            loopback_prefix = 'http' + '://127.0.0.1:'
            for resource in state['resources']:
                self.assertTrue(resource.startswith(loopback_prefix), 'non-loopback resource ' + resource)

            initial_digest = state['digest']
            custom = browser.evaluate("""
              document.getElementById('eccentricity').value = '5';
              document.getElementById('eccentricity').dispatchEvent(new Event('input', {bubbles:true}));
              ({
                undercut: document.getElementById('undercut-status').textContent,
                geometry: document.getElementById('geometry-status').textContent,
                bore: document.getElementById('output-bore-output').textContent,
                digest: document.getElementById('design-digest').textContent,
                status: document.getElementById('status-line').textContent
              })
            """)
            self.assertIn('GUARD', custom['undercut'])
            self.assertIn('not printable', custom['geometry'])
            self.assertIn('Undercut guard active', custom['status'])
            self.assertEqual('16.3 mm', custom['bore'])
            self.assertNotEqual(initial_digest, custom['digest'])

            restored = browser.evaluate("""
              document.getElementById('default-design').click();
              ({
                status: document.getElementById('status-line').textContent,
                undercut: document.getElementById('undercut-status').textContent,
                digest: document.getElementById('design-digest').textContent
              })
            """)
            self.assertIn('Audited printable reducer loaded', restored['status'])
            self.assertIn('PASS', restored['undercut'])
            self.assertEqual(initial_digest, restored['digest'])
            browser.pump_events(0.2)

            browser.call('Emulation.setEmulatedMedia', {'features': [{'name': 'prefers-reduced-motion', 'value': 'reduce'}]})
            browser.navigate(url)
            browser.wait_until("document.readyState === 'complete' && document.getElementById('status-line').textContent.includes('Meshing audit ready')", timeout=12)
            reduced = browser.evaluate("""({
              matches: matchMedia('(prefers-reduced-motion: reduce)').matches,
              toggleText: document.getElementById('toggle-animation').textContent
            })""")
            self.assertTrue(reduced['matches'])
            self.assertEqual('Resume animation', reduced['toggleText'])
            self.assert_clean_browser(browser)

    def test_realtime_judge_demo_early_cancel_and_full_completion_are_clean(self):
        with local_static_server() as url, headless_chrome() as browser:
            browser.navigate(url)
            browser.wait_until("document.readyState === 'complete' && document.getElementById('status-line').textContent.includes('Meshing audit ready')", timeout=12)

            browser.evaluate("document.getElementById('judge-demo').click(); true")
            time.sleep(1.35)
            browser.pump_events(0.05)
            running = browser.evaluate(demo_state_script())
            self.assertTrue(running['startDisabled'], 'start button should be disabled while the demo runs')
            self.assertFalse(running['cancelDisabled'], 'cancel control should be enabled while the demo runs')
            self.assertIn('Phase 1 of 3', running['status'])
            self.assertIn('Offset Epitrochoid Geometry', running['status'])
            self.assertRegex(running['countdown'], r'^2[0-9]\.[0-9] s$')

            browser.evaluate("document.getElementById('cancel-demo').click(); true")
            browser.pump_events(0.15)
            cancelled = browser.evaluate(demo_state_script())
            self.assertFalse(cancelled['startDisabled'], 'cancel should re-enable demo start')
            self.assertTrue(cancelled['cancelDisabled'], 'cancel should disable itself after use')
            self.assertIn('cancelled', cancelled['status'].lower())
            self.assertIn('No combined audit digest was emitted', cancelled['status'])
            self.assertNotRegex(cancelled['status'], r'combined audit [0-9a-f]{8}')
            cancelled_status = cancelled['status']
            time.sleep(0.7)
            browser.pump_events(0.05)
            after_cancel = browser.evaluate(demo_state_script())
            self.assertEqual(cancelled_status, after_cancel['status'], 'cancelled demo interval continued running')
            self.assertNotIn('Judge demo complete', after_cancel['status'])
            self.assertEqual('not emitted', after_cancel['digest'])

            browser.evaluate("document.getElementById('judge-demo').click(); true")
            browser.wait_until("document.getElementById('demo-status').textContent.includes('Phase 2 of 3')", timeout=13)
            phase_two = browser.evaluate(demo_state_script())
            self.assertIn('Exact 10:1 Signed Reduction', phase_two['status'])
            browser.wait_until("document.getElementById('demo-status').textContent.includes('Phase 3 of 3')", timeout=12)
            phase_three = browser.evaluate(demo_state_script())
            self.assertIn('Contact and Clearance Audit', phase_three['status'])
            browser.wait_until("document.getElementById('demo-status').textContent.includes('Judge demo complete')", timeout=13)
            browser.pump_events(0.1)
            finished = browser.evaluate(demo_state_script())
            self.assertEqual('Done', finished['countdown'])
            self.assertEqual('100%', finished['progress'])
            self.assertEqual('Replay 30-second Judge Demo', finished['startText'])
            self.assertFalse(finished['startDisabled'])
            self.assertTrue(finished['cancelDisabled'], 'cancel should be disabled after natural completion')
            self.assertRegex(finished['digest'], r'^[0-9a-f]{64}$')
            self.assertIn('Geometry, exact reduction, and contact-clearance audits closed', finished['status'])

            self.assert_clean_browser(browser)


# ---------------------------------------------------------------------------
# Static privacy, offline, documentation, and repository hygiene tests
# ---------------------------------------------------------------------------


def read_text(relative):
    return (ROOT / relative).read_text(encoding='utf-8')


def repo_files():
    ignored_parts = {'.git', '__pycache__'}
    result = []
    for path in ROOT.rglob('*'):
        if not path.is_file():
            continue
        if ignored_parts.intersection(path.parts):
            continue
        if path.name == '.DS_Store':
            continue
        result.append(path)
    return result


class StaticHygieneTests(unittest.TestCase):
    def test_required_deliverable_files_present(self):
        required = [
            'index.html', 'styles.css', 'src/cycloidal-math.js', 'src/app.js',
            'cad/generate_cycloidal.py', 'cad/cycloidal_ring_housing_11p.stl',
            'cad/cycloidal_disk_10lobe.stl', 'cad/cycloidal_eccentric_cam.stl',
            'cad/cycloidal_output_carrier.stl', 'cad/dimensions.json',
            'README.md', 'INSTRUCTABLES_WORKSHEET.md', 'tests/test_suite.py',
            'LICENSE', '.gitignore', 'favicon.svg'
        ]
        missing = [name for name in required if not (ROOT / name).is_file()]
        self.assertEqual([], missing, 'missing required deliverables')

    def test_docs_are_ascii_only(self):
        for relative in ('README.md', 'INSTRUCTABLES_WORKSHEET.md', 'LICENSE'):
            read_text(relative).encode('ascii')

    def test_html_asset_references_are_local_and_exist(self):
        html = read_text('index.html')
        canonical_url = 'https' + '://aariv.xyz/cycloidal-drive-lab/'
        refs = re.findall(r'\b(?:src|href)=["\']([^"\']+)["\']', html)
        self.assertGreaterEqual(len(refs), 6)
        bad = []
        for ref in refs:
            if ref.startswith('#') or ref == canonical_url:
                continue
            if not ref.startswith('./'):
                bad.append(ref)
                continue
            self.assertTrue((ROOT / ref[2:]).is_file(), 'missing referenced asset ' + ref)
        self.assertEqual([], bad, 'non-local HTML references')

    def test_content_security_policy_blocks_network_embedding(self):
        html = read_text('index.html')
        self.assertIn('Content-Security-Policy', html)
        for token in ("connect-src 'none'", "object-src 'none'", "base-uri 'none'", "form-action 'none'", "script-src 'self'", "style-src 'self'"):
            self.assertIn(token, html)

    def test_scripts_are_local_deferred_and_plain(self):
        html = read_text('index.html')
        math_pos = html.index('<script src="./src/cycloidal-math.js" defer>')
        app_pos = html.index('<script src="./src/app.js" defer>')
        self.assertLess(math_pos, app_pos)
        self.assertNotIn('type="module"', html)
        for relative in ('src/cycloidal-math.js', 'src/app.js'):
            text = read_text(relative)
            self.assertNotIn('import ', text)
            self.assertNotIn('require(', text)
            self.assertNotIn('fetch(', text)

    def test_every_dom_id_requested_by_app_exists(self):
        html = read_text('index.html')
        app = read_text('src/app.js')
        requested = re.findall(r"byId\('([^']+)'\)", app)
        self.assertGreaterEqual(len(requested), 20)
        missing = [element_id for element_id in requested if 'id="' + element_id + '"' not in html]
        self.assertEqual([], missing, 'missing DOM ids')

    def test_cycloidal_math_contract_is_present(self):
        html = read_text('index.html')
        math_js = read_text('src/cycloidal-math.js')
        app = read_text('src/app.js')
        for phrase in (
            'x(t) = R cos(t) - e cos(N_pins t)',
            'y(t) = R sin(t) - e sin(N_pins t)',
            'output_angle = -input_angle / N_lobes',
            'e N_pins &lt; R',
            'D_out_pin + 2e + 0.30 mm'
        ):
            self.assertIn(phrase, html)
        for phrase in (
            'epitrochoidBasePoint', 'epitrochoidDerivative', 'inwardNormal',
            'cycloidalProfile', 'contactAudit', 'outputPinRelativeCenter',
            'outputPinClearance', 'undercutMessage', 'sha256Hex', 'designDigest'
        ):
            self.assertIn(phrase, math_js)
        self.assertIn('Instantaneous contact-force diagram', app)

    def test_judge_demo_contract_is_thirty_seconds_and_cancellable(self):
        html = read_text('index.html')
        app = read_text('src/app.js')
        self.assertIn('Start 30-second Judge Demo', html)
        self.assertIn('var DEMO_SECONDS = 30;', app)
        self.assertIn('var DEMO_PHASE_SECONDS = 10;', app)
        self.assertIn('setInterval(updateDemoClock, 100)', app)
        self.assertIn('Replay 30-second Judge Demo', app)
        self.assertIn('cancelJudgeDemo', app)
        self.assertIn('No combined audit digest was emitted', app)
        for phrase in ('Offset Epitrochoid Geometry', 'Exact 10:1 Signed Reduction', 'Contact and Clearance Audit'):
            self.assertIn(phrase, app)

    def test_python_generator_imports_only_standard_library(self):
        tree = ast.parse(read_text('cad/generate_cycloidal.py'))
        allowed = {'json', 'math', 'struct', 'pathlib'}
        imported = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                imported.update(alias.name.split('.')[0] for alias in node.names)
            elif isinstance(node, ast.ImportFrom) and node.module:
                imported.add(node.module.split('.')[0])
        self.assertEqual(allowed, imported)

    def test_no_external_urls_or_cdn_references(self):
        external_pattern = re.compile('https?' + '://')
        namespace_uri = 'http' + '://www.w3.org/2000/svg'
        first_party_social_url = 'https' + '://aariv.xyz/cycloidal-drive-lab/'
        social_url_markers = ('property="og:url"', 'property="og:image"', 'name="twitter:image"')
        canonical_tag = '<link rel="canonical" href="' + first_party_social_url + '" />'
        cdn_needles = [('c'+'dn'+'.'), ('un'+'pkg'), ('js'+'delivr'), ('cloud'+'flare')]
        hits = []
        for path in repo_files():
            try:
                text = path.read_text(encoding='utf-8')
            except (UnicodeDecodeError, UnicodeError):
                continue
            relative = str(path.relative_to(ROOT))
            scrubbed = text.replace(namespace_uri, '')
            if relative == 'index.html':
                scrubbed = scrubbed.replace(canonical_tag, '', 1)
                kept_lines = []
                for line in scrubbed.splitlines():
                    first_party_social_meta = (
                        '<meta ' in line
                        and any(marker in line for marker in social_url_markers)
                        and 'content="' + first_party_social_url in line
                    )
                    if not first_party_social_meta:
                        kept_lines.append(line)
                scrubbed = '\n'.join(kept_lines)
            if external_pattern.search(scrubbed):
                hits.append(relative + ':url')
            lowered = scrubbed.lower()
            for needle in cdn_needles:
                if needle in lowered:
                    hits.append(relative + ':cdn')
        self.assertEqual([], hits, 'external URL or CDN references found')

    def test_social_preview_metadata_and_rgb_png_card_are_exact(self):
        html = read_text('index.html')
        base_url = 'https' + '://aariv.xyz/cycloidal-drive-lab/'
        image_url = base_url + 'docs/og-preview.png'
        for tag in (
            '<meta property="og:title" content="CycloidalDriveLab - Parametric Cycloidal Reducer Kit">',
            '<meta property="og:description" content="Offline parametric cycloidal reducer studio and printable CAD kit with exact signed 10:1 kinematics, contact-force visualization, and deterministic STL parts.">',
            '<meta property="og:url" content="' + base_url + '">',
            '<link rel="canonical" href="' + base_url + '" />',
            '<meta property="og:image" content="' + image_url + '">',
            '<meta name="twitter:card" content="summary_large_image">',
            '<meta name="twitter:image" content="' + image_url + '">',
        ):
            self.assertIn(tag, html)
        png = (ROOT / 'docs' / 'og-preview.png').read_bytes()
        self.assertEqual(b'\x89PNG\r\n\x1a\n', png[:8])
        self.assertEqual(1200, int.from_bytes(png[16:20], 'big'))
        self.assertEqual(630, int.from_bytes(png[20:24], 'big'))
        self.assertEqual(8, png[24])
        self.assertEqual(2, png[25])

    def test_no_personal_paths_emails_or_secret_material(self):
        personal_markers = [('/' + 'Users' + '/'), ('/' + 'home' + '/'), ('C:' + '\\' + 'Users' + '\\')]
        email_pattern = re.compile(r'\b[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}\b')
        private_key = '-----BEGIN ' + 'PRIVATE KEY-----'
        hits = []
        for path in repo_files():
            try:
                text = path.read_text(encoding='utf-8')
            except (UnicodeDecodeError, UnicodeError):
                continue
            relative = str(path.relative_to(ROOT))
            if any(marker in text for marker in personal_markers):
                hits.append(relative + ':personal-path')
            if email_pattern.search(text):
                hits.append(relative + ':email')
            if private_key in text or ('AK'+'IA') in text or ('gh'+'p_') in text:
                hits.append(relative + ':secret-like')
        self.assertEqual([], hits, 'personal paths, emails, or secret-like material found')

    def test_no_runtime_package_dependencies_or_network_calls(self):
        self.assertFalse((ROOT / 'package.json').exists(), 'package.json should not be required')
        self.assertFalse((ROOT / 'node_modules').exists(), 'node_modules should not exist')
        for relative in ('src/cycloidal-math.js', 'src/app.js'):
            text = read_text(relative)
            self.assertNotIn('XMLHttpRequest', text)
            self.assertNotIn('navigator.sendBeacon', text)
            self.assertNotIn('WebSocket', text)

    def test_readme_documents_offline_math_tests_and_scope(self):
        readme = read_text('README.md')
        for phrase in (
            'offline-first', 'output_angle = -input_angle / N_lobes', 'e * N_pins < R',
            'python3 cad/generate_cycloidal.py', 'python3 -m unittest discover -s tests -v',
            'Nothing in this repository submits', 'not load-rated machine components',
            'inscribed-bore compensation', '360 poses', 'published on GitHub',
            'non-horizontal triangle surfaces', 'byte-for-byte across current Python versions'
        ):
            self.assertIn(phrase, readme)

    def test_instructables_worksheet_is_prompt_based_with_real_photo_placeholders(self):
        text = read_text('INSTRUCTABLES_WORKSHEET.md')
        self.assertIn('student-authored planning worksheet', text)
        self.assertIn('Student prompt bullets:', text)
        self.assertIn('parent-consent requirements checked', text)
        self.assertIn('Every blank completed in the student', text)
        for number in (1, 2, 3):
            self.assertIn('[INSERT REAL PRINTED REDUCER PHOTO ' + str(number) + ']', text)
        self.assertNotRegex(text, r'!\[[^\]]*\]\([^)]+\)', 'worksheet contains an embedded image claim')
        self.assertNotIn('stock photo here', text.lower())
        self.assertNotIn('generated image here', text.lower())

    def test_git_author_metadata_is_neutral_not_local_when_repo_exists(self):
        git_dir = ROOT / '.git'
        if not git_dir.is_dir():
            self.skipTest('git repository has not been initialized yet')
        output = subprocess.check_output(
            ['git', '-C', str(ROOT), 'log', '-1', '--format=%an <%ae>%n%cn <%ce>'],
            text=True,
        )
        self.assertNotIn('.local', output)
        expected_domain = 'users' + '.noreply.github' + '.com'
        self.assertIn('@' + expected_domain, output)
        self.assertTrue(any(name in output for name in ('Devin <', 'draarivpatel-ui <')))

    def test_license_is_mit_and_neutral(self):
        text = read_text('LICENSE')
        self.assertIn('MIT License', text)
        self.assertIn('CycloidalDriveLab contributors', text)
        self.assertIn('THE SOFTWARE IS PROVIDED "AS IS"', text)


if __name__ == '__main__':
    unittest.main()
