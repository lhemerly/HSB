"""Independent reader for native svMultiPhysics compressed VTU and HEART tagged GLB."""
import base64
from collections import Counter
import json
import math
import struct
import xml.etree.ElementTree as et
import zlib


def native_displacements(frame):
    root = et.parse(frame)
    array = root.find(".//PointData/DataArray[@Name='Displacement']")
    assert_format = (root.getroot().get("byte_order"), root.getroot().get("header_type"),
                     root.getroot().get("compressor"), array.get("type"), array.get("format"))
    if assert_format != ("LittleEndian", "UInt32", "vtkZLibDataCompressor", "Float64", "appended"):
        raise ValueError("unsupported native VTU encoding")
    appended = root.find("AppendedData")
    if appended.get("encoding") != "base64":
        raise ValueError("expected appended base64 VTU")
    data = appended.text.strip()[1:][int(array.get("offset")):]
    count, = struct.unpack_from("<I", base64.b64decode(data[:8]))
    header_length = 4*((4*(count+3)+2)//3)
    _, block, last, *sizes = struct.unpack(f"<{count+3}I", base64.b64decode(data[:header_length]))
    total = sum(sizes)
    payload = base64.b64decode(data[header_length:header_length+4*((total+2)//3)], validate=True)
    plain = bytearray()
    offset = 0
    for i, size in enumerate(sizes):
        chunk = zlib.decompress(payload[offset:offset+size])
        if len(chunk) != (last or block if i == count-1 else block):
            raise ValueError("VTU block length mismatch")
        offset += size
        plain.extend(chunk)
    return list(struct.iter_unpack("<3d", plain))


def triangle(a, b, c):
    # Preserve winding while admitting cyclic relabeling.
    return min((a, b, c), (b, c, a), (c, a, b))


def glb_faces(path):
    raw = path.read_bytes()
    magic, version, size, length, kind = struct.unpack_from("<4s4I", raw)
    if (magic, version, size, kind) != (b"glTF", 2, len(raw), 0x4e4f534a):
        raise ValueError("invalid GLB header")
    doc = json.loads(raw[20:20+length])
    binary = memoryview(raw)[28+length:]

    def read(index, layout):
        attr = doc["accessors"][index]
        fmt = struct.Struct("<" + layout[(attr["type"], attr["componentType"])])
        view = doc["bufferViews"][attr["bufferView"]]
        start = view.get("byteOffset", 0) + attr.get("byteOffset", 0)
        return [fmt.unpack_from(binary, start+i*view.get("byteStride", fmt.size))
                for i in range(attr["count"])]

    faces = Counter()
    for mesh in doc["meshes"]:
        for primitive in mesh["primitives"]:
            points = read(primitive["attributes"]["POSITION"], {("VEC3", 5126): "3f"})
            indices = read(primitive["indices"], {("SCALAR", 5123): "H", ("SCALAR", 5125): "I"})
            tag = doc["materials"][primitive["material"]]["name"]
            for i in range(0, len(indices), 3):
                faces[tag, triangle(*(points[j] for (j,) in indices[i:i+3]))] += 1
    return faces


def verify(sim_dir, volume_dir, frame, glb):
    mesh = et.parse(sim_dir/"mesh.vtu")
    numbers = iter(map(float, mesh.find(".//Points/DataArray").text.split()))
    motion = native_displacements(frame)
    positions = []
    for (x, y, z), (dx, dy, dz) in zip(zip(numbers, numbers, numbers), motion, strict=True):
        # Canonical Z-up metres -> glTF Y-up metres; POSITION is binary32.
        positions.append(struct.unpack("<3f", struct.pack("<3f", x+dx, z+dz, -(y+dy))))
    faces = json.loads((volume_dir/"boundary_tags.json").read_text())
    expected = Counter((f["tag"], triangle(*(positions[i] for i in f["vertices"]))) for f in faces)
    if glb_faces(glb) != expected:
        raise ValueError("exported faces, winding, tags or deformed coordinates differ from native VTU")
    maximum = max(math.hypot(*d) for d in motion)
    return dict(native_points=len(positions), tagged_oriented_faces_checked=len(faces),
                tag_counts=dict(Counter(f["tag"] for f in faces)), maximum_displacement_m=maximum)


def tetra_quality(volume_dir, targets):
    """Audit actual TetGen shapes in SI; constrained boundary faces affect quality targets."""
    def records(name):
        with (volume_dir / name).open() as stream:
            next(stream)
            for line in stream:
                row = line.partition('#')[0].split()
                if row:
                    yield row

    def sub(a, b):
        return tuple(x-y for x, y in zip(a, b))

    def cross(a, b):
        x, y, z = a
        u, v, w = b
        return (y*w-z*v, z*u-x*w, x*v-y*u)

    def dot(a, b):
        return sum(x*y for x, y in zip(a, b))

    points = {int(row[0]): tuple(map(float, row[1:4])) for row in records('surface.1.node')}
    pairs = [(0,1), (0,2), (0,3), (1,2), (1,3), (2,3)]
    max_ratio, min_angle, min_volume = 0.0, 180.0, math.inf
    over, under, count = 0, 0, 0
    for row in records('surface.1.ele'):
        vertices = [points[int(i)] for i in row[1:5]]
        a, b, c = (sub(q, vertices[0]) for q in vertices[1:])
        reciprocal = [cross(b,c), cross(c,a), cross(a,b)]
        determinant = dot(a, reciprocal[0])
        if not math.isfinite(determinant) or determinant <= 0:
            raise ValueError('Expected positive signed TetGen element volume')
        rhs = [dot(v,v)/2 for v in (a,b,c)]
        centre = [dot(rhs, axis)/determinant for axis in zip(*reciprocal)]
        shortest = min(math.dist(vertices[i], vertices[j]) for i,j in pairs)
        ratio = math.hypot(*centre)/shortest
        normals = []
        for i,j,k in [(0,2,1), (0,1,3), (0,3,2), (1,2,3)]:
            n = cross(sub(vertices[j],vertices[i]), sub(vertices[k],vertices[i]))
            length = math.hypot(*n)
            normals.append(tuple(component/length for component in n))
        angle = min(math.degrees(math.acos(max(-1., min(1., -dot(normals[i],normals[j])))))
                    for i,j in pairs)
        count += 1
        over += ratio > targets['radius_edge_ratio']
        under += angle < targets['minimum_dihedral_degrees']
        min_volume = min(min_volume, determinant/6)
        min_angle = min(min_angle, angle)
        max_ratio = max(max_ratio, ratio)
    if not count:
        raise ValueError('Empty TetGen volume')
    return dict(tetrahedra=count, least_signed_volume_m3=min_volume, minimum_dihedral_deg=min_angle,
                maximum_radius_edge_ratio=max_ratio, above_radius_edge_target=over,
                below_dihedral_target=under, targets=targets)
