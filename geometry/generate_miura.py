"""Build a Miura drainage illustration and a full-height, millimetre OBJ mesh.

The mesh is an ideal rigid-fold sheet, rotated so its mean plane is vertical.
Water tracks illustrate downhill routes. They are not a film-flow simulation.
Run with Python 3.10 or newer. No third-party packages are required.
"""
import json
import math
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
A = B = 12.0
GAMMA = math.radians(60)
THETA = math.radians(75)
PITCH, THICKNESS, FILM = 19.0, 0.30, 0.18
SHEETS, BANDS = 3, 6
H = A * math.sin(THETA) * math.sin(GAMMA)
S = B * math.cos(THETA) * math.tan(GAMMA) / math.sqrt(
    1 + (math.cos(THETA) * math.tan(GAMMA)) ** 2)
L = A * math.sqrt(1 - math.sin(THETA) ** 2 * math.sin(GAMMA) ** 2)
V = B / math.sqrt(1 + (math.cos(THETA) * math.tan(GAMMA)) ** 2)
WIDTH = BANDS * S
HALF = THICKNESS / (2 * math.cos(THETA))
WET = (THICKNESS / 2 + FILM) / math.cos(THETA)


def vertex(i, j):
    return ((i % 2) * H - H / 2, j * S - WIDTH / 2,
            i * L + (j % 2) * V)


def clip_z(poly, bound, keep_above):
    result = []
    for a, b in zip(poly, poly[1:] + poly[:1]):
        da = (a[2] - bound) * (1 if keep_above else -1)
        db = (b[2] - bound) * (1 if keep_above else -1)
        if da >= -1e-9:
            result.append(a)
        if (da < -1e-9) != (db < -1e-9):
            t = da / (da - db)
            result.append(tuple(a[k] + t * (b[k] - a[k]) for k in range(3)))
    clean = []
    for p in result:
        if not clean or math.dist(p, clean[-1]) > 1e-7:
            clean.append(p)
    if len(clean) > 1 and math.dist(clean[0], clean[-1]) < 1e-7:
        clean.pop()
    return clean


def cropped(poly, height):
    return clip_z(clip_z(poly, 0, True), height, False)


def shifted(p, dx):
    return (p[0] + dx, p[1], p[2])


def triangles(poly):
    return [q for i in range(1, len(poly) - 1)
            for p in (poly[0], poly[i], poly[i + 1]) for q in p]


def center_faces(height):
    for i in range(-2, math.ceil(height / L) + 2):
        for j in range(BANDS):
            poly = cropped([vertex(i, j), vertex(i + 1, j),
                            vertex(i + 1, j + 1), vertex(i, j + 1)], height)
            if len(poly) >= 3:
                yield poly


def key(p):
    return tuple(round(v, 7) for v in p)


def sheet_mesh(height):
    faces = list(center_faces(height))
    edges = {}
    counts = Counter()
    mesh = []
    for face in faces:
        mesh += triangles([shifted(p, HALF) for p in face][::-1])
        mesh += triangles([shifted(p, -HALF) for p in face])
        for a, b in zip(face, face[1:] + face[:1]):
            edge = tuple(sorted((key(a), key(b))))
            counts[edge] += 1
            edges[edge] = (a, b)
    if any(n > 2 for n in counts.values()):
        raise ValueError("Non-manifold center surface")
    for edge, n in counts.items():
        if n == 1:
            a, b = edges[edge]
            mesh += triangles([shifted(a, -HALF), shifted(b, -HALF),
                               shifted(b, HALF), shifted(a, HALF)])
    return mesh


def band_point(i, j, f):
    a, b = vertex(i, j), vertex(i, j + 1)
    return tuple(a[k] + f * (b[k] - a[k]) for k in range(3))


def water_mesh(height):
    mesh = []
    for j in range(BANDS):
        for i in range(-2, math.ceil(height / L) + 2):
            strip = cropped([band_point(i, j, .46), band_point(i + 1, j, .46),
                             band_point(i + 1, j, .54), band_point(i, j, .54)], height)
            if len(strip) >= 3:
                for side in (-1, 1):
                    mesh += triangles([shifted(p, side * WET) for p in strip])
    return mesh


def paths(height):
    result = []
    for j in range(BANDS):
        for side in (-1, 1):
            points = []
            for i in range(-2, math.ceil(height / L) + 2):
                a, b = band_point(i, j, .5), band_point(i + 1, j, .5)
                if b[2] < 0 or a[2] > height:
                    continue
                for z in (max(0., a[2]), min(height, b[2])):
                    f = (z - a[2]) / (b[2] - a[2])
                    p = tuple(a[k] + f * (b[k] - a[k]) for k in range(3))
                    p = shifted(p, side * (WET + .05))
                    if not points or math.dist(p, points[-1]) > 1e-6:
                        points.append(p)
            points.reverse()
            if len(points) > 1:
                result.append(points)
    return result


def geometry(height):
    return dict(height=height, sheet=sheet_mesh(height), water=water_mesh(height),
                paths=paths(height))


def obj_export(data):
    """Export three thick sheets and separate illustrative water ribbons."""
    lines = ["# Miura drainage concept, coordinates in millimetres",
             "mtllib Miura_drainage.mtl"]
    index = 0

    def add_mesh(name, mat, coords, offset):
        nonlocal index
        lines.extend([f"g {name}", f"usemtl {mat}"])
        lookup = {}
        for i in range(0, len(coords), 9):
            face = []
            for j in range(0, 9, 3):
                p = (round(coords[i+j] + offset, 7),
                     round(coords[i+j+1], 7), round(coords[i+j+2], 7))
                if p not in lookup:
                    index += 1
                    lookup[p] = index
                    lines.append("v %.7f %.7f %.7f" % p)
                face.append(lookup[p])
            lines.append("f " + " ".join(map(str, face)))
    for k in range(SHEETS):
        add_mesh(f"sheet_{k+1}", "PVC", data["sheet"], k * PITCH)
        add_mesh(f"water_tracks_{k+1}", "Water", data["water"], k * PITCH)
    (ROOT / "miura_stack.obj").write_text("\n".join(lines) + "\n", encoding="utf8")
    (ROOT / "Miura_drainage.mtl").write_text(
        "newmtl PVC\nKd 0.43 0.57 0.64\nKa 0.1 0.1 0.1\n"
        "newmtl Water\nKd 0.02 0.55 0.95\nKa 0.1 0.1 0.1\n", encoding="utf8")


def main():
    detail, full = geometry(120.), geometry(1000.)
    obj_export(full)
    settings = dict(pitch=PITCH, thickness=THICKNESS, film=FILM, sheets=SHEETS,
                    width=WIDTH, theta=45, h=H, s=S, l=L, v=V,
                    clearance=PITCH*math.cos(THETA)-THICKNESS-2*FILM)
    data = json.dumps(dict(settings=settings, detail=detail, full=full),
                      separators=(",", ":"))
    template = (ROOT / "viewer_template.html").read_text(encoding="utf8")
    viewer = template.replace("/* MODEL_DATA */", "const MODEL = " + data + ";")
    (ROOT / "miura_drainage.html").write_text(viewer, encoding="utf8")
    (ROOT / "miura_drainage_canvas.html").write_text(
        viewer.replace("const FORCE_COMPAT = false;", "const FORCE_COMPAT = true;"),
        encoding="utf8")
    print(f"Created 1 m OBJ and interactive viewer. Conservative ideal clearance "
          f"with assumed films: {settings['clearance']:.2f} mm.")


if __name__ == "__main__":
    main()

