#!/usr/bin/env python3
"""Generate conservative bounds from the official CW2.5/Revo Voron assembly.

Run with FreeCAD's Python (FreeCAD and Part must be importable). The pinned STEP
and its license/source URL are documented beside the generated model. No network
access is performed. This generator does not modify printer presets.
"""
import argparse
import hashlib
import json
import math
import struct
from pathlib import Path

import FreeCAD
import Import
import Part


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    source_digest = hashlib.sha256(args.step.read_bytes()).hexdigest()
    if source_digest != "afced4dad35ddf30f4a67d28e2ee8d9bef81b9459e6edcd806acb602ad2688fb":
        raise ValueError("STEP differs from the reviewed pinned source")
    doc = FreeCAD.newDocument("VoronCollision")
    Import.insert(str(args.step), doc.Name)
    assembly = doc.getObject("SBr2_CW2_5_Assembly")
    nozzle = doc.getObject("Part__Feature028")
    if assembly is None or nozzle is None or "V7_wo_fan" not in nozzle.Label:
        raise ValueError("Not the documented CW2.5/Revo Voron source assembly")
    nozzle_shape = nozzle.Shape.copy()
    nozzle_shape.Placement = nozzle.getGlobalPlacement()
    nozzle_bounds = nozzle_shape.Solids[0].optimalBoundingBox()
    x_origin = 0.5 * (nozzle_bounds.XMin + nozzle_bounds.XMax)
    y_origin = 0.5 * (nozzle_bounds.YMin + nozzle_bounds.YMax)
    if abs(x_origin) > 1e-4 or abs(y_origin - 0.2) > 1e-4:
        raise ValueError("Nozzle axis differs from the verified source origin")
    z_origin = nozzle_bounds.ZMin
    rail_span = math.ceil(assembly.Shape.optimalBoundingBox().XLength)
    # Fine lower bands preserve the nozzle taper and nearby cooling ducts.
    # Above 20mm, individual component boxes are deliberately conservative.
    heights = [0., .05, .1, .25, .5, .75, 1., 1.5, 2., 2.5, 3., 4., 5., 7.5, 10., 15., 20.]
    boxes = []
    for index, solid in enumerate(assembly.Shape.Solids):
        bb = solid.optimalBoundingBox()
        lo, hi = bb.ZMin - z_origin, bb.ZMax - z_origin
        if lo < -1e-5:
            raise ValueError("Assembly contains material below the nozzle")
        if hi <= 0.:
            continue
        intervals = [(max(lo, a), min(hi, b)) for a, b in zip(heights, heights[1:]) if hi > a and lo < b]
        if hi > 20.:
            intervals.append((max(lo, 20.), hi))
        for bottom, top in intervals:
            if bottom <= lo + 1e-7 and top >= hi - 1e-7:
                band = bb
            else:
                slab = Part.makeBox(1000., 1000., top - bottom,
                                    FreeCAD.Vector(-500., -500., bottom + z_origin))
                clipped = solid.common(slab)
                if clipped.isNull() or not clipped.Solids:
                    continue
                band = clipped.optimalBoundingBox()
            # Outward XY rounding and downward Z rounding preserve coverage.
            # The reference rail/beam stay fixed in X while the nozzle moves.
            # Their relative reach can span the complete reference beam length;
            # never translate only the centred CAD pose with the nozzle.
            fixed_x_beam = bb.XLength > 100.
            boxes.append((-rail_span if fixed_x_beam else math.floor((band.XMin - x_origin) * 1000.) / 1000., math.floor((band.YMin - y_origin) * 1000.) / 1000.,
                          max(0., math.floor(bottom * 1000.) / 1000.),
                          rail_span if fixed_x_beam else math.ceil((band.XMax - x_origin) * 1000.) / 1000., math.ceil((band.YMax - y_origin) * 1000.) / 1000.,
                          math.ceil(top * 1000.) / 1000.))
        if index % 25 == 0:
            print("Component", index, "of", len(assembly.Shape.Solids), flush=True)
    args.output.mkdir(parents=True, exist_ok=True)
    name = "voron_stealthburner_CW2.5_RevoVoron_MGN12_330mm_conservative_reference"
    facets = []
    faces = ((0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7), (0, 1, 5), (0, 5, 4),
             (1, 2, 6), (1, 6, 5), (2, 3, 7), (2, 7, 6), (3, 0, 4), (3, 4, 7))
    bands = {}
    for x0, y0, z0, x1, y1, z1 in sorted(set(boxes)):
        points = ((x0,y0,z0), (x1,y0,z0), (x1,y1,z0), (x0,y1,z0),
                  (x0,y0,z1), (x1,y0,z1), (x1,y1,z1), (x0,y1,z1))
        facets.extend(tuple(points[i] for i in face) for face in faces)
        kind = "box" if x0 == -rail_span and x1 == rail_span else "convex"
        bands.setdefault((z0, kind), []).append(f"{x0},{y0};{x1},{y0};{x1},{y1};{x0},{y1}")
    with (args.output / (name + ".stl")).open("wb") as stream:
        stream.write(b"Conservative Voron CW2.5/RevoVoron component bounds".ljust(80, b"\0"))
        stream.write(struct.pack("<I", len(facets)))
        for face in facets:
            stream.write(struct.pack("<12fH", 0., 0., 0., *sum(face, ()), 0))
    entry = {"printer_notes_regex": "(?!)", "gantry_model_filename": name + ".stl",
             "slices": [{"height": str(height), "type": kind, "polygons": polygons}
                        for (height, kind), polygons in sorted(bands.items())]}
    (args.output / (name + ".json")).write_text(json.dumps(entry, indent=4) + "\n", encoding="utf-8")
    print("STEP SHA256", source_digest)
    print("Assembled nozzle origin", x_origin, y_origin, z_origin, "boxes", len(boxes), "triangles", len(facets), flush=True)


if __name__ == "__main__":
    main()
