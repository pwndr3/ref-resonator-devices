###
# Imports
###
from pathlib import Path
from tempfile import TemporaryDirectory

import gdstk
from shapely.geometry import Point, Polygon, box
from shapely.ops import unary_union
import numpy as np

###
# Helper functions
###
def check_design(design, chip_size, dicing_width):
    """Check the chip boundaries and fillets before adding the chip border."""
    half_width = (design.parse_value(chip_size) - design.parse_value(dicing_width))/2

    # Include the CPW gaps when checking the distance to the dicing lanes
    for table in [design.qgeometry.tables.path, design.qgeometry.tables.poly]:
        for row in table.itertuples():
            width = getattr(row, "width", 0)
            if np.max(np.abs(row.geometry.bounds)) + width/2 > half_width:
                raise ValueError(f"Component {design._components[row.component].name} extends into the dicing lanes or outside the chip.")

    # A segment between two right-angle bends needs room for both fillets
    for row in design.qgeometry.tables.path.itertuples():
        if np.isnan(row.fillet) or row.fillet <= 0:
            continue

        lengths = np.linalg.norm(np.diff(row.geometry.coords, axis=0), axis=1)
        if len(lengths) > 1:
            if min(lengths[0], lengths[-1]) < row.fillet or np.any(lengths[1:-1] < 2*row.fillet):
                raise ValueError(f"Component {design._components[row.component].name} has a segment too short for the specified fillet.")

def check_gds(design, filename, els, pad_L, pad_R, chip_size, dicing_width):
    """Check the feedline and resonator gaps on the exported negative mask."""
    lib = gdstk.read_gds(str(filename))
    chip, = lib.top_level()
    scale = lib.unit * 1e3 # Convert to mm
    polygons = chip.get_polygons(layer=1, datatype=0)
    if not polygons:
        raise ValueError("No polygons found on layer 1 of the GDS file.")

    # Join the polygons split during GDS export
    cuts = unary_union([Polygon(p.points * scale).buffer(0) for p in polygons])
    half_width = (design.parse_value(chip_size) - design.parse_value(dicing_width))/2
    substrate = box(-half_width, -half_width, half_width, half_width)
    metal = substrate.difference(cuts)

    # Both pads should be on the same piece of metal, isolated from ground
    left = Point(pad_L.pins.tie.middle)
    right = Point(pad_R.pins.tie.middle)
    for region in getattr(metal, "geoms", [metal]):
        if region.contains(left):
            if not region.contains(right) or region.intersects(substrate.boundary):
                raise ValueError("The feedline is broken or shorted to ground.")
            break
    else:
        raise ValueError("Could not find the left launch pad in the GDS file.")

    # Each resonator should have a separate gap running around its open end
    offset = (design.parse_value(design.variables.cpw_width) + design.parse_value(design.variables.cpw_gap))/2
    gaps = list(getattr(cuts, "geoms", [cuts]))
    used = set()
    for el in els:
        coupler = el["coupler"]
        x, y = coupler.qgeometry_list()[2].coords[0]
        for i, gap in enumerate(gaps):
            if gap.contains(Point(x, y + offset)):
                if i in used or not gap.contains(Point(x, y - offset)):
                    raise ValueError(f"Check for overlapping or broken gaps near {coupler.name}.")
                used.add(i)
                break
        else:
            raise ValueError(f"Could not find the gap near {coupler.name}.")

def export_design(design, els, pad_L, pad_R, chip_size, dicing_width, output_filename):
    """Replace the previous GDS file only after checking the new mask."""
    filename = Path(__file__).resolve().parent / f"{output_filename}.gds"
    filename.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=filename.parent) as folder:
        temp_filename = Path(folder) / filename.name

        if not design.renderers.gds.export_to_gds(str(temp_filename)):
            raise OSError(f"Could not export {filename}.")

        check_gds(design, temp_filename, els, pad_L, pad_R, chip_size, dicing_width)
        temp_filename.replace(filename)
