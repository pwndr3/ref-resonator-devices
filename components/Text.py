import numpy as np
from matplotlib.textpath import TextPath
from matplotlib.font_manager import FontProperties

from qiskit_metal import draw, Dict
from qiskit_metal.qlibrary.core import QComponent

class Text(QComponent):
    # Default options
    default_options = Dict(
        text="Test",
        font="DejaVu Sans",

        size_um=10
    )

    # Metadata
    component_metadata = Dict(short_name='Text',
                              _qgeometry_table_path='False',
                              _qgeometry_table_poly='False',
                              _qgeometry_table_junction='False')
    
    def make(self):
        # Get variables, parse a few options
        p = self.p
        chip = p.chip

        # Write text
        fp = FontProperties(family=p.font)
        tp = TextPath((0, 0), str(self.options.text), size=p.size_um * 1e-3, prop=fp)

        # Convert contours → polygons
        contours = [draw.shapely.Polygon(p) for p in tp.to_polygons() if len(p) >= 3]

        # Sort largest first
        contours.sort(key=lambda p: p.area, reverse=True)

        shells = []
        holes_map = {i: [] for i in range(len(contours))}

        for i, outer in enumerate(contours):
            for j, inner in enumerate(contours[i+1:], start=i+1):
                if outer.contains(inner):
                    holes_map[i].append(inner.exterior.coords[:])

        for i, shell in enumerate(contours):
            # shell is valid only if not inside another shell
            if not any(contours[j].contains(shell) for j in range(i)):
                shells.append(
                    draw.shapely.Polygon(shell.exterior.coords, holes_map[i])
                )

        text = draw.shapely.MultiPolygon(shells)

        # Center at (0,0)
        minx, miny, maxx, maxy = text.bounds
        cx = 0.5 * (minx + maxx)
        cy = 0.5 * (miny + maxy)
        text = draw.translate(text, xoff=-cx, yoff=-cy)

        # Rotate and translate all qgeometry as needed.
        polys = [text]
        polys = draw.rotate(polys, p.orientation, origin=(0, 0))
        polys = draw.translate(polys, p.pos_x, p.pos_y)
        [text] = polys

        # Use the geometry to create Metal qgeometry
        self.add_qgeometry('poly',
                           dict(text=text),
                           chip=chip,
                           subtract=True,
                           layer=p.layer)
        