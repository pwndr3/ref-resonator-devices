import numpy as np
from qiskit_metal import draw, Dict
from qiskit_metal.qlibrary.core import QComponent

class EBLCorners(QComponent):
    # Default options
    default_options = Dict(
        box_width="500 um",
        box_height="500 um",

        distance_from_corners="50 um",
        marker_size="5 um",
        line_width="1 um"
    )

    # Metadata
    component_metadata = Dict(short_name='EBLCorners',
                              _qgeometry_table_path='False',
                              _qgeometry_table_poly='False',
                              _qgeometry_table_junction='False')
    
    def make(self):
        # Get variables, parse a few options
        p = self.p
        chip = p.chip

        # EBL marker template
        top_left = draw.rectangle(p.marker_size, p.marker_size, xoff=-p.marker_size/2 - p.line_width/2, yoff=p.marker_size/2 + p.line_width/2)
        top_right = draw.rectangle(p.marker_size, p.marker_size, xoff=p.marker_size/2 + p.line_width/2, yoff=p.marker_size/2 + p.line_width/2)
        bottom_left = draw.rectangle(p.marker_size, p.marker_size, xoff=-p.marker_size/2 - p.line_width/2, yoff=-p.marker_size/2 - p.line_width/2)
        bottom_right = draw.rectangle(p.marker_size, p.marker_size, xoff=p.marker_size/2 + p.line_width/2, yoff=-p.marker_size/2 - p.line_width/2)
        marker = draw.union([top_left, top_right, bottom_left, bottom_right])

        # Place 4 markers at corners
        marker_top_left = draw.translate(marker, -p.box_width/2 + p.distance_from_corners, p.box_height/2 - p.distance_from_corners)
        marker_top_right = draw.translate(marker, p.box_width/2 - p.distance_from_corners, p.box_height/2 - p.distance_from_corners)
        marker_bottom_left = draw.translate(marker, -p.box_width/2 + p.distance_from_corners, -p.box_height/2 + p.distance_from_corners)
        marker_bottom_right = draw.translate(marker, p.box_width/2 - p.distance_from_corners, -p.box_height/2 + p.distance_from_corners)

        # Rotate and translate all qgeometry as needed.
        polys = [marker_top_left, marker_top_right, marker_bottom_left, marker_bottom_right]
        polys = draw.rotate(polys, p.orientation, origin=(0, 0))
        polys = draw.translate(polys, p.pos_x, p.pos_y)
        [marker_top_left, marker_top_right, marker_bottom_left, marker_bottom_right] = polys

        # Use the geometry to create Metal qgeometry
        self.add_qgeometry('poly',
                           dict(marker_top_left=marker_top_left, marker_top_right=marker_top_right, marker_bottom_left=marker_bottom_left, marker_bottom_right=marker_bottom_right),
                           chip=chip,
                           subtract=True,
                           layer=p.layer)
        