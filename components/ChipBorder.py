from qiskit_metal import draw, Dict
from qiskit_metal.qlibrary.core import QComponent

class ChipBorder(QComponent):
    # Default options
    default_options = Dict(
        chip_width="7.5 mm",
        chip_height="7.5 mm",

        dicing_width="100 um",
        dicing_length_ratio=0.95,

        corners_width="5 um",
        corners_length="20 um"
    )

    # Metadata
    component_metadata = Dict(short_name='ChipBorder',
                              _qgeometry_table_path='False',
                              _qgeometry_table_poly='False',
                              _qgeometry_table_junction='False')
    
    def make(self):
        # Get variables, parse a few options
        p = self.p
        chip = p.chip

        ###
        # DICING MARKS
        ###
        top = draw.rectangle(p.dicing_length_ratio * p.chip_width, p.dicing_width, xoff=0, yoff=p.chip_height/2)
        right = draw.rectangle(p.dicing_width, p.dicing_length_ratio * p.chip_height, xoff=p.chip_width/2, yoff=0)
        bottom = draw.rectangle(p.dicing_length_ratio * p.chip_width, p.dicing_width, xoff=0, yoff=-p.chip_height/2)
        left = draw.rectangle(p.dicing_width, p.dicing_length_ratio * p.chip_height, xoff=-p.chip_width/2, yoff=0)

        dicing_marks = draw.union([top, right, bottom, left])

        ###
        # CORNERS
        ###
        # Top left
        top_left1 = draw.rectangle(p.corners_length, p.corners_width, xoff=p.corners_length/2 - p.chip_width/2, yoff=-p.corners_width/2 + p.chip_height/2)
        top_left2 = draw.rectangle(p.corners_width, p.corners_length, xoff=p.corners_width/2 - p.chip_width/2, yoff=-p.corners_length/2 + p.chip_height/2)
        top_left = top_left1.union(top_left2)

        # Top right
        top_right1 = draw.rectangle(p.corners_length, p.corners_width, xoff=-p.corners_length/2 + p.chip_width/2, yoff=-p.corners_width/2 + p.chip_height/2)
        top_right2 = draw.rectangle(p.corners_width, p.corners_length, xoff=-p.corners_width/2 + p.chip_width/2, yoff=-p.corners_length/2 + p.chip_height/2)
        top_right = top_right1.union(top_right2)

        # Bottom left
        bottom_left1 = draw.rectangle(p.corners_length, p.corners_width, xoff=p.corners_length/2 - p.chip_width/2, yoff=p.corners_width/2 - p.chip_height/2)
        bottom_left2 = draw.rectangle(p.corners_width, p.corners_length, xoff=p.corners_width/2 - p.chip_width/2, yoff=p.corners_length/2 - p.chip_height/2)
        bottom_left = bottom_left1.union(bottom_left2)

        # Bottom right
        bottom_right1 = draw.rectangle(p.corners_length, p.corners_width, xoff=-p.corners_length/2 + p.chip_width/2, yoff=p.corners_width/2 - p.chip_height/2)
        bottom_right2 = draw.rectangle(p.corners_width, p.corners_length, xoff=-p.corners_width/2 + p.chip_width/2, yoff=p.corners_length/2 - p.chip_height/2)
        bottom_right = bottom_right1.union(bottom_right2)

        corners = draw.union([top_left, top_right, bottom_left, bottom_right])

        # Rotate and translate all qgeometry as needed
        polys = [dicing_marks, corners]
        polys = draw.rotate(polys, p.orientation, origin=(0, 0))
        polys = draw.translate(polys, p.pos_x, p.pos_y)
        [dicing_marks, corners] = polys

        # Use the geometry to create Metal qgeometry
        self.add_qgeometry('poly',
                           dict(dicing_marks=dicing_marks, corners=corners),
                           chip=chip,
                           subtract=True,
                           layer=p.layer)
        