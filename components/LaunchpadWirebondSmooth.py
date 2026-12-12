from qiskit_metal import QComponent, Dict
from shapely import affinity
from shapely.geometry import LineString, Polygon, box

class LaunchpadWirebondSmooth(QComponent):
    """Wirebond pad with a rounded taper and a straight CPW connection."""

    default_options = Dict(
        pad_width="250um",
        pad_height="200um",
        taper_height="200um",
        fillet="50um",
        pad_gap="100um",
        pad_back_gap="50um",
        trace_width="cpw_width",
        trace_gap="cpw_gap"
    )

    def make(self):
        p = self.p
        taper = p.taper_height
        back = taper + p.pad_height
        clearance = p.pad_back_gap or p.pad_gap
        radius = p.trace_width/2.001 # Keep a short straight section at the tip

        def profile(depth, width, tip):
            # The pad and its cutout follow the same taper
            shoulder = Polygon([(0, tip), (-taper, width), (-depth, width),
                                (-depth, -width), (-taper, -width), (0, -tip)])
            shoulder = shoulder.buffer(p.fillet).buffer(-2*p.fillet).buffer(p.fillet)

            # Use a smaller radius where the taper meets the feedline
            mid = (width + tip)/2
            lead = 2*p.trace_width
            neck = Polygon([(0, tip), (-taper/2, mid), (-taper/2, -mid),
                            (0, -tip), (lead, -tip), (lead, tip)])
            neck = neck.buffer(radius).buffer(-2*radius).buffer(radius)
            neck = neck.intersection(box(-taper, -width, radius, width))

            shape = affinity.rotate(shoulder.union(neck), p.orientation, origin=(0, 0))
            return affinity.translate(shape, p.pos_x, p.pos_y)

        pad = profile(back, p.pad_width/2, p.trace_width/2)
        gap = profile(back + clearance, p.pad_width/2 + p.pad_gap, p.trace_width/2 + p.trace_gap)
        self.add_qgeometry("poly", dict(launch_pad=pad), layer=p.layer)
        self.add_qgeometry("poly", dict(pocket=gap), layer=p.layer, subtract=True)

        # Feedline and wirebond pins
        for name, x, width in [("tie", radius, p.trace_width), ("in", -back - clearance, p.pad_width)]:
            y = width/2
            pin = LineString([(x, y), (x, -y)])
            pin = affinity.rotate(pin, p.orientation, origin=(0, 0))
            pin = affinity.translate(pin, p.pos_x, p.pos_y)
            options = dict(gap=clearance) if name == "in" else {}
            self.add_pin(name, pin.coords, width, **options)
