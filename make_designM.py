###
# Imports
###
from qiskit_metal import designs

from qiskit_metal.qlibrary.couplers.coupled_line_tee import CoupledLineTee
from qiskit_metal.qlibrary.tlines.framed_path import RouteFramed
from qiskit_metal.qlibrary.tlines.mixed_path import RouteMixed
from qiskit_metal.qlibrary.terminations.open_to_ground import OpenToGround

from qiskit_metal.qlibrary.sample_shapes.circle_raster import CircleRaster

from collections import OrderedDict

import numpy as np
import scipy.constants as sc 

from utils import check_design, export_design

from components.ChipBorder import ChipBorder
from components.EBLCorners import EBLCorners
from components.LaunchpadWirebondSmooth import LaunchpadWirebondSmooth
from components.Text import Text

###
# Parameters - you can change these, but there is some chance of breaking the design
###
FREQUENCY                 =   6.0 # GHz
NUM_SECTIONS              =   33
COUPLING_QUALITY_FACTOR   =   5e5

OUTPUT_FILENAME           =   "gds/multi-wave"

CHIP_LABEL                =   f"AV          Multi-wave reference design | 3/6/3 um | {FREQUENCY:.1f} GHz N = {NUM_SECTIONS} | Qc {COUPLING_QUALITY_FACTOR/1e3:.0f}k"

EPSILON_EFF               =   6.405

###
# Other parameters
###
CHIP_SIZE = "7.5 mm"
DICING_WIDTH = "100 um"

CPW_WIDTH = "6 um"
CPW_GAP = "3 um"

CPW_FILLET = "75 um"
RESONATOR_HEIGHT = "6.5 mm"
MEANDER_SPACING = "200um"
COUPLER_Y_POS = "-3.25mm"
HALF_LENGTH_BELOW_PADS = "2.4mm"

PAD_TO_CHIP_OFFSET = "750 um"
LAUNCH_PAD_FILLET = "50 um"
LAUNCH_PAD_GAP = "185 um"
LAUNCH_PAD_HEIGHT = "200 um"
LAUNCH_PAD_WIDTH = "400 um"
LAUNCH_TAPER_HEIGHT = "200 um"

EBL_DISTANCE_FROM_CORNERS = "100 um"
EBL_MARKER_SIZE = "25 um"
EBL_LINE_WIDTH = "2 um"

###
# Helper functions
###
def obtain_resonator_length(frequency, eff_diel=EPSILON_EFF):
    """Returns the resonator length to obtain the right frequency, given an effective dielectric constant.

    Args:
        frequency (float): Frequency in GHz
        eff_diel (float, optional): Effective dielectric constant. Defaults to 6.405 based on measurements.

    Returns:
        float: Resonator length in mm
    """
    return 1e3*sc.c/(np.sqrt(eff_diel) * 4 * frequency*1e9)

def obtain_coupling_length_for_Qc(frequency, N, Qc, A=257, alpha=2.224, beta=2.01, gamma=1, lc_0=0.056):
    """Returns coupling length to achieve the desired coupling for a given frequency and number of effective 
        resonators. This is very specific to this specific design and will only give results close to the desired 
        Qc. This was obtained from fitting to results given by HFSS, so if you want more accurate values, you 
        should do more careful simulations. 

    Args:
        frequency (float): Resonator frequency in GHz
        N (int): Number of "equivalent" lambda/4 resonators
        Qc (float): Coupling quality factor
        A, alpha, beta, gamma, lc_offset: Model parameters.

    Returns:
        float: Coupling length in mm
    """
    return ((A/frequency)**alpha * N**gamma / Qc)**(1/beta) - lc_0

def compute_coupler_length_from_segments(coupler):
    """Returns the total length of the coupler section.

    Args:
        coupler (CoupledLineTee): CoupledLineTee object

    Returns:
        float: Coupler total length
    """
    coupler = coupler.parse_options()

    L1 = coupler.coupling_length
    L2 = coupler.down_length
    r = coupler.fillet

    return L1 + L2 + r * (np.pi/2 - 2)

def create_resonator(design, resonator_length, ground_feedline_dist, coupling_y_pos, coupling_length, meander_spacing="300um", fillet="80um", feedline_gap="6um", length_tol="1nm", half_length_below_pads="2.4mm"):
    """Generate resonator

    Args:
        design (DesignPlanar): DesignPlanar object
        resonator_length (str): Total resonator length, including the coupling region.
        ground_feedline_dist (str): Distance between coupler and open end of the resonator.
        coupling_y_pos (str): y position of the coupler.
        coupling_length (str): Coupling length.
        meander_spacing (str, optional): Spacing between meandering lines of the resonator. Defaults to "300um".
        fillet (str, optional): Fillet for traces. Defaults to "80um".
        feedline_gap (str, optional): Feedline-resonator gap. Defaults to "6um".
        length_tol (str, optional): Resonator length tolerance when trying to converge to the right length. Defaults to "1nm".
        half_length_below_pads (str, optional): _description_. Defaults to "2.4mm".

    Returns:
        dict: Dictionary of objects (coupler, resonator, open_to_groud, rounded_end)
    """
    # Coupler to feedline
    r_coupler = CoupledLineTee(
        design,
        f"r_coupler",
        options=dict(
            pos_x=0,
            pos_y=coupling_y_pos,
            prime_width="cpw_width",
            prime_gap="cpw_gap",
            second_width="cpw_width",
            second_gap="cpw_gap",
            coupling_space=feedline_gap,
            coupling_length=coupling_length,
            down_length="150um",
            fillet=fillet,
            orientation=180,
            mirror=True,
            open_termination=False
        ))

    # Open pin at the other end of the resonator
    r_open = OpenToGround(
        design,
        f"r_open",
        options=dict(
            pos_x=0,
            pos_y=design.parse_value(ground_feedline_dist) + coupling_y_pos,
            width="cpw_width",
            gap="cpw_gap",
            termination_gap=design.parse_value(design.variables.cpw_width)/2,
            orientation=90
        ))

    # Resonator
    # Here, optimize over lengths of segments above launchpads to achieve the desired length
    N_meanders_below_pads = int(np.ceil(abs(design.parse_value(coupling_y_pos))/design.parse_value(meander_spacing))) # Number of meanders below the pads
    N_meanders_total = int(np.floor(abs(design.parse_value(ground_feedline_dist))/design.parse_value(meander_spacing))) # Total number of meanders

    target_length = design.parse_value(resonator_length) - compute_coupler_length_from_segments(r_coupler) # Remove coupler length
    actual_length = 0

    half_length_above_pads = 3.5 # Can be anything; this will be optimized
    for _ in range(100):
        # Generate anchors for the route
        anchors = OrderedDict()
        between_anchors = OrderedDict()

        i = 0
        ycounter = design.parse_value(coupling_y_pos) + design.parse_value(meander_spacing) + design.parse_value("100um")
        sign_counter = -1
        while i < 2*(N_meanders_total-2):
            half_length = design.parse_value(half_length_below_pads) if i < 2*N_meanders_below_pads-1 else half_length_above_pads

            # Go left/right to turn
            anchors[i] = np.array([sign_counter * half_length, ycounter])
            between_anchors[i] = "S"
            
            # Up by one `meander_spacing`
            i += 1
            ycounter += design.parse_value(meander_spacing)
            anchors[i] = np.array([sign_counter * half_length, ycounter])
            between_anchors[i] = "S"

            sign_counter *= -1
            i += 1

        # Finish with anchor aligned with open to ground
        anchors[i] = np.array([0, ycounter])
        between_anchors[i] = "S"

        r = RouteMixed(
                design,
                f"r",
                options=dict(
                    pin_inputs=dict(
                        start_pin=dict(
                            component=f"r_coupler",
                            pin="second_end"
                        ),
                        end_pin=dict(
                            component=r_open.name,
                            pin="open"
                        )
                    ),
                    fillet=fillet,
                    total_length=target_length,
                    anchors=anchors,
                    between_anchors=between_anchors,
                    lead=dict(
                        start_straight="100um", # This is the same 100um as in ycounter
                        end_straight=0
                    ), 
                    meander=dict(
                        spacing=meander_spacing,
                        asymmetry=design.parse_value(coupling_length)/2
                    )
                ))
        actual_length = r.length

        if abs(target_length - actual_length) < design.parse_value(length_tol):
            break

        # If still not achieve the correct length, compute the difference per meandering and correct `half_length_above_pads`
        half_length_above_pads = half_length_above_pads + (target_length - actual_length)/(2*(N_meanders_total - N_meanders_below_pads))
        if half_length_above_pads <= 0:
            raise ValueError("Decrease `half_length_below_pads` or increase `resonator_length`.")
    else:
        raise ValueError("Could not obtain the desired resonator length after 100 iterations.")

    # Rounded open end
    rounded_end = CircleRaster(
        design, 
        f"r_round_end",
        options=dict(
            radius=design.parse_value(design.variables.cpw_width)/2,
            pos_x=(r.pins.end.points[0][0] + r.pins.end.points[1][0])/2,
            pos_y=r.pins.end.points[0][1]
        ))
    
    rounded_gap = CircleRaster(
        design, 
        f"r_rounded_gap",
        options=dict(
            radius=design.parse_value(design.variables.cpw_width)/2 + design.parse_value(design.variables.cpw_gap),
            pos_x=(r.pins.end.points[0][0] + r.pins.end.points[1][0])/2,
            pos_y=r.pins.end.points[0][1] + design.parse_value(design.variables.cpw_width)/2,
            subtract=True
        ))
    
    # Rounded shorted ends
    pos_x_coupler_short = r_coupler.qgeometry_list()[2].xy[0][0]
    pos_y_coupler_short = r_coupler.qgeometry_list()[2].xy[1][0]

    rounded_short1 = CircleRaster(
        design, 
        f"r_rounded_short1",
        options=dict(
            radius=design.parse_value(design.variables.cpw_gap)/2,
            pos_x=pos_x_coupler_short,
            pos_y=pos_y_coupler_short + design.parse_value(design.variables.cpw_gap)/2 + design.parse_value(design.variables.cpw_width)/2,
            subtract=True
        ))
    rounded_short2 = CircleRaster(
        design, 
        f"r_rounded_short2",
        options=dict(
            radius=design.parse_value(design.variables.cpw_gap)/2,
            pos_x=pos_x_coupler_short,
            pos_y=pos_y_coupler_short - design.parse_value(design.variables.cpw_gap)/2 - design.parse_value(design.variables.cpw_width)/2,
            subtract=True
        ))
    
    return {
        "coupler": r_coupler,
        "resonator": r,
        "open_to_ground": r_open,
        "rounded_end": rounded_end
    }
###
# Main
###
def main():
    # Check parameters
    if not np.isfinite(FREQUENCY) or FREQUENCY <= 0:
        raise ValueError("FREQUENCY should be positive and finite.")
    if not np.isfinite(COUPLING_QUALITY_FACTOR) or COUPLING_QUALITY_FACTOR <= 0:
        raise ValueError("COUPLING_QUALITY_FACTOR should be positive and finite.")
    if not isinstance(NUM_SECTIONS, (int, np.integer)) or NUM_SECTIONS <= 0 or NUM_SECTIONS % 2 == 0:
        raise ValueError("NUM_SECTIONS should be a positive odd integer.")

    # Initialize design
    design = designs.DesignPlanar()

    # Global variables
    design.chips.main.size.size_x = CHIP_SIZE
    design.chips.main.size.size_y = CHIP_SIZE

    design.chips.main.size.center_x = 0
    design.chips.main.size.center_y = 0

    design.variables.cpw_width = CPW_WIDTH
    design.variables.cpw_gap = CPW_GAP

    design.overwrite_enabled = True

    # Launch pads
    launch_pad_options = dict(
        pad_height=LAUNCH_PAD_HEIGHT,
        pad_width=LAUNCH_PAD_WIDTH,
        pad_gap=LAUNCH_PAD_GAP,
        pad_back_gap=LAUNCH_PAD_GAP,
        fillet=LAUNCH_PAD_FILLET,
        taper_height=LAUNCH_TAPER_HEIGHT
    )

    pad_L = LaunchpadWirebondSmooth(
        design, 
        "Pad_L", 
        options=dict(
            **launch_pad_options,
            pos_x=design.parse_value(PAD_TO_CHIP_OFFSET) - design.parse_value(design.chips.main.size.size_x)/2, # Left
            ))

    pad_R = LaunchpadWirebondSmooth(
        design, 
        "Pad_R", 
        options=dict(
            **launch_pad_options,
            pos_x=design.parse_value(design.chips.main.size.size_x) - design.parse_value(PAD_TO_CHIP_OFFSET) - design.parse_value(design.chips.main.size.size_x)/2, # Right
            orientation=180
            ))

    # Create resonator
    res_length = obtain_resonator_length(FREQUENCY) * NUM_SECTIONS
    coupling_length = obtain_coupling_length_for_Qc(FREQUENCY, NUM_SECTIONS, COUPLING_QUALITY_FACTOR)

    if not np.isfinite(coupling_length) or coupling_length < 0:
        raise ValueError("Invalid coupling length. Decrease Qc or the frequency.")

    el = create_resonator(
        design,
        resonator_length=res_length, 
        ground_feedline_dist=RESONATOR_HEIGHT,
        coupling_length=coupling_length+design.parse_value(CPW_FILLET), 
        coupling_y_pos=design.parse_value(COUPLER_Y_POS),
        meander_spacing=MEANDER_SPACING, 
        fillet=CPW_FILLET, 
        half_length_below_pads=HALF_LENGTH_BELOW_PADS)

    actual_length = el["resonator"].length + compute_coupler_length_from_segments(el["coupler"])
    print(f"R @ {FREQUENCY:.3f} GHz has total length {actual_length:.6f} mm and coupling length {coupling_length*1e3:.1f} um")

    # Connect left pad to resonator
    pads_start_straight = "300um"
    RouteFramed(design, "L_first", options=dict(
        pin_inputs=dict(
            start_pin=dict(
                component=pad_L.name,
                pin="tie"
            ),
            end_pin = dict(
                component=el["coupler"].name,
                pin="prime_end"
            )
        ),
        fillet=CPW_FILLET,
        lead=dict(
            start_straight=pads_start_straight,
            end_straight=abs(el["coupler"].pins.prime_end.points[0][0] - pad_L.pins.tie.points[0][0]) - design.parse_value(pads_start_straight)
        )
    ))

    # Connect right pad to resonator
    RouteFramed(design, "R_last", dict(
        pin_inputs=dict(
            start_pin=dict(
                component=el["coupler"].name,
                pin="prime_start" 
            ),
            end_pin = dict(
                component=pad_R.name,
                pin="tie"
            )
        ),
        fillet=CPW_FILLET,
        lead=dict(
            end_straight=pads_start_straight,
            start_straight=abs(el["coupler"].pins.prime_start.points[0][0] - pad_R.pins.tie.points[0][0]) - design.parse_value(pads_start_straight)
        )
    ));

    check_design(design, CHIP_SIZE, DICING_WIDTH)

    # Add chip border, EBL markers and label
    ChipBorder(
        design,
        f"chip_border",
        options=dict(
            pos_x=design.chips.main.size.center_x,
            pos_y=design.chips.main.size.center_y,

            chip_width=design.chips.main.size.size_x,
            chip_height=design.chips.main.size.size_y,

            dicing_width=DICING_WIDTH,
            dicing_length_ratio=0.95,

            corners_width="5 um",
            corners_length="20 um"
        )
    )

    EBLCorners(
        design,
        f"EBL_marks",
        options=dict(
            pos_x=design.chips.main.size.center_x,
            pos_y=design.chips.main.size.center_y,

            box_width=design.chips.main.size.size_x,
            box_height=design.chips.main.size.size_y,

            distance_from_corners=EBL_DISTANCE_FROM_CORNERS,
            marker_size=EBL_MARKER_SIZE,
            line_width=EBL_LINE_WIDTH,
        )
    )

    Text(
        design,
        f"chip_label",
        options=dict(
            pos_x=0,
            pos_y=-design.parse_value(design.chips.main.size.size_y)/2 + design.parse_value("250um"),

            text=CHIP_LABEL,
            font="DejaVu Sans",

            size_um=150
        )
    );

    # Generate gds
    gds = design.renderers.gds

    gds.options.no_cheese["view_in_file"]["main"]={1: False}
    gds.options.cheese["view_in_file"]["main"]={1: False}
    gds.options.fabricate = True
    gds.options.negative_mask = dict(main=[1])

    export_design(design, [el], pad_L, pad_R, CHIP_SIZE, DICING_WIDTH, OUTPUT_FILENAME)

if __name__ == "__main__":
    main()
