###
# Imports
###
from qiskit_metal import designs

from qiskit_metal.qlibrary.couplers.coupled_line_tee import CoupledLineTee
from qiskit_metal.qlibrary.tlines.meandered import RouteMeander
from qiskit_metal.qlibrary.tlines.straight_path import RouteStraight
from qiskit_metal.qlibrary.terminations.open_to_ground import OpenToGround

from qiskit_metal.qlibrary.sample_shapes.circle_raster import CircleRaster

import numpy as np
import scipy.constants as sc 

from utils import check_design, export_design

from components.ChipBorder import ChipBorder
from components.EBLCorners import EBLCorners
from components.LaunchpadWirebondSmooth import LaunchpadWirebondSmooth
from components.Text import Text

###
# Parameters - you can change these
###
FREQUENCY_START           =   4.5 # GHz
FREQUENCY_STOP            =   7.5 # GHz
COUPLING_QUALITY_FACTORS  =   [5e5] * 8 # In order from FREQUENCY_START to FREQUENCY_STOP

OUTPUT_FILENAME           =   "gds/quarter-wave"

QC_LABEL                  =   f"Qc {COUPLING_QUALITY_FACTORS[0]/1e3:.0f}k" if len(set(COUPLING_QUALITY_FACTORS)) == 1 else "Mixed Qc"
CHIP_LABEL                =   f"AV          Quarter-wave reference design | 3/6/3 um | {FREQUENCY_START:.1f} - {FREQUENCY_STOP:.1f} GHz | {QC_LABEL}"

EPSILON_EFF               =   6.38

###
# Other parameters
###
NUM_RESONATORS = len(COUPLING_QUALITY_FACTORS) # Default is 8
CHIP_SIZE = "7.5 mm"
DICING_WIDTH = "100 um"

CPW_WIDTH = "6 um"
CPW_GAP = "3 um"

CPW_FILLET = "75 um"
RESONATOR_WIDTH = "600 um"

PAD_TO_RESONATOR_OFFSET = "0.35 mm"
PAD_TO_CHIP_OFFSET = "750 um"

LAUNCH_PAD_FILLET = "50 um"
LAUNCH_PAD_GAP = "185 um"
LAUNCH_PAD_HEIGHT = "200 um"
LAUNCH_PAD_WIDTH = "400 um"
LAUNCH_TAPER_HEIGHT = "200 um"

REARRANGE_FREQUENCIES = True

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
        eff_diel (float, optional): Effective dielectric constant. Defaults to 6.38 based on measurements.

    Returns:
        float: Resonator length in mm
    """
    return 1e3*sc.c/(np.sqrt(eff_diel) * 4 * frequency*1e9)

def obtain_coupling_length_for_Qc(frequency, Qc, A=231.3, alpha=2.282, beta=1.913, lc_0=0.0356):
    """Returns coupling length to achieve the desired coupling for a given frequency. This is very specific to 
        this specific design and will only give results close to the desired Qc. This was obtained from fitting to
        results given by HFSS, so if you want more accurate values, you should do more careful simulations.

    Args:
        frequency (float): Resonator frequency in GHz
        Qc (float): Coupling quality factor
        A, alpha, beta, lc_offset: Model parameters. 

    Returns:
        float: Coupling length in mm
    """
    return ((A/frequency)**alpha / Qc)**(1/beta) - lc_0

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

def create_resonator(design, idx, start_pos, resonator_length, coupling_length, fillet = "80um", resonator_width = "600um", feedline_gap="6um"):
    """Generate resonator

    Args:
        design (DesignPlanar): DesignPlanar object
        idx (int): Index along the feedline
        start_pos (float): Reference position for the resonator (on the x-axis)
        resonator_length (str): Total resonator length, including the coupling region.
        coupling_length (str): Coupling length.
        fillet (str, optional): Fillet for traces. Defaults to "80um".
        resonator_width (str, optional): Resonator width. Defaults to "600um".
        feedline_gap (str, optional): Feedline-resonator gap. Defaults to "6um".

    Returns:
        dict: Dictionary of objects (coupler, resonator, open_to_groud, rounded_end)
    """
    # Flag to know if the resonator is below (odd index) or above (even index) the feedline
    is_below_feedline = (idx % 2) == 1
    sign = -1 if is_below_feedline else 1

    # Coupler to feedline
    r_coupler = CoupledLineTee(
        design,
        f"r{idx}_coupler",
        options=dict(
            pos_x=start_pos,
            prime_width="cpw_width",
            prime_gap="cpw_gap",
            second_width="cpw_width",
            second_gap="cpw_gap",
            coupling_space=feedline_gap,
            coupling_length=coupling_length,
            down_length="150um",
            fillet=fillet,
            orientation=0 if is_below_feedline else 180,
            mirror=False if is_below_feedline else True,
            open_termination=False
        ))

    # Open pin at the other end of the resonator
    r_open = OpenToGround(
        design,
        f"r{idx}_open",
        options=dict(
            pos_x=start_pos - design.parse_value(resonator_width) + coupling_length/2,
            pos_y=sign * (design.parse_value("400um") + design.parse_value(resonator_length)/4),
            width="cpw_width",
            gap="cpw_gap",
            termination_gap=design.parse_value(design.variables.cpw_width)/2,
            orientation=270 if is_below_feedline else 90
        ))

    # Resonator
    r = RouteMeander(
        design,
        f"r{idx}",
        options=dict(
            pin_inputs=dict(
                start_pin=dict(
                    component=f"r{idx}_coupler",
                    pin="second_end"
                ),
                end_pin=dict(
                    component=r_open.name,
                    pin="open"
                )
            ),
            fillet=fillet,
            total_length=resonator_length - compute_coupler_length_from_segments(r_coupler), # Remove coupler length
            lead=dict(
                start_straight=design.parse_value(resonator_length)/5,
                end_straight="0um"
            ), 
            meander=dict(
                spacing=round(abs(design.parse_value(r_open.options.pos_x) - r_coupler.pins.second_end.points[0][0])/2.05,2), # ~Half of coupler to ground distance
                asymmetry="0um"
            )
        ))

    # Rounded open end
    rounded_end = CircleRaster(
        design, 
        f"r{idx}_round_end",
        options=dict(
            radius=design.parse_value(design.variables.cpw_width)/2,
            pos_x=(r.pins.end.points[0][0] + r.pins.end.points[1][0])/2,
            pos_y=r.pins.end.points[0][1]
        ))
    
    rounded_gap = CircleRaster(
        design, 
        f"r{idx}_rounded_gap",
        options=dict(
            radius=design.parse_value(design.variables.cpw_width)/2 + design.parse_value(design.variables.cpw_gap),
            pos_x=(r.pins.end.points[0][0] + r.pins.end.points[1][0])/2,
            pos_y=r.pins.end.points[0][1] + sign * design.parse_value(design.variables.cpw_width)/2,
            subtract=True
        ))
    
    # Rounded shorted ends
    pos_x_coupler_short = r_coupler.qgeometry_list()[2].xy[0][0]
    pos_y_coupler_short = r_coupler.qgeometry_list()[2].xy[1][0]

    rounded_short1 = CircleRaster(
        design, 
        f"r{idx}_rounded_short1",
        options=dict(
            radius=design.parse_value(design.variables.cpw_gap)/2,
            pos_x=pos_x_coupler_short,
            pos_y=pos_y_coupler_short + design.parse_value(design.variables.cpw_gap)/2 + design.parse_value(design.variables.cpw_width)/2,
            subtract=True
        ))
    rounded_short2 = CircleRaster(
        design, 
        f"r{idx}_rounded_short2",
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

def rearrange_array(arr, initial_sort=True):
    """Rearranges an array to increase detunings between neighboring resonators -- to mitigate direct coupling between resonators.

    Args:
        arr (list): Array. The number of elements should be a multiple of 4.
        initial_sort (bool, optional): Initially sort the array. Defaults to True. Should be true if `arr` is the array of frequencies.

    Returns:
        list: Rearranged array
    """
    if initial_sort:
        arr = sorted(arr) # Start by sorting the array

    # Split into four groups
    ll = arr[:len(arr)//4]
    l = arr[len(arr)//4:len(arr)//2]
    r = arr[len(arr)//2:3*len(arr)//4]
    rr = arr[3*len(arr)//4:]

    # Four by four, add one element of each group to the resulting list (in this order: 1, 4, 2, 3)
    res = []
    for a, b, c, d in zip(ll, l, r, rr):
        res.append(a)
        res.append(d)
        res.append(b)
        res.append(c)

    return np.array(res)

###
# Main
###
def main():
    # Check parameters
    if NUM_RESONATORS < 2:
        raise ValueError("At least two resonators are needed.")
    if not np.all(np.isfinite([FREQUENCY_START, FREQUENCY_STOP])) or min(FREQUENCY_START, FREQUENCY_STOP) <= 0:
        raise ValueError("Both frequencies should be positive and finite.")
    if not np.all(np.isfinite(COUPLING_QUALITY_FACTORS)) or min(COUPLING_QUALITY_FACTORS) <= 0:
        raise ValueError("All coupling quality factors should be positive and finite.")

    # Initialize design
    design = designs.DesignPlanar()

    # Global variables
    design.chips.main.size.size_x = CHIP_SIZE
    design.chips.main.size.size_y = CHIP_SIZE

    design.chips.main.size.center_x = 0
    design.chips.main.size.center_y = 0

    design.variables.cpw_width = CPW_WIDTH
    design.variables.cpw_gap = CPW_GAP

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

    # Create resonators
    freqs = np.linspace(FREQUENCY_START, FREQUENCY_STOP, NUM_RESONATORS)
    Qc = COUPLING_QUALITY_FACTORS
    if REARRANGE_FREQUENCIES:
        if NUM_RESONATORS % 4 != 0:
            raise ValueError(f"When rearranging frequencies, the number of resonators ({NUM_RESONATORS}) should be divisible by 4.")

        # Apply the same permutation to the frequencies and their coupling quality factors
        indices = rearrange_array(np.argsort(freqs), initial_sort=False)
        freqs = freqs[indices]
        Qc = np.array(Qc)[indices]

    feedline_length = pad_R.pins.tie.points[0,0] - pad_L.pins.tie.points[0,0]
    pad_to_res_offset = design.parse_value(PAD_TO_RESONATOR_OFFSET)

    res_neighbor_dist = (feedline_length - 2*pad_to_res_offset - NUM_RESONATORS*design.parse_value(RESONATOR_WIDTH))/(NUM_RESONATORS-1)
    start_res_pos = pad_L.pins.tie.points[0,0] + pad_to_res_offset + design.parse_value(RESONATOR_WIDTH)

    els = []
    for idx, freq in enumerate(freqs):
        res_length = obtain_resonator_length(freq)
        coupling_length = obtain_coupling_length_for_Qc(freq, Qc=Qc[idx])

        if not np.isfinite(coupling_length) or coupling_length < 0:
            raise ValueError(f"Invalid coupling length at {freq:.3f} GHz. Decrease Qc or the frequency.")

        els.append(create_resonator(
            design, 
            idx, 
            start_res_pos + idx * (res_neighbor_dist + design.parse_value(RESONATOR_WIDTH)), 
            resonator_length=res_length, 
            coupling_length=coupling_length+design.parse_value(CPW_FILLET), 
            resonator_width=RESONATOR_WIDTH, 
            fillet=CPW_FILLET))

        actual_length = els[-1]["resonator"].length + compute_coupler_length_from_segments(els[-1]["coupler"])
        if not np.isfinite(actual_length) or abs(actual_length - res_length) > design.parse_value("1nm"):
            raise ValueError(f"R{idx} has length {actual_length:.6f} mm instead of {res_length:.6f} mm.")

        print(f"R{idx} @ {freq:.3f} GHz has total length {actual_length:.6f} mm and coupling length {coupling_length*1e3:.2f} um")

    # Connect left pad to first resonator
    RouteStraight(design, "L_first", dict(
        pin_inputs=dict(
            start_pin=dict(
                component=pad_L.name,
                pin="tie"
            ),
            end_pin = dict(
                component=els[0]["coupler"].name,
                pin="prime_end"
            )
        )
    ))

    # Connect resonators together
    for i in range(NUM_RESONATORS-1):
        RouteStraight(design, f"r{i}-r{i+1}", dict(
            pin_inputs=dict(
                start_pin=dict(
                    component=els[i]["coupler"].name,
                    pin="prime_start" if (i % 2 == 0) else "prime_end"
                ),
                end_pin = dict(
                    component=els[i+1]["coupler"].name,
                    pin="prime_start" if (i % 2 == 0) else "prime_end"
                )
            )
        ))

    # Connect right pad to last resonator
    RouteStraight(design, "R_last", dict(
        pin_inputs=dict(
            start_pin=dict(
                component=els[-1]["coupler"].name,
                pin="prime_end" if (NUM_RESONATORS % 2 == 0) else "prime_start"
            ),
            end_pin = dict(
                component=pad_R.name,
                pin="tie"
            )
        )
    ));

    check_design(design, CHIP_SIZE, DICING_WIDTH)

    # Add chip border and label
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

    export_design(design, els, pad_L, pad_R, CHIP_SIZE, DICING_WIDTH, OUTPUT_FILENAME)

if __name__ == "__main__":
    main()
