###
# Imports
###
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

import gdstk
import numpy as np

import make_designQ as Q
import make_designM as M

###
# Helper functions
###
def read_mask(filename):
    """Compare all polygons without the GDS timestamps."""
    lib = gdstk.read_gds(str(filename))
    chip, = lib.top_level()
    polygons = sorted((p.layer, p.datatype, p.points.tobytes()) for p in chip.get_polygons())
    return lib.unit, lib.precision, polygons

###
# Tests
###
class TestDesigns(TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)

    def test_default_masks(self):
        # Generate both chips in the same Python session
        for design in [Q, M]:
            filename = design.OUTPUT_FILENAME
            reference = Path(__file__).resolve().parents[1] / f"{filename}.gds"
            with patch.object(design, "OUTPUT_FILENAME", self.folder / filename):
                design.main()
            self.assertEqual(read_mask(reference), read_mask(self.folder / f"{filename}.gds"))

    def test_coupling_lengths(self):
        freqs = np.linspace(4.5, 7.5, 8)
        lengths = Q.obtain_coupling_length_for_Qc(freqs, 5e5)
        np.testing.assert_allclose(lengths*1e3, [80, 68, 58, 50, 43, 37, 32, 27], atol=0.5)
        self.assertAlmostEqual(M.obtain_coupling_length_for_Qc(6, 33, 5e5), 0.476, places=3)

    def test_rearrange_frequencies(self):
        Qc = [8e5, 1e5, 7e5, 2e5, 6e5, 3e5, 5e5, 4e5]
        with patch.object(Q, "COUPLING_QUALITY_FACTORS", Qc), patch.object(Q, "OUTPUT_FILENAME", self.folder / "mixed"):
            with patch.object(Q, "obtain_coupling_length_for_Qc", wraps=Q.obtain_coupling_length_for_Qc) as coupling:
                Q.main()
        pairs = {call.args[0]: call.kwargs["Qc"] for call in coupling.call_args_list}
        self.assertEqual(pairs, dict(zip(np.linspace(4.5, 7.5, 8), Qc)))

    def test_invalid_designs(self):
        cases = [
            (Q, dict(FREQUENCY_START=0), "positive"),
            (Q, dict(COUPLING_QUALITY_FACTORS=[2e6]*8), "coupling length"),
            (Q, dict(COUPLING_QUALITY_FACTORS=[5e3]*8), "feedline"),
            (Q, dict(NUM_RESONATORS=20, COUPLING_QUALITY_FACTORS=[5e5]*20), "overlapping"),
            (M, dict(NUM_SECTIONS=32), "odd"),
            (M, dict(NUM_SECTIONS=7), "resonator_length"),
            (M, dict(FREQUENCY=5), "dicing"),
            (M, dict(COUPLING_QUALITY_FACTOR=2e4), "fillet")
        ]

        # A failed run should leave the previous mask intact
        filename = self.folder / "previous.gds"
        filename.write_bytes(b"previous mask")
        for design, parameters, message in cases:
            with self.subTest(parameters=parameters):
                with patch.multiple(design, OUTPUT_FILENAME=filename.with_suffix(""), **parameters):
                    with self.assertRaisesRegex(ValueError, message):
                        design.main()
                self.assertEqual(filename.read_bytes(), b"previous mask")

    def test_failed_export(self):
        from qiskit_metal.renderers.renderer_gds.gds_renderer import QGDSRenderer

        with patch.object(Q, "OUTPUT_FILENAME", self.folder / "failed"):
            with patch.object(QGDSRenderer, "export_to_gds", return_value=0):
                with self.assertRaises(OSError):
                    Q.main()
            self.assertFalse((self.folder / "failed.gds").exists())

            # The failed export should not affect the next design
            Q.main()
            self.assertTrue((self.folder / "failed.gds").exists())
