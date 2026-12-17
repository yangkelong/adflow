"""CPU-only checks of the external two-stage file contract."""
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

try:
    import h5py
except ImportError:
    h5py = None

spec = spec_from_file_location("external_dci", Path(__file__).resolve().parents[2] / "adflow/external_dci.py")
dci = module_from_spec(spec)
spec.loader.exec_module(dci)


@unittest.skipIf(h5py is None, "h5py is needed for external connectivity")
class TestTwoStage(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "operator.h5"
        self.grid = self.path.with_suffix(".cgns")
        self.grid.write_bytes(b"synthetic mesh identifier")
        with h5py.File(self.path, "w") as f:
            f.attrs.update(mode="two_stage", schema="adflow_two_stage_v1", index_base=1,
                           pointer_base=0, slot_order="host,i-,i+,j-,j+,00,10,01,11",
                           mesh_sha256=sha256(self.grid.read_bytes()).hexdigest())
            f["dims"] = [[4, 3, 1]]
            f["block_ptr"] = [0, 12]
            f["iblank"] = [1]*11 + [-1]
            f["host"] = [[1, 2, 2, 1]]
            f["receptor"] = [[1, 4, 3, 1]]
            f["slot_id0"] = [[5, 4, 6, 1, 9, 0, 2, 8, 10]]
            f["param"] = [[0.2, 0.7, 0.5]]

    def load(self):
        return dci._load_two_stage(self.path, self.grid)

    def test_sizes_and_schema(self):
        self.assertEqual(self.load()[5].shape, (1, 9))
        with h5py.File(self.path, "r+") as f:
            f.attrs["schema"] = "adflow_two_stage_sample_v1"
        self.load()
        with h5py.File(self.path, "r+") as f:
            f.attrs["schema"] = "adflow_two_stage_v2"
        with self.assertRaises(ValueError):
            self.load()

    def test_bad_slots(self):
        for col, value in [(0, -1), (1, 11), (2, 12), (5, -1), (7, -2)]:
            with h5py.File(self.path, "r+") as f:
                old = f["slot_id0"][0, col]
                f["slot_id0"][0, col] = value
            with self.subTest(col=col), self.assertRaises(ValueError):
                self.load()
            with h5py.File(self.path, "r+") as f:
                f["slot_id0"][0, col] = old

    def test_hole(self):
        with h5py.File(self.path, "r+") as f:
            f["iblank"][4] = 0
        with self.assertRaisesRegex(ValueError, "SOLVE"):
            self.load()

    def test_mesh_identity(self):
        self.grid.write_bytes(b"different mesh")
        with self.assertRaisesRegex(ValueError, "grid mismatch"):
            self.load()


if __name__ == "__main__":
    unittest.main()
