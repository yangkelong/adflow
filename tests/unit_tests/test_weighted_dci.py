"""CPU-only validation of malformed static CSR inputs. No CUDA or MPI required."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from importlib.util import module_from_spec, spec_from_file_location

spec = spec_from_file_location("weighted", Path(__file__).resolve().parents[2] / "adflow/weighted.py")
weighted = module_from_spec(spec)
spec.loader.exec_module(weighted)
load = weighted.load


class OperatorValidation(unittest.TestCase):
    def setUp(self):
        temp=TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.file=Path(temp.name)/'tiny.npz'
        self.valid=dict(dims=[[2,1,2]],mask=[1,0,-1,-1],receptor=[2,3],level=[0,1],
                        offsets=[0,1,2],donor=[0,2],weight=[1.,1.])

    def read(self, **changes):
        np.savez(self.file,**(self.valid | changes))
        return load(self.file)

    def test_chain(self):
        data=self.read()
        self.assertEqual(data['level'].tolist(),[0,1])

    def test_invalid(self):
        for fields in (dict(donor=[1,0]), dict(donor=[0,4]), dict(donor=[0,-1]), dict(level=[0,0]),
                       dict(receptor=[2,2]),dict(offsets=[0,0,2]),dict(weight=[1.,.5]),
                       dict(weight=[np.nan,1.]),dict(weight=np.ones(2,np.float32)),
                       dict(dims=[[2,1,3]])):
            with self.subTest(changes=fields), self.assertRaises(ValueError):
                self.read(**fields)

    def test_cycle(self):
        cyclic=dict(offsets=[0,2,4],donor=[0,3,0,2],level=[-1,-1])
        self.read(**cyclic, weight=[.8,.2,.8,.2])
        with self.assertRaisesRegex(ValueError,'contractive'):
            self.read(**cyclic, weight=[.05,.95,.05,.95])


if __name__ == '__main__':
    unittest.main()
