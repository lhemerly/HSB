#!/usr/bin/env python3
"""Check that published numeric decoding cannot resolve arbitrary pickle globals."""
import io
import pickle
import unittest
import numpy as np
from read_cardiac_benchmark_curves import NumericPickle,numeric


class Curves(unittest.TestCase):
    def test_numeric_arrays_and_scalars(self):
        source={'time':np.array([.01,.02]),'value':np.float64(.5)}
        self.assertEqual(numeric(NumericPickle(io.BytesIO(pickle.dumps(source,protocol=4))).load()),{'time':[.01,.02],'value':.5})

    def test_arbitrary_globals_and_object_values_reject(self):
        class Bad:
            def __reduce__(self):return eval,('1+1',)
        with self.assertRaises(ValueError):NumericPickle(io.BytesIO(pickle.dumps(Bad()))).load()
        with self.assertRaises(ValueError):NumericPickle.scalar(np.dtype('O'),b'not a pointer')
        for array in [np.array([object()],dtype=object),np.array([np.nan]),np.zeros(10001)]:
            with self.assertRaises((ValueError,AssertionError)):numeric(array)


if __name__=='__main__':unittest.main()
