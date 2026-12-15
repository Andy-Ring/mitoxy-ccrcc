import unittest

import numpy as np
import pandas as pd

from mitoxy.analysis import GENES
from mitoxy.score_sample import fit_reference, project


class FrozenScoringTests(unittest.TestCase):
    def setUp(self):
        self.expr = pd.DataFrame(np.random.default_rng(9).normal(size=(12,4)),columns=GENES)
        self.ref = fit_reference(self.expr.iloc[:10],'example-log')

    def test_projection_is_independent_of_query_batch(self):
        sample = self.expr.iloc[-1:]
        for genes,name in [(GENES,'Equal4'),(GENES[:3],'Core3')]:
            single = project(sample,self.ref,'example-log',[name])
            batch = project(self.expr,self.ref,'example-log',[name])
            np.testing.assert_allclose(single,batch.iloc[-1:])
            train = self.expr.iloc[:10][genes]
            standardized = (train-train.mean())/train.std(ddof=0)
            raw = ((sample[genes]-train.mean())/train.std(ddof=0)).mean(axis=1)
            expected = (raw-standardized.mean(axis=1).mean())/standardized.mean(axis=1).std(ddof=0)
            np.testing.assert_allclose(single[name+'_per_SD'],expected)

    def test_missing_incompatible_and_constant_inputs(self):
        missing = self.expr.drop(columns='SLC7A11')
        with self.assertRaises(KeyError):
            project(missing,self.ref,'example-log',['Equal4'])
        self.assertTrue(project(missing,self.ref,'example-log',['Core3']).notna().all().all())
        with self.assertRaises(ValueError):
            project(self.expr,self.ref,'raw-TPM',['Equal4'])
        with self.assertRaises(ValueError):
            project(self.expr.assign(BAX=np.nan),self.ref,'example-log',['Core3'])
        with self.assertRaises(ValueError):
            fit_reference(self.expr.assign(BID=0),'example-log')
