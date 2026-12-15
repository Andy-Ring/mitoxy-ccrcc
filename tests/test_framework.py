"""Figure 8 must use real matched patient scores and resolve its inputs."""
from unittest import TestCase
import pandas as pd
from mitoxy.framework import paired_data
from mitoxy.workflow import order


class Figure8Inputs(TestCase):
    def test_dependencies(self):
        required = {'cellular', 'clinical', 'round2_revision', 'tcga_sensitivities'}
        self.assertTrue(required.issubset(order(['figure8'])))

    def test_pairs_exclude_incomplete_and_keep_direction(self):
        source = pd.DataFrame([('a','Macro',2), ('b','Tumor',1), ('c','Macro',5),
                               ('a','Tumor',4), ('b','Macro',2)],
                              columns=['patient','cell_type','Equal4'])
        pairs=paired_data(source)
        self.assertEqual(list(pairs.index), ['a','b'])
        self.assertEqual(pairs.Tumor.tolist(), [4,1])
        self.assertEqual(pairs.Macro.tolist(), [2,2])
        with self.assertRaises(ValueError):
            paired_data(pd.concat([source,source.iloc[:1]]))
