"""Regression checks for clinical records and the public scoring example."""
import csv
import json
import sys
import tempfile
import tomllib
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

from mitoxy import __version__, score_sample
from mitoxy.data import ROOT, sha256
from mitoxy.os_kirc import endpoints, fit_models
from mitoxy.recovered_inputs import stage_clinical


def example_case(status='Alive', death=None):
    return {
        'demographic': {'vital_status': status, 'days_to_death': death},
        'diagnoses': [
            {'classification_of_tumor': 'prior', 'days_to_last_follow_up': 110},
            {'classification_of_tumor': 'primary', 'days_to_last_follow_up': 20},
        ],
        'follow_ups': [
            {'days_to_follow_up': 77, 'timepoint_category': 'Follow-up'},
            {'days_to_follow_up': 44, 'timepoint_category': 'Last Contact'},
            {'days_to_follow_up': -2}, {},
        ],
    }


class Records(unittest.TestCase):
    def test_last_valid_time_in_either_source(self):
        case = example_case()
        out = endpoints(case)
        self.assertEqual((out['os_days'], out['last_contact'], out['diagnosis_only']), (77, 44, 20))
        case['diagnoses'][1]['days_to_last_follow_up'] = 86
        self.assertEqual(endpoints(case)['os_days'], 86)
        del case['diagnoses'][1]['days_to_last_follow_up']
        self.assertEqual(endpoints(case)['os_days'], 77)
        case['follow_ups'] = []
        self.assertTrue(np.isnan(endpoints(case)['os_days']))

    def test_death_and_unknown_status(self):
        self.assertEqual(endpoints(example_case('Dead', 12))['os_days'], 12)
        for case in [example_case('Dead'), example_case('Dead', -2), example_case('Unknown', 12)]:
            self.assertTrue(np.isnan(endpoints(case)['os_days']))
        day_zero = endpoints(example_case('Dead', 0))
        self.assertEqual((day_zero['os_days'], day_zero['half_day']), (0, .5))

    def test_case_flow_and_no_duplicate_patient(self):
        rng = np.random.default_rng(7)
        rows = []
        for i in range(160):
            dead = i % 3 == 0
            day = int(rng.integers(1, 60))
            case = example_case('Dead' if dead else 'Alive', day if dead else None)
            case['diagnoses'][1]['days_to_last_follow_up'] = day if i % 5 else None
            case['follow_ups'][0]['days_to_follow_up'] = day
            rows.append(dict(sample_id=str(i), mitoxy_sd=rng.normal(), male=i % 2,
                             grade=rng.integers(1,5), stage=rng.integers(1,5), age=rng.normal(60,8),
                             **endpoints(case)))
        frame = pd.DataFrame(rows)
        frame.loc[1, 'grade'] = np.nan
        main, audit = fit_models(frame)
        self.assertEqual(main.n.tolist(), [160,160,159])
        self.assertEqual(main.events.nunique(), 1)
        self.assertTrue((audit.events+audit.censored == audit.n).all())
        old = audit.loc[audit.analysis.str.startswith('Diagnosis only')].iloc[0]
        self.assertEqual(old.events, main.events.iloc[0])
        self.assertLess(old.censored, audit.censored.iloc[0])
        with self.assertRaises(ValueError):
            fit_models(pd.concat([frame,frame.iloc[:1]]))

    def test_snapshot_integrity_and_stale_cache(self):
        with (ROOT/'config/original_public_source_manifest.csv').open() as f:
            rows = list(csv.DictReader(f))
        source, = [r for r in rows if r['role'] == 'clinical API response']
        with tempfile.TemporaryDirectory() as tmp, patch('mitoxy.recovered_inputs.ROOT',Path(tmp)):
            path = Path(tmp)
            (path/'config').symlink_to(ROOT/'config',target_is_directory=True)
            dest = path/source['relative_path']
            dest.parent.mkdir(parents=True)
            dest.write_text('stale')
            stage_clinical(rows)
            self.assertEqual(sha256(dest),source['sha256'])
            with self.assertRaises(ValueError):
                stage_clinical([{**source,'sha256':'mismatch'}])


class ScoringCLI(unittest.TestCase):
    def test_csv_example_and_legacy_tsv(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            ref, out = folder/'ref.json', folder/'scores.csv'
            source = ROOT/'examples/Mitoxy_Example_Input.csv'
            argv = ['score_sample','--scale','synthetic','--input',str(source),
                    '--output',str(out),'--fit-reference',str(ref)]
            with patch.object(sys,'argv',argv):
                score_sample.main()
            expect = pd.read_csv(ROOT/'examples/Mitoxy_Example_Output.csv',index_col=0)
            actual = pd.read_csv(out,index_col=0)
            pd.testing.assert_frame_equal(actual[expect.columns].round(3),expect)
            inp = folder/'original.tsv'
            pd.read_csv(source,index_col=0).to_csv(inp,sep='\t',index_label='sample')
            argv[4], argv[6], argv[7] = str(inp), str(folder/'out.tsv'), '--reference'
            with patch.object(sys,'argv',argv):
                score_sample.main()
            again = pd.read_csv(folder/'out.tsv',sep='\t',index_col=0)
            pd.testing.assert_frame_equal(again,actual,check_names=False)
            inp.write_text('sample\tBAK1\tBAK1\ns1\t3\t2\n')
            with self.assertRaises(ValueError):
                score_sample.read_expression(inp)

    def test_release_numbers_agree(self):
        version = tomllib.loads((ROOT/'pyproject.toml').read_text())['project']['version']
        cff = next(line for line in (ROOT/'CITATION.cff').read_text().splitlines()
                   if line.startswith('version:')).split(':',1)[1].strip().strip("'\"")
        self.assertEqual((__version__, cff),(version,version))
