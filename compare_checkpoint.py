"""Compare a newly generated table with its archived counterpart."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
p = argparse.ArgumentParser(description=__doc__)
p.add_argument('dataset', choices=['mob','lung'])
p.add_argument('table', type=Path)
a = p.parse_args()
root = Path(__file__).resolve().parent / 'source_data'
if a.dataset == 'mob':
    ref = root / 'mob/marker_module_CoSR_v2_full.csv'
    keys = ['module','sample','adapt_value']
    cols = ['module_score','CoSRu','CoSRv','CoSR_magnitude','localR2']
else:
    ref = root / 'biological_unit_CoSR_remodeling_metrics_primary.csv'
    keys = ['program','subject_alias','tissue_alias','FS']
    cols = ['mean_program_score','median_CoSR_norm_reliable','q90_CoSR_norm_reliable','fraction_active_eligible_spots']
def load(path):
    return pd.read_csv(path).set_index(keys,verify_integrity=True).sort_index()[cols]
expected, actual = load(ref), load(a.table)
pd.testing.assert_index_equal(actual.index,expected.index)
np.testing.assert_allclose(actual.values,expected.values,rtol=1e-6,atol=1e-8,equal_nan=True)
print(f'Matched {len(actual)} rows and {len(cols)} numeric columns')
