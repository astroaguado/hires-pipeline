import sys, unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hires_handle_base as b

class RVOrderSelection(unittest.TestCase):
    def test_reddest_containing_order_only_for_rv(self):
        w=np.array([np.linspace(4820,4880,200),np.linspace(4840,4900,200),np.linspace(4901,4960,200)])
        data={'wave':w,'flux':np.ones_like(w),'err':np.ones_like(w)}
        captured=[]
        def merge(payload,ccds):
            captured.append(payload['ccd1']['wave'].copy())
            return {'ccd1': {'wave':w[1], 'flux':np.ones(200)}}
        with patch.object(b,'vacuum_to_air',side_effect=lambda x:x), patch.object(b,'resolve_template_spec',return_value=('mock','.',{'ccd1':'mock'})), patch.object(b,'build_merged_from_single_exposure',side_effect=merge), patch.object(b,'measure_single_ccd_rv_from_merged',return_value=(-300.,200)):
            result=b.measure_individual_rv_candidates({'exp':{'ccd1':data}},'exp',{'ccds':['ccd1'],'rv_reddest_order_containing':{'ccd1':4861.33}})
        np.testing.assert_equal(captured[0],w[1:2])
        self.assertEqual(data['wave'].shape,(3,200))
        self.assertEqual(result['exposures']['exp']['ccd1']['rv_selected_order']['index_zero_based'],1)

if __name__=='__main__':unittest.main()
