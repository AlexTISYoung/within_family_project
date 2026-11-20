import csv
import importlib.util
from pathlib import Path
import tempfile
import unittest
import numpy as np
import pandas as pd
SPEC = importlib.util.spec_from_file_location("table2", Path(__file__).resolve().parents[1] / "scripts/analysis/extract_supplementary_table2_v2_stats.py")
m = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(m)

class EffectiveNTest(unittest.TestCase):
    def run_frame(self, frame, **kwargs):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"input.tsv"
            frame.to_csv(path,sep="\t",index=False)
            return m.effective_n_medians(path,{"rs1","rs2"},{"1:3"},**kwargs)

    def test_binary_recomputes_before_rounding_and_selects_hm3(self):
        frame=pd.DataFrame(dict(SNP=["rs1","rs2","1:3","excluded"], f=[.2,.3,.4,.5],
            se_direct=[.11,.12,.13,.01],se_population=[.05,.06,.07,.001],
            n_direct=[-9]*4,n_population=[-9]*4))
        got=self.run_frame(frame,binary=True,phvar=2)
        for index,col in enumerate(["se_direct","se_population"]):
            expected=np.median(np.round(4/(2*frame.f[:3]*(1-frame.f[:3])*(frame[col][:3]/np.sqrt(2))**2)))
            self.assertEqual(got[index],expected)
        self.assertEqual(got[2:],(3,4))

    def test_population_covariance(self):
        frame=pd.DataFrame(dict(SNP=["rs1"],f=[.2],se_direct=[.1],se_paternal=[.2],
            se_maternal=[.3],rg_direct_paternal=[-.2],rg_direct_maternal=[.1],
            rg_paternal_maternal=[.4]))
        S=np.array([[.01,-.004,.003],[-.004,.04,.024],[.003,.024,.09]])
        a=np.array([1,.5,.5])
        self.assertEqual(self.run_frame(frame,binary=True)[1],round(4/(.32*(a@S@a))))

    def test_continuous_unchanged(self):
        frame=pd.DataFrame(dict(SNP=["rs1","rs2"],n_direct=[101,202],n_population=[301,402]))
        self.assertEqual(self.run_frame(frame), (151.5,351.5,2,2))

    def test_resume_rejects_uncorrected_and_scaled_binary(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"cache.tsv"
            fields=["phenotype","input_key","source_file","status","n_hm3_rows",
                    "median_effective_n_direct_hm3","median_effective_n_population_hm3","effective_n_method"]
            for method in ["","v2_binary_scaled_saved_median",m.BINARY_N_METHOD]:
                with path.open("w") as f:
                    w=csv.DictWriter(f,fieldnames=fields,delimiter="\t");w.writeheader()
                    w.writerow(dict(zip(fields,["asthma","eb","input","ok",1,100,200,method])))
                self.assertEqual(bool(m.completed_rows(path)),method==m.BINARY_N_METHOD)

if __name__=="__main__":
    unittest.main()
