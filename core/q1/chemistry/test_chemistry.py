"""No model input. Exercise the locked labels, distance control and synthetic edge cases."""
from __future__ import annotations
from itertools import product, permutations, chain
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import score_chemistry as sc


class ChemistryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.grid,cls.labels,cls.positive = sc.targets(sc.HERE/"tables")

    def test_distance_control(self):
        scores = sc.baseline(self.grid)
        t = sc.compute(self.grid,self.labels,self.positive,scores)
        for r in t["summary"]:
            expected = {"map":(0,4,44,50,9),"xy":(2,4,46,50,9),"agreed":(0,2,33,36,3)}[r["mapping"]]
            self.assertEqual(tuple(r[k] for k in
                ("within_wins","within_n","global_wins","global_n","conditional_n")),expected)
            self.assertEqual((r["within_difference"],r["auc_difference"]),(0.,0.))
        params = [r["global_auc"] for r in t["count_only"]]
        self.assertEqual((len(params),min(params),max(params)),(22,.70,.92))
        self.assertEqual([r["n"] for r in t["positive_summary"]],[22,21,22,21,12,11])

    def test_ties(self):
        z = {k:0. for k in product(sc.SITES,sc.DEPTHS)}
        t = sc.compute(self.grid,self.labels,self.positive,z)
        for r in t["summary"]:
            self.assertEqual((r["within_score"],r["global_auc"],r["conditional_fraction"]),(.5,.5,1))
            self.assertEqual(r["within_ties"],r["within_n"])
            self.assertEqual(r["global_ties"],r["global_n"])
        self.assertTrue(all(r["concordance"]==.5 for r in t["positive_pairs"]))

    def test_aggregation_and_permutation(self):
        z = {k:0. for k in product(sc.SITES,sc.DEPTHS)}
        for d in sc.DEPTHS:
            z["MP5",d] = 2.
            z["MP8",d] = 2.
        z["MP6",0.91] = 8.
        z["MP9",2.13] = 8.
        t = sc.compute(self.grid,self.labels,self.positive,z)
        a,b = [r for r in t["summary"] if r["mapping"]=="map"]
        self.assertEqual((a["within_score"],b["within_score"]),(.5,1.))
        self.assertEqual((a["conditional_ge"],b["conditional_ge"]),(6,1))
        for k in ("mean","max"):
            for m,n in (("map",9),("xy",9),("agreed",3)):
                q = [r for r in t["assignments"] if r["mapping"]==m and r["aggregation"]==k]
                self.assertEqual(len(set(r["detected"] for r in q)),n)
                self.assertEqual(sum(r["observed"] for r in q),1)

    def test_mapping_never_splits_a_profile(self):
        self.assertEqual(set(self.labels["map"]) - set(self.labels["agreed"]),sc.CONFLICT)
        self.assertEqual({s for s in sc.SITES if self.labels["map"][s]!=self.labels["xy"][s]},sc.CONFLICT)
        self.assertEqual(min(self.positive.values()),.78)
        self.assertTrue(all(c>.18 for c in self.positive.values()))
        for tag in sc.MAPPINGS:
            pairs = sc.positive_comparisons(sc.baseline(self.grid),self.positive,tag)
            involved = set()
            for r in pairs:
                self.assertGreater(r["higher_mg_L"],r["lower_mg_L"])
                self.assertNotIn("0.00",[r["depth_m"]])
                for pos in ("higher","lower"):
                    if r[pos+"_raw_id"]=="MP6":
                        involved.add(r[pos+"_mp"])
            self.assertEqual(involved,{"map":{"MP6"},"xy":{"MP4"},"agreed":set()}[tag])

    def test_conflict_ceiling(self):
        # Exercise all 3-level assignments plus every strict ranking of the 6 sites.
        # Three levels include the tied optimum, but do not cover the strict optimum.
        extrema = {"any":[0,0],"strict":[0,0]}
        for rank in chain(product(range(3),repeat=6),permutations(range(6))):
            v = {s:10.-int(s[2:]) if int(s[2:])<4 else -int(s[2:]) for s in sc.SITES}
            v.update(dict(zip(sc.SITES[3:9],rank)))
            q = [sc.overview(sc.compare(self.labels[m],v,self.grid)) for m in ("map","xy")]
            self.assertLessEqual(sum(r["within_credit"] for r in q),7)
            self.assertLessEqual(sum(r["global_wins"]+.5*r["global_ties"] for r in q),99)
            for k in extrema:
                if k=="strict" and len(set(rank))<6:
                    continue
                for j,metric in enumerate(("within_score","global_auc")):
                    extrema[k][j] = max(extrema[k][j],min(r[metric] for r in q))
        self.assertEqual(extrema["any"],[.875,.99])
        self.assertEqual(extrema["strict"],[.75,.98])

    def test_no_imputation_or_duplicates(self):
        header = "mp_id,depth_m,score\n"
        fields = [f"{s},{d},1\n" for s,d in product(sc.SITES,sc.DEPTHS)]
        self.assertEqual(len(sc.read_grid((header+"".join(reversed(fields))).encode())),120)
        incomplete = (header+"".join(fields[:-1]))
        for row in ("","MP1,0.91,2\n","MP15,3.05,nan\n","MP15,3.05,inf\n","MP15,0,2\n",
                    "MP15,-3.05,2\n","MP16,3.05,1\n","MP15,3.05,1,2\n","MP15,3.05\n"):
            with self.assertRaises(ValueError):
                sc.read_grid((incomplete+row).encode())

    def test_target_integrity(self):
        with TemporaryDirectory(dir=sc.HERE) as tmp:
            folder = Path(tmp)
            for name in ("chem_lock.json","tracer_rows.csv","chem_targets.csv"):
                (folder/name).write_bytes((sc.HERE/"tables"/name).read_bytes())
            sc.targets(folder)
            with (folder/"chem_targets.csv").open("ab") as f:
                f.write(b"changed")
            with self.assertRaises(ValueError):
                sc.targets(folder)


if __name__=="__main__":
    unittest.main(verbosity=2)
