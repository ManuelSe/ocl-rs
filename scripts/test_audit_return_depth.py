"""Independent geometry, stopping and accounting mutations."""

from collections import Counter
from copy import deepcopy
import unittest
from unittest.mock import patch

import audit_return_depth as audit
from test_return_depth import synthetic


class RecordedDepthTest(unittest.TestCase):
    def test_normals(self):
        u, axis = (-1,0,0), (0,0,1)
        for end, state in [((-1,0,0),0),((0,1,0),1),((0,-1,0),2)]:
            self.assertEqual(audit.angle(u,axis,end),state)
        for end in [(1,0,0),(0,0,1)]:
            with self.assertRaises(ValueError):
                audit.angle(u,axis,end)

    def test_raw_block(self):
        rows=[s for m in (2,3) for pair in audit.PAIRS for name in pair
              for s in synthetic(m,name)]
        groups=list(audit.block(iter(rows),17))
        self.assertEqual(len(groups),4)
        for _, _, (x,y) in groups:
            self.assertEqual(x,y)
            self.assertEqual(x,[0]*4+[9]*6)
        for wrong in [
            rows[:-1], rows[1:],
            [rows[0].replace(" 6 1 ", " 6 1.7e308 ", 1)]+rows[1:],
            rows[:7]+[rows[0].replace("2 1 17", "2 8 17")]+rows[8:],
            rows[:77]+[rows[77].replace("ClCCCC","CCCCCl")]+rows[78:],
        ]:
            with self.assertRaises(ValueError):
                list(audit.block(iter(wrong),17))

    def test_recount(self):
        d = audit.protocol
        bins = Counter()
        for m in (2,3):
            for g in (0,1):
                for s in range(1,11):
                    for side in (0,1):
                        bins[m,g,s,0 if s<=4 else 9,side]=d.N
        with patch.object(d,"SEEDS",(17,)),patch.object(d,"N",1),patch.object(
            d,"plan",return_value=1.0
        ):
            report=d.inspect(iter(s for m in (2,3) for pair in audit.PAIRS
                                  for name in pair for s in synthetic(m,name)))
        report.update(blocks=d.N,slots=d.N*80,frames=d.N*32,exhausted=d.N*48,
                      powerAtZero=d.plan())
        for cell in report["comparisons"]:
            cell["counts"]=[v*d.N for v in cell["counts"]]
        audit.check(report,bins,Counter())
        for key in ("blocks","slots","frames","exhausted","radius","margin","powerAtZero",
                    "equivalent","boundaryTies"):
            bad=deepcopy(report)
            bad[key]=None
            with self.assertRaises(ValueError):
                audit.check(bad,bins,Counter())
        for key in ("groups","comparisons"):
            bad=deepcopy(report)
            bad[key].reverse()
            with self.assertRaises(ValueError):
                audit.check(bad,bins,Counter())
        bad=deepcopy(report)
        bad["comparisons"][-1]["counts"][0]-=1
        with self.assertRaises(ValueError):
            audit.check(bad,bins,Counter())


if __name__=="__main__":
    unittest.main()
