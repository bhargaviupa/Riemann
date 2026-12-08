import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent.parent / "src"))
import claims_graph as g
def test_valid():  assert g.validate(g.load()) == []
def test_acyclic(): assert len(g.topo(g.load())) == len(g.load())

import timeline as t
def test_timeline_nodes_exist(): assert t.validate() == []
