import pandas as pd
import pytest
from scipy.stats import hypergeom

from stressnet.enrichment import GODag, go_enrichment

OBO = """format-version: 1.2

[Term]
id: GO:0008150
name: biological_process
namespace: biological_process

[Term]
id: GO:0000001
name: parent
namespace: biological_process
is_a: GO:0008150 ! biological_process

[Term]
id: GO:0000002
name: child
namespace: biological_process
is_a: GO:0000001 ! parent

[Term]
id: GO:0000003
name: part
namespace: biological_process
relationship: part_of GO:0000001 ! parent

[Term]
id: GO:0000009
name: old
namespace: biological_process
is_obsolete: true
"""


@pytest.fixture
def dag(tmp_path):
    p = tmp_path / "t.obo"
    p.write_text(OBO)
    return GODag.from_obo(p)


def test_dag(dag):
    assert "GO:0000009" not in dag.terms
    assert dag.ancestors("GO:0000002") == {"GO:0000002", "GO:0000001", "GO:0008150"}
    assert "GO:0000001" in dag.ancestors("GO:0000003")


def test_enrichment_and_background(dag):
    bg = [f"g{i}" for i in range(100)]
    ann = pd.DataFrame({"orf": [f"g{i}" for i in range(10)] + [f"g{i}" for i in range(10, 20)],
                        "go_id": ["GO:0000002"] * 10 + ["GO:0000003"] * 10, "aspect": "P"})
    study = [f"g{i}" for i in range(8)] + ["g50", "g51"]
    res = go_enrichment(study, bg, ann, dag, min_size=1).set_index("go_id")
    assert res.loc["GO:0000002", "n_hits"] == 8
    assert res.loc["GO:0000002", "p_value"] == pytest.approx(hypergeom.sf(7, 100, 10, 10))
    assert res.loc["GO:0000001", "term_size"] == 20       # propagated child + part_of
    assert "GO:0008150" not in res.index                  # root removed
    assert (res["q_value"] >= res["p_value"]).all()
    # a smaller background changes the test; study genes outside it are ignored
    res2 = go_enrichment(study, bg[:30], ann, dag, min_size=1).set_index("go_id")
    assert res2.loc["GO:0000002", "n_background"] == 30
    assert res2.loc["GO:0000002", "n_study"] == 8
    # size filter
    assert go_enrichment(study, bg, ann, dag, min_size=15).shape[0] == 1
