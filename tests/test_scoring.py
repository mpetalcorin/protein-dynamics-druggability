from src.demo import make_demo
from src.scoring import compute_score, candidate_regions

def test_score_bounds():
    d = compute_score(make_demo())
    assert d.druggability_score.between(0,1).all()

def test_regions():
    d = compute_score(make_demo())
    r = candidate_regions(d, .60)
    assert len(r) >= 1
    assert r.score.max() <= 1
