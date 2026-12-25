"""The rule of validation/max_hsps/README.md, on numbers worked out by hand."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation" / "max_hsps"))
from compare import judge  # noqa: E402

PMIN = {"nirK": 0.90, "norB": 0.90}


def test_rule():
    good = {"nirK": ((90, 10), (92, 10)), "norB": ((100, 0), (103, 1))}      # 200 calls: 1 more false (0.5%), 5 more right; nirK 92/102 = 0.902
    assert judge(good, (100, 150), (10, 12), PMIN) == []
    # 3 more false on 200 calls is over 1% (2); nirK goes from 0.90 to 90/103 = 0.874; 151 s and 12.1 GB are over their limits
    bad = {"nirK": ((90, 10), (90, 13)), "norB": ((100, 0), (99, 0))}
    assert [x[0] for x in judge(bad, (100, 151), (10, 12.1), PMIN)] == ["1", "2", "3", "4", "4"]
    assert judge({"nirK": ((900, 0), (901, 2))}, (1, 1), (1, 1), PMIN)[0].startswith("2: 2 more false calls, 1 more right")
