"""Speed and direction of the contraction wave (corrected in 1.0.0a3, R script v0.7.6)."""

import numpy as np
import pandas as pd
import pytest

from synthetic import heart_movie
from tdtk_analyzer.kymograph import KymographSettings, _direction_table, correct_directions
from tdtk_analyzer.transients import TraceResult, _directions


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("pixel", [0.52, 1.3])
def test_speed_and_direction_of_a_known_wave(reverse, pixel):
    movie = heart_movie(T=1000, seed=1, speed=1000.0, reverse=reverse).astype(np.uint16)     # px/s
    t = _direction_table(movie, np.array([60, 105]), 0.005, pixel, KymographSettings())
    speed = t.loc[np.isfinite(t["speed"]), "speed"]
    # reverse = towards smaller X = towards the head = anterograde (1, positive speed)
    assert (t["direction"].dropna() == (1 if reverse else 0)).mean() > 0.95
    assert speed.mean() == pytest.approx((1 if reverse else -1) * 1000.0 * pixel, rel=0.15)


OLD = pd.DataFrame({"42": [34, 50, 60, 70, 80.0], "632": [41, 50, 60, 70, np.nan],
                    "delta": [-7, 0, 0, 0, np.nan], "direction": [0, 0, 1, 0, np.nan],
                    "slope": [1.2, -3.0, 3.0, -3.0, 1.0], "speed": [-24921.1, -np.inf, np.inf, np.inf, np.nan],
                    "rsq": [0.75, 0.6, 0.6, 0.1, 0.5]})        # as written by R up to v0.7.5


def test_old_tables_are_corrected():
    new = correct_directions(OLD, 0.00349766667683919, 0.52)
    assert new["speed"][0] == pytest.approx(-(632 - 42) * 0.52 / (7 * 0.00349766667683919))
    assert new["direction"].tolist()[:3] == [0, 1, 0]
    assert new["direction"][3:].isna().all()                   # no delay and no clear slope: unknown
    pd.testing.assert_frame_equal(correct_directions(new, 0.00349766667683919, 0.52), new)


def test_step3_corrects_old_tables(tmp_path):
    f = tmp_path / "MAYO0001_1_1wf_a.cxd_directionmarks.csv"
    OLD.to_csv(f, index=False, na_rep="NA")
    (tmp_path / "MAYO0001_1_1wf_a._new_meta_data.csv").write_text(
        '"value","L1"\n"0.00349766667683919","time_interval"\n"0.52","resolution"\n')
    res = TraceResult(csv="x")
    _directions(str(f), res)
    assert res.speed_retrograde == pytest.approx(-12530.75, abs=0.1)
    assert res.anterior_beat_percent == pytest.approx(1 / 3)   # unknown beats do not count
