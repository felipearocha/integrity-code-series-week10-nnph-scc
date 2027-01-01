"""The measured rows match Sun, Zhou & Kang (2021), the growth law reproduces the
statistics that article reports for it on those rows, and the script runs."""
import pytest

from validation import measured_comparison as mc


def test_rows_match_the_paper():
    rows = mc.load()
    assert len(rows) == 39
    assert len({r["crack_id"] for r in rows}) == 21
    # Table 7: sum of the 39 rates, and its smallest and largest.
    rates = [r["rate_1e-8_mm_s"] for r in rows]
    assert abs(sum(rates) - 81.0) < 1e-9
    assert (min(rates), max(rates)) == (0.5, 6.2)
    # Tables 2 and 3: the five (smax/SY, R) conditions the rates come from.
    assert {(r["smax_over_sy"], r["R"]) for r in rows} == {
        (0.67, 0.53), (0.67, 0.80), (0.75, 0.63), (0.80, 0.55), (0.80, 0.60)}
    # Table 1, crack 1-9-2, and Table 7, row 15.
    r = rows[14]
    assert (r["crack_id"], r["period"], r["a0_mm"], r["af_mm"], r["length_mm"],
            r["rate_1e-8_mm_s"]) == ("1-9-2", "V", 2.73, 5.93, 37, 2.3)


def test_reproduces_the_article_statistics():
    """Table 5 (ZX-HEDE): observed/predicted mean 1.06, COV 61.2 %. Table 6: the
    mean for six other values of D, Omega and c0. The means are reproduced to the
    printed digits. The COV is independent of every constant below f_crit and
    depends on K_max per row, which the article averages over depths it does not
    publish, so it is held to 3 points."""
    z = mc.compare()["z"]
    assert z["mean"] == pytest.approx(1.06, abs=0.01)
    assert z["cov"] == pytest.approx(0.612, abs=0.03)
    for law, mean in ((dict(D=2.7e-11), 1.46), (dict(D=2.0e-10), 1.20),
                      (dict(omega=3.818e-30), 0.29), (dict(omega=4.317e-30), 0.23),
                      (dict(c0=2.0e-6), 0.74), (dict(c0=5.0e-4), 0.25)):
        assert mc.compare(**law)["z"]["mean"] == pytest.approx(mean, abs=0.01), law


def test_script_runs(tmp_path, capsys):
    mc.main(str(tmp_path / "f.png"))
    assert (tmp_path / "f.png").stat().st_size > 0
    assert "39 rates" in capsys.readouterr().out
