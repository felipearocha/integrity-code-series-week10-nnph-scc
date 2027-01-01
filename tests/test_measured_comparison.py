"""The measured rows match Sun, Zhou & Kang (2021) and the comparison script runs.
Agreement between model and measurement is deliberately not asserted."""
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


def test_script_runs(tmp_path, capsys):
    mc.main(str(tmp_path / "f.png"))
    assert (tmp_path / "f.png").stat().st_size > 0
    assert "39 rates" in capsys.readouterr().out
