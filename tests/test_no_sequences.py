"""Tests for graceful handling of inputs with no (or too few) sequences."""

import datetime as dt
import logging
import signal
import sys
from contextlib import contextmanager

import pandas as pd
import pytest

from covid_linelist import linelist_utilities as llu
from covid_linelist import run_linelist as rl
from covid_linelist.lineage_collapser import LineageCollapser

END_DATE = dt.date(2026, 3, 30)  # a Monday


# --- helpers / fixtures -------------------------------------------------------


@contextmanager
def time_limit(seconds: int):
    """Fail the test instead of hanging CI if code loops forever. Unix only."""

    def handler(signum, frame):
        raise TimeoutError(f"Timed out after {seconds}s - possible infinite loop")
    
    old = signal.signal(signal.SIGALRM, handler)
    signal.alarm(seconds)
    try:
        yield
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, old)


def write_input_csv(path, dates, lineages):
    """Write a minimal pangolin-style input csv (collection_date as YYYYMMDD)."""
    pd.DataFrame(
        {
            "sample_id": [f"S{i}" for i in range(len(dates))],
            "collection_date": dates,
            "lineage": lineages,
        }
    ).to_csv(path, index=False)
    return path


@pytest.fixture
def run_main(monkeypatch, tmp_path):
    """Run run_linelist.main() with the given input file, offline"""
    # Avoid a network call to the pango alias json
    monkeypatch.setattr(llu, "get_pango_aliases", lambda do_filter=True: {})
    out_dir = tmp_path / "out"
    out_dir.mkdir()

    def _run(input_file):
        monkeypatch.setattr(
            sys,
            "argv",
            ["run_linelist", "-i", str(input_file), "-o", str(out_dir), "-r", str(END_DATE)]
        )
        return rl.main(), out_dir

    yield _run
    # main() attaches a FileHandler to the root logger on every call; remove them
    root = logging.getLogger()
    for handler in root.handlers[:]:
        if isinstance(handler, logging.FileHandler):
            root.removeHandler(handler)
            handler.close()


def output_csvs(out_dir):
    return sorted(p.name for p in out_dir.rglob("*.csv"))


# --- unit tests ---------------------------------------------------------------


def test_check_not_empty_raises_on_empty():
    with pytest.raises(llu.NoSequencesError, match="after filtering"):
        llu.check_not_empty(pd.DataFrame(), "filtering")


def test_check_not_empty_returns_df_when_not_empty():
    df = pd.DataFrame({"lineage":["JN.1"]})
    assert llu.check_not_empty(df, "filtering") is df


def test_read_lineage_reports_csv_zero_byte_file(tmp_path):
    empty_file = tmp_path / "empty.csv"
    empty_file.touch()
    with pytest.raises(llu.NoSequencesError, match="is empty"):
        llu.read_lineage_reports_csv(empty_file)
        

def test_read_lineage_reports_csv_header_only(tmp_path):
    f = write_input_csv(tmp_path / "header_only.csv", [], [])
    assert llu.read_lineage_reports_csv(f).empty


def test_add_reporting_period_column_empty_df():
    """Previously raised MergeError (datetime64[s] vs datetime64[us])."""
    df = pd.DataFrame({"collection_date": pd.Series([], dtype=str), "lineage": []})
    df = llu.check_and_update_collection_dates(df, END_DATE, fill_blanks=True)
    result = llu.add_reporting_period_column(
        df, end_date=END_DATE, previous_weeks_to_include=52, period_size=14
    )
    assert result.empty
    assert "reporting_period" in result.columns


def test_lineage_collapser_empty_df():
    """Previously raised TypeError: 'float' object cannot be interpreted as an integer."""
    empty = pd.DataFrame({"lineage": pd.Series([], dtype=str), "seq_count": []})
    lc = LineageCollapser(
        dataframe=empty,
        lineages_col="lineage",
        totals_col="seq_count",
        pango_aliases={},
        min_level=1,
    )
    result = lc.collapse_based_on_threshold(threshold=10)
    assert result.empty
    assert "collapsed_alias" in result.columns


def _counts_df(lineages, counts, period="2026-03-16"):
    df = pd.DataFrame(
        {
            "reporting_period": pd.to_datetime([period] * len(lineages)),
            "lineage": lineages,
            "seq_count": counts,
        }
    )
    return llu.add_percentages_column(df)


def test_get_lineages_to_protect_no_recent_sequences():
    counts = _counts_df([], [])
    with time_limit(10):
        result = llu.get_lineages_to_protect(
            counts_by_period_df=counts,
            periods_to_protect=pd.to_datetime(["2026-03-16"]),
            percent_threshold=5,
            max_lineages=8,
            min_lineages=1,
            pango_dict={},
            lineage_collapse_limits=[],
        )
    assert result == []


def test_get_lineages_to_protect_only_unassigned(caplog):
    """Previous an infinite loop: Unassigned bumps minlineages to 2 but only
    one group can ever exist."""
    counts = _counts_df(["Unassigned"], [7])
    with time_limit(10), caplog.at_level(logging.WARNING):
        result = llu.get_lineages_to_protect(
            counts_by_period_df=counts,
            periods_to_protect=pd.to_datetime(["2026-03-16"]),
            percent_threshold=5,
            max_lineages=8,
            min_lineages=1,
            pango_dict={},
            lineage_collapse_limits=[],
        )
    assert result == ["Unassigned"]
    assert "Could not reach minimum" in caplog.text


# --- end-to-end tests of main() ----------------------------------------------


def test_main_zero_byte_input(run_main, tmp_path, capsys):
    f = tmp_path / "in.csv"
    f.touch()
    exitcode, out_dir = run_main(f)
    assert exitcode == 0
    assert "No sequences to process" in capsys.readouterr().err
    assert output_csvs(out_dir) == []


def test_main_header_only_input(run_main, tmp_path, capsys):
    exitcode, out_dir = run_main(write_input_csv(tmp_path / "in.csv", [], []))
    assert exitcode == 0
    assert "No sequences to process" in capsys.readouterr().err
    assert output_csvs(out_dir) == []


def test_main_all_sequences_outside_window(run_main, tmp_path, capsys):
    f = write_input_csv(tmp_path / "in.csv", ["20240101"] * 3, ["JN.1"] * 3)
    exitcode, out_dir = run_main(f)
    assert exitcode == 0
    assert "No sequences in the 52 weeks" in capsys.readouterr().err
    assert output_csvs(out_dir) == []


@pytest.mark.parametrize(
    ("dates", "lineages"),
    [
        pytest.param(["20260105", "20260105", "20260119"], ["JN.1", "KP.2", "JN.1"], id="no_recent"),
        pytest.param(["20260316"] * 4, ["Unassigned"] * 4, id="all_unassigned"),
        pytest.param(["20260330"], ["JN.1"], id="current_period_only")
    ],   
)
def test_main_sparse_inputs_still_produce_line_list(run_main, tmp_path, dates, lineages):
    f = write_input_csv(tmp_path / "in.csv", dates, lineages)
    with time_limit(60):
        exitcode, out_dir = run_main(f)
    assert not exitcode # None or 0
    assert len(output_csvs(out_dir)) == 2