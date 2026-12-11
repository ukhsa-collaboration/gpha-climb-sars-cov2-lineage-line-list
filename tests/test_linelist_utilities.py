import json
from datetime import date
from pathlib import Path

import pandas as pd
import pytest
import requests

from covid_linelist import linelist_utilities as ull

TEST_DATA_PATH = Path(Path(__file__).resolve().parent / "test_data")

END_DATE = date(2026, 3, 30)


@pytest.fixture
def test_lineage_df():
    lineage_df = pd.read_csv(
        Path(TEST_DATA_PATH / "test_data.csv"),
        parse_dates=["collection_date", "expected_period"],
        dayfirst=True,
    )
    lineage_df["collection_date"] = pd.to_datetime(
        lineage_df["collection_date"].dt.strftime("%Y%m%d")
    )
    return lineage_df


@pytest.fixture
def counts_df_one():
    counts_df = pd.read_csv("tests/test_data/totals_df.csv")
    return counts_df


@pytest.fixture
def expected_list_one():
    lineage_list = ["RE.1.1", "XBB.1.5", "XDV.1"]
    return lineage_list


@pytest.fixture
def counts_df_two():
    counts_df = pd.read_csv("tests/test_data/totals_df_v2.csv")
    return counts_df


@pytest.fixture
def expected_list_two():
    lineage_list = ["RE.1.1", "RF.1", "RT.1", "XBB.1", "XDV.1", "XFN"]
    return lineage_list


@pytest.fixture
def pango_dict():
    pango_url = "https://raw.githubusercontent.com/cov-lineages/pango-designation/master/pango_designation/alias_key.json"
    do_filter = True
    with requests.get(pango_url) as url:
        pango_aliases_dict = json.loads(url.text)
        if do_filter:
            pango_aliases_dict = dict(
                [
                    t
                    for t in pango_aliases_dict.items()
                    if not t[0].startswith("X") and t[0] not in ["A", "B"]
                ]
            )
            return pango_aliases_dict
        else:
            return pango_aliases_dict


def test_add_reporting_period_column(test_lineage_df):
    """
    This function adds a new column that rounds the collection date to the start date of whatever reporting period is
    defined. The reporting period size is given in days, and the reporting period start dates are given that many days
    apart. So with a period size of 7 days and an end range date of Monday 30th March, the reporting dates would be
    30th, 23rd, 16th, 9th in March, and so on, for as many weeks is defined by 'previous_weeks_to_include'.
    """
    ## test data has samples collected from 02/12/2025 - 31/03/2026, a range of <20 weeks
    ## Get Monday of current week as end of range for any time periods calculated.
    actual = ull.add_reporting_period_column(
        lineage_df=test_lineage_df,
        end_date=END_DATE,
        previous_weeks_to_include=20,
        period_size=7,  # days
    )
    # Print an example to explain the test before assertion
    eg_date = "2026-03-31"
    eg = (
        actual.loc[actual["collection_date"] == eg_date, "reporting_period"]
        .dt.strftime("%Y-%m-%d")
        .values[0]
    )
    print(
        f"Test add_reporting_period_column - expect sample with collection date {eg_date} to get reporting "
        f"period 2026-03-30, got {eg}"
    )

    assert actual["reporting_period"].equals(actual["expected_period"]), (
        f'Expected the column "reporting_period" created by the function to match "expected_period" in the test data,'
        f"but these rows do not match:\n{actual.loc[~actual['expected_period'] == actual['reporting_period']]}"
    )


def test_filter_lineage_df_to_date_cutoff(test_lineage_df):
    """
    This functions filters the lineage df based on date range which is between a specified filter_end_date and the
    number of previous_weeks_to_include. Date must not be str, must be datetime object
    Noting that the function rolls the date back to the Monday of the week, then goes back the provided number of weeks.
    """
    # The date 10 weeks ago is the 19th Jan 2026, there are 12 samples with a collection date later than that.
    filtered_lineage_df = ull.filter_lineage_df_to_date_cutoff(
        lineage_df=test_lineage_df, filter_end_date=END_DATE, previous_weeks_to_include=10
    )
    assert (len_df := len(filtered_lineage_df)) == 12, (
        f"Expected 12 samples after filtering, got {len_df}"
    )

    # The function rolls back to Monday before finding the date to filter to the provided number of weeks previous. When
    # providing a non-Monday date in the same week, should get the same return

    filtered_lineage_df_2 = ull.filter_lineage_df_to_date_cutoff(
        lineage_df=test_lineage_df, filter_end_date=date(2026, 4, 1), previous_weeks_to_include=10
    )
    assert filtered_lineage_df.equals(filtered_lineage_df_2), (
        "Expected these dataframes to match - check that the function rolls back to Monday before filtering."
    )


def test_lineage_counts_per_period(test_lineage_df):
    """Get the counts of lineages in a reporting period"""
    test_lineage_df = test_lineage_df.rename(columns={"expected_period": "reporting_period"})

    counts = ull.get_lineage_counts_per_period(test_lineage_df)

    assert counts.iloc[12]["seq_count"] == 3
    assert counts.iloc[10]["seq_count"] == 2

    print(
        "Expected 2 counts of XFG.1.1.1 in period 2026-03-16 (row 10) and 3 counts of XFG.1.1 in "
        "period 2026-03-23 (row 12). "
        f"\ngot:\n{counts}"
    )


def test_add_percentages_column():
    counts_by_period = pd.DataFrame(
        data=[
            ["2026-03-23", "KP.2.3", 1, 10.0],
            ["2026-03-23", "XFG.1.1", 3, 30.0],
            ["2026-03-23", "XFG.1.1.1", 5, 50.0],
            ["2026-03-23", "KP.2", 1, 10.0],
            ["2026-02-09", "KP.2.3", 1, 20.0],
            [
                "2026-02-09",
                "XFG.1.1",
                1,
                20.0,
            ],
            ["2026-02-09", "XFG.1.1.1", 3, 60.0],
        ],
        columns=["reporting_period", "lineage", "seq_count", "expected_pct"],
    )

    df = ull.add_percentages_column(counts_by_period)
    assert pd.Series.equals(df["pct_of_reporting_period"], df["expected_pct"])


@pytest.mark.parametrize(
    "counts_df, pango_aliases, expected_list",
    [
        ("counts_df_one", "pango_dict", "expected_list_one"),
        ("counts_df_two", "pango_dict", "expected_list_two"),
    ],
)
def test_get_top_lineages_in_full_window(counts_df, pango_aliases, expected_list, request):
    counts_df = request.getfixturevalue(counts_df)
    pango_aliases = request.getfixturevalue(pango_aliases)
    expected_list = request.getfixturevalue(expected_list)

    already_protected = ["BA.3.2", "BA.3.2.2", "RE.1.1.2", "LF.1", "XFG.1"]
    collapse_limit = ["BA.2.86", "BA.2", "BA.3", "JN.1"]
    lineage_list = ull.get_top_lineages_in_full_window(
        counts_df, already_protected, collapse_limit, pango_aliases, 6
    )
    print(lineage_list)

    assert lineage_list == expected_list


@pytest.mark.parametrize(
    "counts_df, expected_list",
    [("counts_df_one", "expected_list_one"), ("counts_df_two", "expected_list_two")],
)
def test_get_top_lineages_in_full_window_manual_protect(
    counts_df, expected_list, pango_dict, request
):
    """
    collapse limit lineages and manual protected lineages are two lists in the config added
    together. Can use the same test as above.
    """
    counts_df = request.getfixturevalue(counts_df)
    expected_list = request.getfixturevalue(expected_list)

    already_protected = ["BA.3.2", "BA.3.2.2", "RE.1.1.2", "LF.1", "XFG.1"]
    collapse_limit = ["BA.2.86", "BA.2", "BA.3"]
    manual_protect = ["JN.1"]
    collapse_limit_list = collapse_limit + manual_protect
    lineage_list = ull.get_top_lineages_in_full_window(
        counts_df, already_protected, collapse_limit_list, pango_dict, 6
    )
    print(lineage_list)
    assert lineage_list == expected_list


# --- check_and_update_collection_dates ---------------------------------------


def test_check_and_update_collection_Dates_fills_blanks():
    """With fill_blanks=True, missing dates are replaced by the date provided"""
    df = pd.DataFrame({"collection_date": ["20260101", None]})

    result = ull.check_and_update_collection_dates(
        df, collection_date=date(2026, 3, 30), fill_blanks=True
    )

    assert result["collection_date"].tolist() == [
        pd.Timestamp("2026-01-01"),
        pd.Timestamp("2026-03-30"),
    ]


def test_check_and_update_collection_date_leaves_blanks():
    """With fill_blanks=False, missing dates stay missing"""
    df = pd.DataFrame({"collection_date": ["20260101", None]})

    result = ull.check_and_update_collection_dates(
        df, collection_date=date(2026, 3, 30), fill_blanks=False
    )

    assert result["collection_date"].isna().tolist() == [False, True]


def test_check_and_update_collection_dates_adds_missing_column():
    """If there is no collection_date column, one is created from the date provided."""
    df = pd.DataFrame({"lineage": ["XFG.1", "KP.2"]})

    result = ull.check_and_update_collection_dates(
        df, collection_date=date(2026, 3, 30), fill_blanks=False
    )

    assert (result["collection_date"] == pd.Timestamp("2026-03-30")).all()


# --- mask_less_prevalent_values ----------------------------------------------


@pytest.mark.parametrize("dtype", ["object", "category"])
@pytest.mark.parametrize("mask_value", ["Other", "MASKED"])
def test_mask_less_prevalent_values(dtype, mask_value):
    """Lineages not in the keep-list are replaced by mask_value; others are untouched."""
    df = pd.DataFrame({"collapsed_alias": ["XFG.1", "KP.2", "XFG.1", "JN.1"]}).astype(dtype)

    result = ull.mask_less_prevalent_values(
        df, {"collapsed_alias": ["XFG.1", "JN.1"]}, mask_value=mask_value
    )

    assert result["collapsed_alias"].tolist() == ["XFG.1", mask_value, "XFG.1", "JN.1"]
    # the input must not be modified
    assert df["collapsed_alias"].tolist() == ["XFG.1", "KP.2", "XFG.1", "JN.1"]


def test_mask_less_prevalent_values_missing_column_exits():
    df = pd.DataFrame({"lineage": ["XFG.1"]})

    with pytest.raises(SystemExit):
        ull.mask_less_prevalent_values(df, {"collapsed_alias": ["XFG.1"]})


# --- add_lineage_group_to_metadata -------------------------------------------


def test_add_lineage_group_to_metadata_assigns_groups():
    """Each sample gets the group of its lineage, even if the lineage appears in several periods."""
    samples = pd.DataFrame(
        {"sample_id": ["s1", "s2", "s3"], "lineage": ["XFG.1.1", "KP.2.3", "XFG.1.1"]}
    )
    counts = pd.DataFrame(
        {
            "reporting_period": ["2026-03-16", "2026-03-30", "2026-03-30"],
            "lineage": ["XFG.1.1", "XFG.1.1", "KP.2.3"],
            "collapsed_alias": ["XFG.1", "XFG.1", "Other"],
        }
    )

    result = ull.add_lineage_group_to_metadata(samples, counts)

    assert dict(zip(result["sample_id"], result["lineage_group"], strict=True)) == {
        "s1": "XFG.1",
        "s2": "Other",
        "s3": "XFG.1",
    }


# TODO: inner join for this function is implicit.
# Which means, if lineages present in the sample metadata column are not present in
# the counts_df column those samples will be dropped. It is unclear if the dataframes
# are made from the same set of lineages, if so there should never be a difference,
# which is fine. But make join method explicit.

# def test_add_lineage_group_to_metadata_keeps_every_sample():
#     """A sample whose lineage isn't in counts_df (e.g. blank lineage) must not be dropped."""
#     samples = pd.DataFrame({"sample_id": ["s1", "s2"], "lineage": ["XFG.1.1", None]})
#     counts = pd.DataFrame({"lineage": ["XFG.1.1"], "collapsed_alias": ["XFG.1"]})

#     result = ull.add_lineage_group_to_metadata(samples, counts)

#     assert result["sample_id"].tolist() == ["s1", "s2"]
#     assert pd.isna(result.loc[result["sample_id"] == "s2", "lineage_group"]).all()


# --- recent and full reporting windows ----------------------------------------
# Fortnightly periods ending on END_DATE (Monday 2026-03-30), as the pipeline builds them
# with period_size=14. The recent window is 6 weeks, as in linelist_parameters.yaml.
#
#   period start   2026-01-19  02-02  02-16  03-02  03-16  03-30 (= END_DATE)
#   6 weeks before END_DATE is 2026-02-16

RECENT_WEEKS = 6


@pytest.fixture
def fortnightly_counts():
    """Two lineages in each of six fortnightly periods. XFG.1 counts are 1-6, KP.2 counts are 10."""
    periods = pd.date_range(end=END_DATE, periods=6, freq="14D")
    counts = pd.DataFrame(
        {
            "reporting_period": list(periods) * 2,
            "lineage": ["XFG.1"] * 6 + ["KP.2"] * 6,
            "seq_count": [1, 2, 3, 4, 5, 6] + [10] * 6,
        }
    )
    return ull.add_percentages_column(counts)


def test_get_periods_to_protect(fortnightly_counts):
    """Returns each period starting in the 6 weeks before END_DATE, once, as datetimes."""
    periods = ull.get_periods_to_protect(
        fortnightly_counts["reporting_period"], end_date=END_DATE, timeframe_length=RECENT_WEEKS
    )

    # 2026-02-16 is exactly 6 weeks back, so it is included (>=).
    # The period starting on END_DATE itself is excluded (<): it is the current, incomplete period.
    assert list(periods) == [
        pd.Timestamp("2026-02-16"),
        pd.Timestamp("2026-03-02"),
        pd.Timestamp("2026-03-16"),
    ]


def test_get_lineages_above_threshold():
    """Returns lineages at or above the % threshold, in the requested period only."""
    counts = pd.DataFrame(
        {
            "reporting_period": pd.to_datetime(["2026-03-16"] * 3 + ["2026-03-02"]),
            "collapsed_alias": ["XFG.1", "KP.2", "JN.1", "BA.3.2"],
            "pct_of_reporting_period": [5.0, 4.9, 90.1, 50.0],
        }
    )

    result = ull.get_lineages_above_threshold(
        counts,
        period_to_protect=pd.Timestamp("2026-03-16"),
        percent_threshold=5,
        lineage_column="collapsed_alias",
    )

    # XFG.1 is exactly 5% so is included; KP.2 is just under; BA.3.2 is in another period.
    assert sorted(result) == ["JN.1", "XFG.1"]


def test_get_lineage_counts_for_full_window(fortnightly_counts):
    """Totals each lineage across the periods before the excluded weeks; drops other columns."""
    # 7 weeks before END_DATE is 2026-02-09, so no period starts on the boundary:
    # periods 01-19 and 02-02 are counted.
    totals = ull.get_lineage_counts_for_full_window(
        fortnightly_counts, end_date=END_DATE, weeks_to_exclude=7
    )

    expected = pd.DataFrame({"lineage": ["KP.2", "XFG.1"], "seq_count": [20, 3]})
    pd.testing.assert_frame_equal(totals, expected)


# @pytest.mark.xfail(
#     strict=True,
#     raises=AssertionError,
#     reason="Known issue: the period starting exactly 6 weeks back is in both windows",
# )
def test_get_lineage_counts_for_full_window_excludes_recent_window(fortnightly_counts):
    """Periods in the recent window (from 2026-02-16) must not be counted in the full window."""
    totals = ull.get_lineage_counts_for_full_window(
        fortnightly_counts, end_date=END_DATE, weeks_to_exclude=RECENT_WEEKS
    )

    # Only 01-19 and 02-02 should be counted. Currently 02-16 is counted as well (6 and 30).
    expected = pd.DataFrame({"lineage": ["KP.2", "XFG.1"], "seq_count": [20, 3]})
    pd.testing.assert_frame_equal(totals, expected)


# --- get_lineages_to_protect --------------------------------------------------
# One recent period, 5% prevalence threshold (as in linelist_parameters.yaml).
# Counts add up to 100 so counts and percentages are the same numbers.
# A small alias dict keeps these tests fast and shows exactly which aliases matter:
# KP.3 -> B.1.1.529.2.86.1.1.11.1.3, so it collapses through JN.1 and BA.2.86 towards B.

RECENT_PERIOD = pd.Timestamp("2026-03-16")
SMALL_ALIASES = {
    "BA": "B.1.1.529",
    "JN": "B.1.1.529.2.86.1",
    "KP": "B.1.1.529.2.86.1.1.11.1",
}


def make_period_counts(lineage_counts, period=RECENT_PERIOD):
    """Counts table for one reporting period from a {lineage: count} dict."""
    counts = pd.DataFrame(
        {
            "reporting_period": period,
            "lineage": list(lineage_counts),
            "seq_count": list(lineage_counts.values()),
        }
    )
    return ull.add_percentages_column(counts)


def protect(counts, min_lineages=1, max_lineages=8, collapse_limits=()):
    return ull.get_lineages_to_protect(
        counts_by_period_df=counts,
        periods_to_protect=[RECENT_PERIOD],
        percent_threshold=5,
        max_lineages=max_lineages,
        min_lineages=min_lineages,
        pango_dict=SMALL_ALIASES,
        lineage_collapse_limits=list(collapse_limits),
    )


def test_get_lineages_to_protect_within_limits_no_collapsing():
    """Between min and max lineages at >=5%: returned as they are, nothing collapsed."""
    counts = make_period_counts({"XFG.1": 50, "KP.3": 30, "JN.1.11": 17, "BA.3.2": 3})

    # BA.3.2 is under 5% so isn't protected
    assert sorted(protect(counts)) == ["JN.1.11", "KP.3", "XFG.1"]


def test_get_lineages_to_protect_ignores_other_periods():
    """Only the periods to protect are considered."""
    counts = pd.concat(
        [
            make_period_counts({"XFG.1": 100}),
            make_period_counts({"KP.3": 100}, period=pd.Timestamp("2026-01-05")),
        ]
    )

    assert protect(counts) == ["XFG.1"]


def test_get_lineages_to_protect_collapses_up_to_min():
    """Too few lineages at >=5%: siblings are collapsed into their parent until min is reached."""
    # Ten XFG.1 sub-lineages at 4% each; only KP.3 is over 5% to start with.
    counts = make_period_counts({"KP.3": 60, **{f"XFG.1.{i}": 4 for i in range(1, 11)}})

    # Collapsed together, XFG.1 is 40%.
    assert sorted(protect(counts, min_lineages=2)) == ["KP.3", "XFG.1"]


def test_get_lineages_to_protect_collapses_down_to_max():
    """Too many lineages at >=5%: they are collapsed into their parents until max is reached."""
    counts = make_period_counts({"XFG.1.1": 25, "XFG.1.2": 25, "KP.3.1": 25, "KP.3.2": 25})

    assert sorted(protect(counts, max_lineages=2)) == ["KP.3", "XFG.1"]


def test_get_lineages_to_protect_unassigned_not_counted():
    """Unassigned doesn't use up one of the max lineages."""
    counts = make_period_counts({"Unassigned": 30, "XFG.1": 35, "KP.3": 35})

    # 3 lineages with max 2 would normally force collapsing, but Unassigned adds 1 to the max.
    assert sorted(protect(counts, max_lineages=2)) == ["KP.3", "Unassigned", "XFG.1"]


@pytest.mark.parametrize(
    "counts, limits",
    [
        # min can't be reached: there's only one lineage
        pytest.param(make_period_counts({"XFG.1": 10}), {"min_lineages": 2}, id="min-unreachable"),
        # no samples in the recent window at all
        pytest.param(make_period_counts({}), {"min_lineages": 1}, id="no-recent-data"),
        # max can't be reached: both lineages are collapse limits, so can't be merged
        pytest.param(
            make_period_counts({"BA.2.86": 50, "JN.1": 50}),
            {"max_lineages": 1, "collapse_limits": ["BA.2.86", "JN.1"]},
            id="max-unreachable",
        ),
    ],
)
def test_get_lineages_to_protect_stops_when_limits_unreachable(counts, limits, caplog):
    """If min/max can't be reached, it returns its best result and logs a warning, rather than
    looping forever (min/max unreachable) or crashing (no data)."""
    result = protect(counts, **limits)

    assert isinstance(result, list)
    assert "Could not reach between" in caplog.text
