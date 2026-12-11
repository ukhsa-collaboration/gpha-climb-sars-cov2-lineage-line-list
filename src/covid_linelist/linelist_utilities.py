#!/usr/bin/env python3

"""
Module containing functions used in this repo
"""

# Imports - ordered (can use ruff to do this automatically)
import datetime as dt
import json
import logging
import os
import sys
from pathlib import Path

import pandas as pd
import requests
import yaml

from covid_linelist.lineage_collapser import LineageCollapser


# Functions
def read_config_file(config_file: Path) -> dict:
    """Reads config file containing parameters for linelist code.
    Arguments:
        config_file -- yaml file containing parameters
    Returns:
        dictionary of linelist parameters
    """
    with Path(config_file).open("r") as file:
        linelist_params = yaml.safe_load(file)
    return linelist_params


def read_lineage_reports_csv(input_file: os.path) -> pd.DataFrame:
    """Read input covid lineage designation file and return dataframe
    containing only required columns and records.
    Arguments:
        input_file -- Csv input file containing pangolin lineage designations
                      and sample information.
    Outputs:
        input_df -- Dataframe containing information required for linelist generation
    """
    # Specify columns to keep from input csv
    cols_to_keep = [
        "taxon",
        "sample_id",
        "central_sample_id",
        "molis_id",
        "collection_date",
        "lineage",
        "scorpio_call",
        "version",
        "pangolin_version",
        "scorpio_version",
        "qc_status",
        "Specimen_Number",
        "cdr_specimen_request_sk",
        "cdr_opie_id",
    ]
    with Path(input_file).open("r") as file:
        input_df = pd.read_csv(
            file,
            usecols=lambda x: x in cols_to_keep,
            dtype={"Specimen_Number": str, "cdr_specimen_request_sk": str, "cdr_opie_id": str},
        )
    return input_df


def check_and_update_collection_dates(
    lineage_df: pd.DataFrame, collection_date: str, fill_blanks: bool
) -> pd.DataFrame:
    """Check collection date column exists in input dataframe. If no date
    column present in the file, uses the date provided to generate the date
    column. Also optionally fills in any blank dates with today's date.
    Arguments:
        lineage_df -- Dataframe containing pangolin lineage designations
                      and sample information.
    Outputs:
        lineage_df -- Updated dataframe with checked and filled specimen date column
    """
    if "collection_date" not in lineage_df.columns:
        lineage_df["collection_date"] = collection_date
        logging.info(
            """No specimen date column in input dataframe. Adding
                     collection date of %s""",
            collection_date,
        )
    elif fill_blanks:
        lineage_df["collection_date"].fillna(collection_date)
        logging.info("Filling in blank values in specimen date column with %s", collection_date)

    lineage_df["collection_date"] = pd.to_datetime(lineage_df["collection_date"], format="%Y%m%d")

    return lineage_df


def filter_lineage_df_to_date_cutoff(
    lineage_df: pd.DataFrame, filter_end_date: str, previous_weeks_to_include: int
) -> pd.DataFrame:
    """Filter the lineage_df to the required date range.
    Arguments:
        lineage_df -- Dataframe containing pangolin lineage designations
                      and sample information.
        filter_end_date -- Date to calculate cut off range from.
        previous_weeks_to_include -- Number of weeks to include in the
                                     filtered dataframe. Rows with specimen
                                     dates above this will be filtered out.
    Outputs:
        filtered_df -- lineage_df filtered to date cut off specified
    """
    date_x_weeks_ago = (
        filter_end_date
        - dt.timedelta(days=filter_end_date.weekday(), weeks=previous_weeks_to_include)
    ).strftime("%Y-%m-%d")
    filtered_df = lineage_df[lineage_df["collection_date"] >= date_x_weeks_ago]
    removed_rows = len(lineage_df) - len(filtered_df)
    logging.info(
        """Dataframe filtered to include samples with collection date
                 later than %s. %d rows of data removed from the dataframe,
                 %d remaining.
                 """,
        date_x_weeks_ago,
        removed_rows,
        len(filtered_df),
    )
    return filtered_df


def add_reporting_period_column(
    lineage_df: pd.DataFrame, end_date: str, previous_weeks_to_include: int, period_size: int
) -> pd.DataFrame:
    """Add reporting_period column to the lineage dataframe. This replaces the previous
       week_begin column and makes it generic so period can be of varying lengths as required.
        Arguments:
        lineage_df -- Dataframe containing pangolin lineage designations
                      and sample information.
        end_date -- Date to calculate cut off range from.
        previous_weeks_to_include -- Number of weeks to include in the
                                     date range
        period_size -- Size of periods in days to split the date range into
    Outputs:
        filtered_df -- lineage_df with reporting_period column
    """
    # Get reporting periods as a series
    start_date = end_date - dt.timedelta(weeks=previous_weeks_to_include)
    date_range = pd.date_range(start=start_date, end=end_date, freq=f"{period_size}D").to_series(
        name="reporting_period"
    )
    date_range = date_range.astype("datetime64[us]")
    # Sort lineage_df so merge_asof works
    lineage_df.sort_values(by="collection_date", inplace=True)
    # Merge lineage_df with the reporting period series - this allocates a reporting period
    # by going backwards from the collection date until a reporting period start date is
    # encountered and adds this as a column 'reporting_period'.
    lineage_df = pd.merge_asof(
        lineage_df, date_range, left_on="collection_date", right_on="reporting_period"
    )
    return lineage_df


def get_lineage_counts_per_period(lineage_df: pd.DataFrame) -> pd.DataFrame:
    """Create a grouped dataframe containing counts per lineage per week
    Arguments:
        lineage_df -- Dataframe containing pangolin lineage designations
                      and sample information.
    Outputs:
        counts_by_period_df -- Dataframe containing lineage counts per week
    """
    counts_by_period_df = (
        lineage_df.groupby(["reporting_period", "lineage"])
        .size()
        .to_frame("seq_count")
        .reset_index()
    )
    return counts_by_period_df


def add_percentages_column(counts_by_period_df: pd.DataFrame) -> pd.DataFrame:
    """Add boolean column specifying if week falls in date range specified
    Arguments:
        counts_by_week_df -- Dataframe containing lineage counts per week
        timeframe_end -- Most recent date to include in timeframe
        timeframe_length -- Number of weeks to include in the timeframe range
    Outputs:
        counts_by_period_df -- Updated dataframe containing lineage counts per week
    """
    period_total = counts_by_period_df.groupby("reporting_period")["seq_count"].transform("sum")
    counts_by_period_df["pct_of_reporting_period"] = (
        counts_by_period_df["seq_count"] / period_total
    ).mul(100)
    return counts_by_period_df


def get_pango_aliases(do_filter: bool = True) -> dict:
    """
    Return dict of Pango lineage alias: full lineage name from COG-UK website.
    Arguments:
        do_filter -- Bool of whether to filter alias dict
    Outputs:
        pango_aliases_dict -- Dictionary of pango aliases
    """
    # TODO: take url to config?
    try:
        pango_url = "https://raw.githubusercontent.com/cov-lineages/pango-designation/master/pango_designation/alias_key.json"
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
    except Exception:
        logging.error("Could not generate alias dict from remote json file %s", pango_url)
        sys.exit(1)


def get_periods_to_protect(
    reporting_periods: pd.Series, end_date: dt.date, timeframe_length: int
) -> pd.DatetimeIndex:
    """Identify periods in the dataframe to protect based on timeframe.
    Arguments:
        counts_by_week_df -- Dataframe containing lineage counts per week
        timeframe_end -- Most recent date to include in timeframe
        timeframe_length -- Number of weeks to include in the timeframe range
    Outputs:
        periods_to_protect -- DatetimeIndex containing periods to protect
    """
    start_date = end_date - dt.timedelta(weeks=timeframe_length)
    reporting_periods = pd.to_datetime(
        reporting_periods[
            (reporting_periods >= pd.to_datetime(start_date))
            & (reporting_periods < pd.to_datetime(end_date))
        ].unique(),
        format="%Y-%m-%d",
    )
    return reporting_periods


def get_lineages_above_threshold(
    counts_by_period_df: pd.DataFrame,
    period_to_protect: int,
    percent_threshold: int,
    lineage_column: str,
) -> list[str]:
    """Check which lineages should be protected based on reaching a percent threshold in a given time period.
    Used by get_lineages_to_protect to re-check lineages reaching protection during collapsing process when trying to reach
    max or min number of lineages required.
    Arguments:
        counts_by_period_df -- Dataframe containing lineage counts per reporting period
        period_to_protect -- Date period to protect
        percent_threshold -- Percent prevalence threshold for lineage to be protected
        lineage_column -- Name of column with lineage info
    Returns:
        to_protect -- List of lineages to protect based on prevalence being above or equal to the percent threshold
    """
    # Check for lineages that qualify for protection
    to_protect = []
    period_df = counts_by_period_df[counts_by_period_df["reporting_period"] == period_to_protect]
    over_threshold_list = period_df[period_df["pct_of_reporting_period"] >= percent_threshold][
        lineage_column
    ].to_list()
    to_protect += over_threshold_list
    return to_protect


def collapse_and_recalculate_lineage_groups(
    threshold: int,
    percent_threshold: int,
    counts_by_period_df: pd.DataFrame,
    pango_dict: dict,
    periods_to_protect: list,
    lineage_collapse_limits: list[str],
):
    """Collapses a dataframe of lineage counts based on given threshold size
    and then calculates the number of lineage groups over the percent prevalence
    specified.
    Arguments:
        threshold - Minimum group size - lineage groups under this value will be
                    collapsed into their parent lineage
        percent_threshold - % of samples of a given lineage in a given period
                            needed to protect a lineage
        counts_by_period_df -- Dataframe containing per reporting period counts of lineages
        pango_dict -- Dict containing pango aliases from COG-UK
        periods_to_protect -- List of periods to apply collapsing to
        lineage_collapse_limits -- List of lineages that prevent collapsing all the way
                           back to root and instead limit to variants e.g. BA.3.
    Outputs:
        lineage_list -- List of lineages that meet threshold group size and percent
                        prevalence threshold and will be protected
    """
    collapsed_list = []
    lc = LineageCollapser(
        dataframe=counts_by_period_df,
        lineages_col="lineage",
        totals_col="seq_count",
        min_level=1,
        collapsed_col="collapsed_alias",
        pango_aliases=pango_dict,
        protect_lineages=lineage_collapse_limits,
    )
    lc.collapse_based_on_threshold(threshold=threshold)
    # Get collapsed counts and percentages in each reporting period with new threshold
    collapsed_period_df = pd.DataFrame(lc.collapsed)[
        ["reporting_period", "collapsed_alias", "seq_count"]
    ]
    collapsed_counts_df = (
        collapsed_period_df.groupby(["reporting_period", "collapsed_alias"])
        .sum(numeric_only=True)
        .reset_index()
    )
    collapsed_counts_df = add_percentages_column(collapsed_counts_df)
    # Recalculate % prevalences in each time period with new collapsed groups
    for period in periods_to_protect:
        collapsed_list += get_lineages_above_threshold(
            collapsed_counts_df, period, percent_threshold, "collapsed_alias"
        )
    lineage_list = list(set(collapsed_list))

    return lineage_list


def get_lineages_to_protect(
    counts_by_period_df: pd.DataFrame,
    periods_to_protect: int,
    percent_threshold: int,
    max_lineages: int,
    min_lineages: int,
    pango_dict: dict,
    lineage_collapse_limits: list[str],
) -> list[str]:
    """Identify lineages to protect from collapsing in recent reporting period
    based on prevalence.
    Arguments:
        counts_df -- Dataframe containing per week counts of lineages
        timeframe_length -- Timeframe to protect. Used to determine column name in_last_{x}_weeks
        percent_threshold - % of samples of a given lineage needed to protect a lineage
        max_lineages -- Maximum number of lineages to return in lineage list
        min_lineages - Minimum number of lineages to return in lineage list
        pango_dict -- Dict containing pango aliases from COG-UK
        lineage_collapse_limits -- List of lineages that prevent collapsing all the way
                           back to root and instead limit to variants e.g. BA.3.
    Outputs:
        lineage_list -- List of lineages that should be protected
    """
    lineage_list = []
    counts_by_period_df = counts_by_period_df[
        counts_by_period_df["reporting_period"].isin(periods_to_protect)
    ]
    # Get initial lineage list based on lineages above the % threshold in each time period before any collapsing
    for period in periods_to_protect:
        lineage_list += get_lineages_above_threshold(
            counts_by_period_df, period, percent_threshold, "lineage"
        )
    lineage_list = list(set(lineage_list))
    # If Unassigned in initial list, +1 to the max and min lineage values as don't want
    # to include Unassigned in lineage total.
    if "Unassigned" in lineage_list:
        logging.info("""Unassigned in recent reporting window lineage list, adding additional lineage to min
                     and max lineage number to account.""")
        max_lineages += 1
        min_lineages += 1
    # If less than the min number of lineages are over the % threshold, collapse until at least  the minimum
    # number of lineages reaches 5% prevalence:
    if len(lineage_list) < min_lineages:
        # Starting number for threshold is 1 - this will get incremented on first iteration of the while loop
        # so that in the first round of collapsing a lineage has to have at least two samples in it to not
        # be collapsed. The threshold will continue to be incremented by 1 until the min number of lineages is
        # reached.
        threshold = 1
        # Loop through this code, collapsing lineages to minimum threshold size of group and recalculating
        # % prevalence in each time period until the min number of lineages is reached
        while len(lineage_list) < min_lineages:
            # Increment threshold size of lineage group each iteration
            threshold += 1
            lineage_list = collapse_and_recalculate_lineage_groups(
                threshold,
                percent_threshold,
                counts_by_period_df,
                pango_dict,
                periods_to_protect,
                lineage_collapse_limits,
            )
    # If more than max_lineages >5%, collapse down until have max number
    elif len(lineage_list) > max_lineages:
        # Starting number for threshold is 1 - this will get incremented on first iteration of the while loop
        # so that in the first round of collapsing a lineage has to have at least two samples in it to not
        # be collapsed. The threshold will continue to be incremented by 1 until the max number of lineages is
        # reached.
        threshold = 1
        while len(lineage_list) > max_lineages:
            # Increment threshold size of lineage group each iteration
            threshold += 1
            lineage_list = collapse_and_recalculate_lineage_groups(
                threshold,
                percent_threshold,
                counts_by_period_df,
                pango_dict,
                periods_to_protect,
                lineage_collapse_limits,
            )
    # Return lineages if max_lineage number reached without any collapsing
    else:
        lineage_list = list(set(lineage_list))
    logging.info("%s lineages identified to protect: %s", len(lineage_list), lineage_list)
    return lineage_list


def get_lineage_counts_for_full_window(
    counts_by_period_df: pd.DataFrame, end_date: str, weeks_to_exclude: int
) -> pd.DataFrame:
    """Get total counts for lineages in the full reporting period
    Arguments:
        counts_by_period_df -- Dataframe containing counts by period
        end_date -- End date of reporting timeframe
        weeks_to_exclude -- Number of weeks to exclude from full reporting period. Corresponds
                            to the weeks used in recent reporting period calculations
    Returns:
        totals_df -- Dataframe with lineage totals for the full reporting period
    """
    # Filter out last x weeks
    date_x_weeks_ago = (end_date - dt.timedelta(weeks=weeks_to_exclude)).strftime("%Y-%m-%d")
    counts_by_period_df = counts_by_period_df[
        counts_by_period_df["reporting_period"] <= date_x_weeks_ago
    ]
    # Drop the percentage prevalence column
    counts_by_period_df = counts_by_period_df[["lineage", "seq_count"]]
    # Calculate lineage totals for full period
    totals_df = counts_by_period_df.groupby("lineage").sum(numeric_only=True).reset_index()
    return totals_df


def get_top_lineages_in_full_window(
    total_counts_df: pd.DataFrame,
    already_protected: list[str],
    lineage_collapse_limits: list[str],
    pango_aliases: dict,
    additional_lineages: int,
) -> list[str]:
    """Takes lineage counts for full reporting period and collapses lineages to minimum
    group size specified. If number of lineage groups is greater than total additional
    lineages requested, iterative rounds of collapsing occur until desired number of
    lineages is reached.
    Arguments:
        total_counts_df -- Dataframe of lineage counts for full reporting period
        already_protected -- List of lineages already protected due to prevalence
                             in recent reporting window
        lineage_collapse_limits -- List of lineages that prevent collapsing all the way
                           back to root and instead limit to variants e.g. BA.
        pango_alias -- Dict containing pango aliases
        additional_lineages -- Number of additional lineages to return
    Returns:
        to_protect_list -- List of lineages to protect based on prevalence
                           across full reporting period.
    """
    # Collapse lineages to starting threshold
    start_threshold = 10
    lc = LineageCollapser(
        dataframe=total_counts_df,
        lineages_col="lineage",
        totals_col="seq_count",
        min_level=1,
        collapsed_col="collapsed_alias",
        pango_aliases=pango_aliases,
        protect_lineages=already_protected + lineage_collapse_limits,
    )
    lc.collapse_based_on_threshold(threshold=start_threshold)
    # Subset columns from collapsed lineage dataframe
    collapsed_df = pd.DataFrame(lc.collapsed)[["collapsed_alias", "seq_count"]]
    # Get sample counts for collapsed groups
    collapsed_counts_df = (
        collapsed_df.groupby(["collapsed_alias"]).sum(numeric_only=True).reset_index()
    )
    # Get list of lineages meeting criteria: Not in 6 week protection list & sequence counts > 10
    lineage_list = collapsed_counts_df[
        (~collapsed_counts_df["collapsed_alias"].isin(already_protected))
        & (collapsed_counts_df["seq_count"] >= start_threshold)
    ]["collapsed_alias"].to_list()
    # If number of lineage groups in list is > number additional lineages allowed, do further collapsing
    while len(lineage_list) > additional_lineages:
        # Increment threshold by 1
        start_threshold += 1
        # Collapse lineages to new threshold
        lc = LineageCollapser(
            dataframe=total_counts_df,
            lineages_col="lineage",
            totals_col="seq_count",
            min_level=1,
            collapsed_col="collapsed_alias",
            pango_aliases=pango_aliases,
            protect_lineages=already_protected + lineage_collapse_limits,
        )
        lc.collapse_based_on_threshold(threshold=start_threshold)
        # Subset columns and get sample counts for lineage groups at new threshold
        collapsed_df = pd.DataFrame(lc.collapsed)[["collapsed_alias", "seq_count"]]
        collapsed_counts_df = (
            collapsed_df.groupby(["collapsed_alias"]).sum(numeric_only=True).reset_index()
        )
        #  Get list of lineages meeting criteria: Not in 6 week protection list & sequence counts > threshold group size
        lineage_list = collapsed_counts_df[
            (~collapsed_counts_df["collapsed_alias"].isin(already_protected))
            & (collapsed_counts_df["seq_count"] >= start_threshold)
        ]["collapsed_alias"].to_list()
    logging.info("Protecting additional lineages: %s", lineage_list)
    return lineage_list


def mask_less_prevalent_values(
    counts_df: pd.DataFrame, lineages_to_leave_unmasked: dict, mask_value="Other"
) -> pd.DataFrame:
    """
    Given data frame and a dict of column names to top values (or values to not
    mask in that column) returns a copy of the data frame with non-top values
    masked with the mask value.
    Arguments:
        collapsed_counts_df -- Dataframe of lineages counts per week
        lineages_to_leave_unmasked -- Dict where key = column name in data, values
                                      are lineages that shouldn't be masked.
        mask_value -- Str to replace masked lineage values with
    Outputs:
        masked_df -- Dataframe containing masked lineages
    """
    for col in lineages_to_leave_unmasked:
        if col not in counts_df.columns:
            logging.error("Column %s to be masked not present in dataframe", col)
            sys.exit(1)
    masked_df = counts_df.copy()
    for col, lineages_no_mask in lineages_to_leave_unmasked.items():
        if isinstance(masked_df[col].dtype, pd.CategoricalDtype) and (
            mask_value not in masked_df[col].cat.categories
        ):
            masked_df[col] = masked_df[col].cat.set_categories(lineages_no_mask + [mask_value])
        masked_df[col] = masked_df[col].mask(~masked_df[col].isin(lineages_no_mask), "Other")
    return masked_df


def calculate_other_prevalence(
    masked_counts_df: pd.DataFrame,
    period_col: str = "reporting_period",
    lineage_col: str = "collapsed_alias",
    count_col: str = "seq_count",
    mask_value: str = "Other",
) -> pd.DataFrame:
    """Calculate the numer and percentage of sequences assigned to the masked 'other' group in each reporting period.
    Arguments:
        masked_counts_df -- DataFrame of lienage counts per reporting period after collapsing and masking (output of mask_less_prevalent_values)
        period_col -- Name of column containing reporting period
        lineage_col -- Name of column containing the masked lineage group
        count_col -- Name of column containing sequence counts
        mask_value -- Value used to mask less prevalent lineages
    Outputs:
        other_df -- Dataframe with one row per reporting period and columns
                    total_seq_count, other_seq_count, and pct_other
    """
    for col in (period_col, lineage_col, count_col):
        if col not in masked_counts_df.columns:
            raise KeyError(f"Column {col} not present in masked counts dataframe")
    is_other = masked_counts_df[lineage_col] == mask_value
    other_df = (
        masked_counts_df.assign(other_seq_count=masked_counts_df[count_col].where(is_other, 0))
        .groupby(period_col, as_index=False)
        .agg(
            total_seq_count=(count_col, "sum"),
            other_seq_count=("other_seq_count", "sum"),
        )
    )
    other_df["pct_other"] = (
        other_df["other_seq_count"]
        .div(other_df["total_seq_count"].where(other_df["total_seq_count"] > 0))
        .mul(100)
        .fillna(0.0)
    )
    return other_df


def flag_significant_other(
    other_prevalence_df: pd.DataFrame,
    threshold_pct: float = 20,
    period_col: str = "reporting_period",
    mask_value: str = "Other",
) -> pd.DataFrame:
    """Flag reporting period where the masked 'other' group makes up more than threshold_pct percent
    of sequences. A warning is logged for every flagged period so the user knows the line list
    groupings may be hiding a significant proportion of lienage diversity.
    Arguments:
        other_prevalence_df -- Output of calculate_other_prevalence
        threshold_pct -- Percentage of sequences above which 'Other' is flagged
        period_col -- Name of column containing the reporting period
        mask_value -- Value used to mask less prevalent lienages (for log messages)
    Outputs:
        flagged_df -- other_prevalence_df with an added boolean column
                      'other_above_threshold'
    """
    if not 0 <= threshold_pct <= 100:
        raise ValueError(f"threshold_pct should be between 0 and 100. {threshold_pct} given.")
    flagged_df = other_prevalence_df.copy()
    flagged_df["other_above_threshold"] = flagged_df["pct_other"] > threshold_pct
    flagged_periods = flagged_df[flagged_df["other_above_threshold"]]
    if flagged_periods.empty:
        logging.info(
            "'%s' group is at or below %s%% of sequences in all reporting periods",
            mask_value,
            threshold_pct,
        )
    else:
        for row in flagged_periods.itertuples(index=False):
            logging.warning(
                "'%s' group makes up %.1f%% (%d%d) of sequences in reporting period %s, "
                "above the %s%% threshold. Consider reviewing lienages to protect.",
                mask_value,
                row.pct_other,
                row.other_seq_count,
                row.total_seq_count,
                getattr(row, period_col),
                threshold_pct,
            )
    return flagged_df


def add_lineage_group_to_metadata(
    lineage_df: pd.DataFrame, counts_df: pd.DataFrame
) -> pd.DataFrame:
    """
    Adds lineage group column to dataframe containing sample metadata. Lineage
    groups are taken from a dataframe containing counts of samples in each lineage
    per reporting period and the lineage group for each.
    Arguments:
        lineage_df -- Dataframe containing pangolin lineage info for each sample
        counts_df -- Dataframe containing counts of lineages and the lineage group
                     each lineage falls into.
    Outputs:
        lineage_df -- Updated lineage df with lineage group column addded
    """
    # Subset required columns - just need the lineage and its group. Drop
    # duplicate entries in the sub-setted table. origintating from where a
    # lineage is present in more than one reporting period in the input counts df.
    counts_df = counts_df[["lineage", "collapsed_alias"]].drop_duplicates()
    # Merge dataframes and rename collapsed alias column to lineage group
    lineage_df = lineage_df.merge(counts_df, on="lineage").rename(
        columns={"collapsed_alias": "lineage_group"}
    )
    return lineage_df


def write_to_csv(result_df: pd.DataFrame, outdir: Path, filename: str) -> Path:
    """
    Writes a given result dataframe to file
    Arguments:
        result_df -- Dataframe to write to file
        outdir -- Directory to write file to
        suffix -- Suffix to use in file name
    Outputs:
        result_file -- Path to result file
    """
    result_file = Path(outdir) / filename
    with Path(result_file).open("w") as file:
        result_df.to_csv(file)
    logging.info("Result dataframe written to file: %s", result_file)
    return result_file
