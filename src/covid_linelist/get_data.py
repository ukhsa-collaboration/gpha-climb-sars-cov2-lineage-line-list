import argparse
import datetime
import fnmatch
import json
import logging
import os
import pathlib
import re
import sys
from collections import defaultdict
from getpass import getpass
from pathlib import Path

import pandas as pd
import paramiko
from Bio import SeqIO

## arguments


def cli():
    parser = argparse.ArgumentParser(formatter_class=argparse.RawTextHelpFormatter, add_help=True)
    parser.add_argument(
        "--username",
        "-u",
        dest="username",
        type=str,
        required=True,
        help="user account username with phe as address, format = user.name@phe.gov.uk",
    )
    parser.add_argument(
        "--outdir",
        "-o",
        dest="outdir",
        type=str,
        required=False,
        default=f"{pathlib.Path().resolve()}/results",
        help="path to output directory",
    )
    args = parser.parse_args()
    return args


## connect to sFTP server
class sFTP:
    remote_data_folder = "/GPHA/covid_sequencing/"

    def __init__(
        self,
        username: str,
        password: str,
        outdir: str,
    ):
        self.hostname = os.getenv("SFTP_HOSTNAME")

        if not self.hostname:
            raise ValueError("SFTP_HOSTNAME environment variable is not set")

        self.username = username
        self.password = password
        self.outdir = outdir

        self.__check_connection()
        self.sftp = self.__connect_to_sFTP()

    def __connect_to_sFTP(self):
        host, port = self.hostname, 443
        transport = paramiko.Transport((host, port))
        transport.connect(None, self.username, self.password)
        sftp = paramiko.SFTPClient.from_transport(transport)
        return sftp

    def __check_connection(self):
        host, port = self.hostname, 443
        logging.info("testing transport client")
        try:
            transport = paramiko.Transport((host, port))
            logging.info("successful transport client connection")
        except (OSError, paramiko.SSHException):
            logging.exception("error creating transport client")
            raise

        logging.info("testing ssh connection")
        try:
            transport.connect(None, self.username, self.password)
            paramiko.SFTPClient.from_transport(transport)
            logging.info("successful ssh connection")
        except (OSError, paramiko.SSHException):
            logging.exception("error with ssh connection")
            raise
        finally:
            transport.close()

    def get_sFTP_data(self, pattern: str):
        # return list of sub-folders within the remote data folder path
        folders = self.sftp.listdir(path=self.remote_data_folder)

        logging.info(
            f"list of sub-folders found in path {self.remote_data_folder}: {', '.join(folders)}"
        )
        # pattern = '*.csv'
        # iterate over sub-folders for csv files and download to a local path copy
        for _i, folder in enumerate(folders):
            # check formate is as expected, i.e. check folder name contains a digit (date)
            if bool(re.search(r"\d", folder)) is True:
                # if folder doesn't exist locally create it
                local_folder = Path(self.outdir) / folder
                Path(local_folder).mkdir(parents=True, exist_ok=True)
                # return et csv files within remote folder
                remote_folder = f"{self.remote_data_folder}/{folder}"
                file_list = self.sftp.listdir(remote_folder)
                # return list for .csv files within sub-folder
                matched_files = [f for f in file_list if fnmatch.fnmatch(f, pattern)]
                logging.info(
                    f"{len(matched_files)} csv files found in {remote_folder}: {', '.join(matched_files)}"
                )  #
                if len(matched_files) == 0:
                    continue
                else:
                    # only copy new files
                    for file_name in matched_files:
                        if not (Path(local_folder) / file_name).exists():
                            # download files from remote folder -> local folder
                            logging.info(f"processing: {remote_folder}/{file_name}")
                            self.sftp.get(
                                f"{remote_folder}/{file_name}",
                                f"{local_folder}/{file_name}",
                            )
                            logging.info(
                                f"copied: {remote_folder}/{file_name} --> {local_folder}/{file_name}"
                            )
                        else:
                            logging.debug(f"{local_folder}/{file_name} exists")
            else:
                continue
        # Need to handle error: OSError: Not a directory


def identify_recent_folders(parent_folder: str) -> list:
    """Checks the last modified date of folders within the parent directory. If the modified date is the same as the current
    date of the pipeline being run the folder is saved to a list of latest_folders.

    Args:
        parent_folder (str): Path to the parent directory

    Returns:
        list: A list of recently downloaded folders (within the parent directory)
    """
    run_time = datetime.datetime.now().strftime("%Y%m%d")
    sub_folders = Path(parent_folder).glob("*/")
    latest_folders = []
    # if folder modified time = run_time, i.e. recent downloaded files keep folder
    for _x, folder in enumerate(sub_folders):
        modified_time = Path(folder).stat().st_mtime
        modified_time = datetime.datetime.fromtimestamp(modified_time).strftime("%Y%m%d")
        if run_time == modified_time:
            latest_folders.append(folder)
    return latest_folders


def identify_ont_folders(run_name: str) -> bool:
    """Check the run name conforms to the ONT format

    Args:
        run_name (str): Run folder name

    Returns:
        bool: Whether the run name begins with a date and time (ONT identifier)
    """
    # Assume the run name begins with a date and time
    return bool(re.match(r"\d{8}_\d{4}_", run_name))


def return_recent_data_folders(parent_folder: str):
    """Retrieve folders within the parent folder containing recent data

    Args:
        parent_folder (str): self-explanitory

    Returns:
        str: string path to ONT and Illumina folders
    """
    ont_folders = []
    illumina_folders = []
    latest_folders = identify_recent_folders(parent_folder)
    for _x, folder in enumerate(latest_folders):
        folder_name = Path(folder).name
        if identify_ont_folders(folder_name) is True:
            ont_folders.append(str(folder))
        else:
            illumina_folders.append(str(folder))

    logging.info(f"ont folders discovered: {', '.join(ont_folders)}")
    logging.info(f"illumina folders discovered: {', '.join(illumina_folders)}")
    return ont_folders, illumina_folders


## ONT processing


def process_ont_results_df(
    ont_results_df: pd.DataFrame, sample_sheet: pd.DataFrame
) -> pd.DataFrame:
    """Generate a complete metadata dataframe of ONT run data within an ONT run folder

    Args:
        ont_results_df (pd.DataFrame): Dataframe of the ONT result runs
        sample_sheet (pd.DataFrame): DataFrame of the run samplesheet containing metadata

    Returns:
        pd.DataFrame: A merged DataFrame of ONT runs and their useful metadata
    """
    # specify useful columns
    cols = [
        "taxon",
        "lineage",
        "scorpio_call",
        "version",
        "pangolin_version",
        "scorpio_version",
        "qc_status",
        "conflict",
        "ambiguity_score",
        "scorpio_support",
        "scorpio_conflict",
        "scorpio_notes",
        "constellation_version",
        "is_designated",
        "qc_notes",
        "note",
    ]
    # import the datafame skipping the 2nd row
    try:
        df = pd.read_csv(ont_results_df, usecols=cols, skiprows=[1])
        df = match_ont_csv_with_samplesheet(
            ont_results_filename=ont_results_df,
            sample_sheet=sample_sheet,
            ont_results_df=df,
        )
        # get date via string split and taking the last 8 digits
        df = df.assign(collection_date=str(df["taxon"]).split("_")[0][-8:])
        df = df.assign(central_sample_id=df["molis_id"])  # .split("\n")[0])
        return df

    except pd.errors.EmptyDataError:
        logging.error(f"{ont_results_df} is empty")


def match_ont_csv_with_samplesheet(
    ont_results_filename: str, sample_sheet: str, ont_results_df: pd.DataFrame
) -> pd.DataFrame:
    """Matches the ONT csv with the metadata samplesheet

    Args:
        ont_results_filename (str): ONT sequence filename
        sample_sheet (str): ONT run samplesheet
        ont_results_df (pd.DataFrame): ONT results DataFrame

    Returns:
        pd.DataFrame: Merged DataFrame of ONT runs with info from samplesheet
    """
    ont_results_filename.split("barcode")[1].split(".")[0]
    col_names = ["barcode", "molis_id"]
    df_samplesheet = pd.read_csv(
        sample_sheet, names=col_names, header=None, converters={"barcode": str}
    )
    df = ont_results_df.copy()
    df = df.assign(barcode=str(df["taxon"]).split("barcode")[1].split(".")[0][:2])
    df = df.merge(df_samplesheet, on="barcode")
    return df


def process_ont_fasta_files(ont_consensus_fasta: str):
    data = defaultdict(list)
    with Path(ont_consensus_fasta).open() as fasta:
        for record in SeqIO.parse(fasta, "fasta"):
            run_id = ("_").join(str(record.id).split("/")[0].split("_")[0:-1])
            taxon = str(record.id).split("/")[0]
            sequence = str(record.seq)
            data["taxon"].append(taxon)
            data["run_id"].append(run_id)
            data["fasta_header"].append(str(record.id))
            data["fasta_sequence"].append(sequence)
    df = pd.DataFrame.from_dict(data)
    return df


def process_ont_results_folder(ont_results_folder):
    processed_result_dfs = []
    processed_fasta_dfs = []
    ont_results_dfs = [str(f.resolve()) for f in Path(ont_results_folder).rglob("*report.csv")]
    ont_consensus_fastas = [
        str(f.resolve()) for f in Path(ont_results_folder).rglob("*consensus.fasta")
    ]

    sample_sheet = str(next(Path(ont_results_folder).glob("*samplesheet.csv")).resolve())

    for _x, file in enumerate(ont_results_dfs):
        df = process_ont_results_df(ont_results_df=file, sample_sheet=sample_sheet)
        processed_result_dfs.append(df)

    for _x, file in enumerate(ont_consensus_fastas):
        df = process_ont_fasta_files(ont_consensus_fasta=file)
        processed_fasta_dfs.append(df)

    df_ont_results = pd.concat(processed_result_dfs)
    df_ont_fastas = pd.concat(processed_fasta_dfs)

    df_merge = df_ont_results.merge(df_ont_fastas, on="taxon")
    return df_merge


def remove_ont_controls(df: pd.DataFrame) -> pd.DataFrame:
    identifier = "positive|negative|water|control|pos|neg|ctr"
    df = df[~df["molis_id"].str.contains(identifier, case=False)]
    return df


def process_ont_results(list_ont_results_folders: list) -> pd.DataFrame:
    concat_ont_results_df = []
    for _x, folder in enumerate(list_ont_results_folders):
        df = process_ont_results_folder(ont_results_folder=folder)
        concat_ont_results_df.append(df)
    df = pd.concat(concat_ont_results_df)
    df = remove_ont_controls(df)
    df = df.drop("barcode", axis=1)
    return df


## Illumina processing


def return_date_from_illumina_folder(folder_name: str) -> str:
    """Checks to see if Illumnia folder is using (old) 6 digit or (new) 8 digit date. If 6 digit will update to 8 digit.

    Args:
        folder_name (str): Self explanitory

    Returns:
        str: Full 8 digit date of Illumina folder
    """
    depth = folder_name.count("/") # - 1
    date = folder_name.split("/")[depth].split("_")[0]
    date = str(date) if len(date) == 8 else "20" + str(date)
    logging.info(f"retrieved date from {folder_name} as {date}")
    return date

def process_illumina_results_df(illumina_results_df, date) -> pd.DataFrame:
    cols = [
        "taxon",
        "lineage",
        "scorpio_call",
        "version",
        "pangolin_version",
        "scorpio_version",
        "qc_status",
        "conflict",
        "ambiguity_score",
        "scorpio_support",
        "scorpio_conflict",
        "scorpio_notes",
        "constellation_version",
        "is_designated",
        "qc_notes",
        "note",
    ]
    df = pd.read_csv(illumina_results_df, usecols=cols)
    df = df.assign(collection_date=date)

    # central sample id is first part of taxon column
    central_sample_id = str(df["taxon"]).split("-")[0].split(" ")[0]
    central_sample_id = df["taxon"].str.split("-", expand=True)[0]
    df = df.assign(central_sample_id=central_sample_id)

    # molis id is 2nd part of taxon column and is 10 digits long
    molis_id = str(df["taxon"]).split("_")[1].split(".")[0].split("\nN")[0]
    df = df.assign(molis_id=molis_id)
    # step code is the suffix of the taxon column
    return df


def process_illumina_fasta_files(consensus_fasta: str, parent_folder: str) -> pd.DataFrame:
    data = defaultdict(list)
    with Path(consensus_fasta).open() as fasta:
        for record in SeqIO.parse(fasta, "fasta"):
            run_id = parent_folder.split("/")[-2]
            taxon = str(record.id)
            sequence = str(record.seq)
            data["taxon"].append(taxon)
            data["run_id"].append(run_id)
            data["fasta_header"].append(taxon)
            data["fasta_sequence"].append(sequence)
    df = pd.DataFrame.from_dict(data)
    return df


def process_illumina_results_folder(illumina_results_folder):
    date = return_date_from_illumina_folder(folder_name=illumina_results_folder)
    processed_results_dfs = []
    processed_fasta_dfs = []

    illumina_results_dfs = [str(f.resolve()) for f in Path(illumina_results_folder).rglob("*.csv")]
    illumina_fasta_files = [
        str(f.resolve()) for f in Path(illumina_results_folder).rglob("*w_ins.fas")
    ]

    for _x, file in enumerate(illumina_results_dfs):
        df = process_illumina_results_df(illumina_results_df=file, date=date)
        processed_results_dfs.append(df)

    for _x, file in enumerate(illumina_fasta_files):
        df = process_illumina_fasta_files(
            consensus_fasta=file, parent_folder=illumina_results_folder
        )
        processed_fasta_dfs.append(df)

    df_results = pd.concat(processed_results_dfs)
    df_fasta = pd.concat(processed_fasta_dfs)
    df = df_results.merge(df_fasta, on="taxon")
    return df


def remove_illumina_controls(df: pd.DataFrame) -> pd.DataFrame:
    identifier = "positive|negative|water|control|pos|neg|ctr"
    df = df[~df["taxon"].str.contains(identifier, case=False)]
    return df


def process_illumina_results(list_of_illumina_folders: list) -> pd.DataFrame:
    concat_illumina_results_df = []
    for _x, folder in enumerate(list_of_illumina_folders):
        try:
            df = process_illumina_results_folder(illumina_results_folder=folder)
            concat_illumina_results_df.append(df)
        except ValueError:
            continue
    df = pd.concat(concat_illumina_results_df)
    df = remove_illumina_controls(df=df)
    return df


def process_results(local_dir: str) -> pd.DataFrame:
    ont_folders, illumina_folders = return_recent_data_folders(parent_folder=local_dir)
    # create empty DataFrame if no sub-folders in list of folder type
    if len(illumina_folders) != 0:
        df_illumina = process_illumina_results(illumina_folders)
    elif len(illumina_folders) == 0:
        df_illumina = pd.DataFrame()

    if len(ont_folders) != 0:
        df_ont = process_ont_results(ont_folders)
    elif len(ont_folders) == 0:
        df_ont = pd.DataFrame()

    df_results = pd.concat([df_illumina, df_ont], ignore_index=True)
    df_results = df_results.reindex(
        columns=[
            *df_results.columns.tolist(),
            "has_inserts",
            "Specimen_Number",
            "cdr_specimen_request_sk",
            "cdr_opie_id",
        ]
    )
    # if no new data, exit gracefully
    if df_results.empty:
        print("no new data")
        sys.exit(0)
    # continue if new data found
    df_results["molis_id"] = df_results["molis_id"].str[0:10]  #
    df_results["ambiguity_score"] = df_results["ambiguity_score"].fillna(None)
    df_results["has_inserts"] = 1
    return df_results


# concat fasta files


def concat_fasta(local_dir: str, date: str):
    sub_folders = Path(local_dir).glob("*/")
    excluded = Path(local_dir) / "test.txt"
    sub_folders = [x for x in sub_folders if x != excluded]
    fastas = []
    for _x, folder in enumerate(sub_folders):
        fasta_files = Path(folder).glob("*/.fa*")
        fastas.append(fasta_files)

    output_fas = open(f"{local_dir}/{date}_covid_ll.fasta", "w")  # noqa: PTH123, SIM115
    file_count = len(fastas)
    for f in fastas:
        file_count += 1
        fh = open(f)  # noqa: PTH123, SIM115
        for line in fh:
            output_fas.write(line)
        fh.close()
    output_fas.close()


def create_nested_structure(row):
    return {
        "sample_metadata": {
            "molis_id": row["molis_id"],
            "received_date": row["collection_date"],
        },
        "run_metadata": {"run_id": row["run_id"]},
        "sequence_data": {
            "fasta_header": row["fasta_header"],
            "fasta_sequence": row["fasta_sequence"],
            "has_inserts": row["has_inserts"],
        },
        "pangolin_report": {
            "lineage": row["lineage"],
            "conflict": row["conflict"],
            "ambiguity_score": row["ambiguity_score"],
            "scorpio_call": row["scorpio_call"],
            "scorpio_support": row["scorpio_support"],
            "scorpio_conflict": row["scorpio_conflict"],
            "scorpio_notes": row["scorpio_notes"],
            "version": row["version"],
            "pangolin_version": row["pangolin_version"],
            "scorpio_version": row["scorpio_version"],
            "constellation_version": row["constellation_version"],
            "is_designated": row["is_designated"],
            "qc_status": row["qc_status"],
            "qc_notes": row["qc_notes"],
            "note": row["note"],
        },
        "database_action": {
            "upsert": int(row["upsert"]),
            # "suppress": int(row["suppress"]),
            # "remove": int(row["remove"])
        },
    }


def write_to_json(local_dir=str, df_metadata=pd.DataFrame, date=datetime.datetime):
    action_columns = {"upsert": 1, "suppress": 0, "remove": 0}
    df_metadata = df_metadata.assign(**action_columns)
    # Apply the custom function to each row of the DataFrame
    json_data = df_metadata.apply(create_nested_structure, axis=1).tolist()
    with (Path(local_dir) / f"{date}_covid_ll_ingest.jsonl").open("w") as f:
        ## iterate through list of dictionaries
        ## write out as jsonl
        for record in json_data:
            f.write(json.dumps(record))
            f.write("\n")


## run process


def main():
    # return command line inputs
    cmds = cli()
    date = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    outdir = Path(cmds.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    log_path = outdir / f"{date}_covid_linelist.log"

    logging.basicConfig(
        filename=log_path,
        level=logging.INFO,
        format="%(asctime)s %(levelname)s: %(message)s",
        encoding="utf-8",
    )
    # initiate connection to remote server and download of files.
    connection = sFTP(username=cmds.username, password=getpass(), outdir=cmds.outdir)
    connection.get_sFTP_data(pattern="*.csv")
    connection.get_sFTP_data(pattern="*.fa*")

    df = process_results(local_dir=cmds.outdir)
    date = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    write_to_json(cmds.outdir, df, date)


if __name__ == "__main__":
    sys.exit(main())
