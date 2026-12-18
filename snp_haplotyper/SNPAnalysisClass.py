"""
This Module performs the SNP anaylsis and formatting of outputs
"""

import logging
import os
import numpy as np
import sys
import math
from abc import ABC
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional

import config
import pandas as pd
from itertools import islice
from EmbryoDataClass import EmbryoData
from EnumDataClasses import InheritanceMode

from FamilyDataClass import FamilyData
from helper_functions import (
    create_human_readable_heading,
    dict2html,
    format_plot_html_str,
    generate_plots,
    produce_html_table,
    replace_column_names,
    plot_html_by_chunks
)
from pandas.io.formats.style import Styler
from ReportDataClass import ReportData
from SNPDataClass import SNPData

logger = logging.getLogger("BASHer_logger")

# Add the directory containing this script to the PYTHOPATH
sys.path.append(os.path.dirname(__file__))
mod_path = Path(__file__).parent


# Imports variables for genome_build, allow_autosomal_dominant_cases, allow_autosomal_recessive_cases,
# allow_x_linked_cases,allow_consanguineous_cases, basher_version, released_to_production


class EmbryoTableFormatter(ABC):
    """
    Abstract class for collating summary tables from multiple EmbryoData objects and formatting for display in the HTML
    report.
    """

    def __init__(self):
        pass

    def set_consanguinity_flag(self, consanguinity_flag: bool) -> None:
        """
        Set the consanguinity flag for the formatter.
        """
        self.consanguinity_flag = consanguinity_flag

    def add_total_row_to_df(
        self,
        df: pd.DataFrame,
        index_columns: List[str],
        filter_values_1: Optional[List[str]] = None,
        filter_column_1: Optional[str] = None,
        filter_values_2: Optional[List[str]] = None,
        filter_column_2: Optional[str] = None,
    ) -> pd.DataFrame:
        """
        Add a total row to the DataFrame based on the specified columns and filter criteria.
        """
        # Group by the specified columns and sum the data
        grouped_df = df.groupby(index_columns).sum()

        # Initialize a mask that selects all rows
        mask = pd.Series([True] * len(grouped_df), index=grouped_df.index)

        # Update the mask based on filter criteria, if provided
        if filter_values_1 and filter_column_1:
            mask &= grouped_df.index.get_level_values(filter_column_1).isin(filter_values_1)
        if filter_values_2 and filter_column_2:
            mask &= grouped_df.index.get_level_values(filter_column_2).isin(filter_values_2)

        # Apply the mask to the grouped DataFrame
        df = grouped_df[mask]

        # Calculate the sum for each column
        sum_series = df.sum()

        # Convert the sum to a DataFrame and transpose it
        total_df = sum_series.to_frame().T

        # Create and set index for the total row
        if len(index_columns) > 1:
            index_values = [("Total_SNPs",) + ("",) * (len(index_columns) - 1)]
            total_df.index = pd.MultiIndex.from_tuples(index_values, names=index_columns)
        else:
            total_df.index = pd.Index(["Total_SNPs"], name=index_columns[0])

        # Concatenate the total row with the original DataFrame
        df = pd.concat([df, total_df], ignore_index=False)

        return df

    def create_table_html(
        self,
        summary_df: pd.DataFrame,
        table_identifier: str,
        include_index: bool = False,
        classes: str = "table table-striped",
    ) -> str:
        """This method currently just returns the table_name for demonstration purposes.
        Ideally, you would have the logic to produce the HTML table here."""
        summary_table_html = produce_html_table(
            summary_df,
            table_identifier,
            classes,
            include_index,
        )
        return summary_table_html  # or the actual function produce_html_table


class AutosomalDominantFormatter(EmbryoTableFormatter):
    """Formats summary tables for autosomal dominant mode of inheritance."""

    def embryo_snp_table(
        self,
        embryo_risk_summary_df: pd.DataFrame,
        human_readable_headings: Dict[str, str],
    ) -> str:
        """
        Formats the summary table for autosomal dominant mode of inheritance."""
        embryo_risk_summary_df = self.add_total_row_to_df(embryo_risk_summary_df, ["embryo_risk_category"])

        embryo_risk_summary_df = replace_column_names(embryo_risk_summary_df, human_readable_headings)
        embryo_risk_summary_df = embryo_risk_summary_df.apply(pd.to_numeric, errors='coerce').astype('Int64')

        summary_snps_table = self.create_table_html(
            summary_df=embryo_risk_summary_df.T,
            table_identifier="summary_embryo_table",
            include_index=True,
            classes="table table-striped",
        )

        return summary_snps_table

    def embryo_snp_table_by_region(
        self,
        summary_embryo_by_region_df: pd.DataFrame,
        human_readable_headings: Dict[str, str],
    ) -> str:
        """
        Formats the summary table for autosomal dominant mode of inheritance by region."""
        summary_embryo_by_region_df = self.add_total_row_to_df(
            summary_embryo_by_region_df,
            ["embryo_risk_category", "gene_distance"],
            filter_values_1=["high_risk", "low_risk"],
            filter_column_1="embryo_risk_category",
        )

        summary_embryo_by_region_df = replace_column_names(summary_embryo_by_region_df, human_readable_headings)
        summary_embryo_by_region_df = summary_embryo_by_region_df.apply(pd.to_numeric, errors='coerce').astype('Int64')
        summary_embryo_by_region_df = summary_embryo_by_region_df.iloc[:-1]

        summary_embryo_by_region_table = self.create_table_html(
            summary_df=summary_embryo_by_region_df.T,
            table_identifier="risk_summary_per_region_table",
            include_index=True,
            classes="table table-striped",
        )

        return summary_embryo_by_region_table


class AutosomalRecessiveFormatter(EmbryoTableFormatter):
    # get consanguinity flag from family data
    """
    Formats summary tables for autosomal recessive mode of inheritance."""

    def embryo_snp_table(
        self,
        summary_snps_df: pd.DataFrame,
        human_readable_headings: Dict[str, str],
    ) -> str:
        """
        Formats the summary table for autosomal recessive mode of inheritance."""
        if self.consanguinity_flag:
            partners = [
                "male_partner",
                "both_partners",
                "female_partner",
            ]
        else:
            partners = [
                "male_partner",
                "female_partner",
            ]
        embryo_col = summary_snps_df.columns[2:].tolist()
        summary_snps_df["snp_inherited_from"] = summary_snps_df["snp_inherited_from"].astype("object")
        summary_snps_df["embryo_risk_category"] = summary_snps_df["embryo_risk_category"].astype("object")
        sum_high_low = summary_snps_df[
            (summary_snps_df["snp_inherited_from"].isin(partners)) &
            (summary_snps_df["embryo_risk_category"].isin(["high_risk", "low_risk"]))
            ].groupby(["snp_inherited_from", "embryo_risk_category"])[embryo_col].sum()

        sum_others = summary_snps_df[
            summary_snps_df["embryo_risk_category"].isin(["miscall", "ADO",
                                                          "NoCall", "NoCall_in_trio",
                                                          "uninformative", "NoCall_in_both"])
                            ].groupby("embryo_risk_category")[embryo_col].sum()

        # Set index to MultiIndex
        sum_others.index = pd.MultiIndex.from_tuples(
                [("ALL", subcat) for subcat in sum_others.index],
                names=["snp_inherited_from", "embryo_risk_category"]
                )

        # Combine both results
        df_concat = pd.concat([sum_high_low, sum_others]).sort_index()
        totals = df_concat[embryo_col].sum()
        total_row = pd.DataFrame(
                [totals],
                index=pd.MultiIndex.from_tuples([("Sum", "Total")],
                                                names=["snp_inherited_from", "embryo_risk_category"])
                )
        summary_snps_df = pd.concat([df_concat, total_row])
        summary_snps_df = summary_snps_df.apply(pd.to_numeric, errors='coerce').astype('Int64')

        summary_snps_table = self.create_table_html(
            summary_df=summary_snps_df.T,
            table_identifier="summary_embryo_table",
            include_index=True,
            classes="table table-striped",
        )

        return summary_snps_table

    def embryo_snp_table_by_region(
        self,
        summary_embryo_by_region_df: pd.DataFrame,
        human_readable_headings: Dict[str, str],
    ) -> str:
        """
        Formats the summary table for autosomal recessive mode of inheritance by region.
        """
        if self.consanguinity_flag:
            filter_values_1 = [
                "male_partner",
                "both_partners",
                "female_partner",
            ]
        else:
            filter_values_1 = [
                "male_partner",
                "female_partner",
            ]

        # Adding a total row with filtering based on the specified values
        summary_embryo_by_region_df = self.add_total_row_to_df(
            summary_embryo_by_region_df,
            ["snp_inherited_from", "embryo_risk_category", "gene_distance"],
            filter_values_1=filter_values_1,
            filter_column_1="snp_inherited_from",
            filter_values_2=["high_risk", "low_risk"],
            filter_column_2="embryo_risk_category",
        )

        summary_embryo_by_region_df = replace_column_names(summary_embryo_by_region_df, human_readable_headings)
        summary_embryo_by_region_df = summary_embryo_by_region_df.apply(pd.to_numeric, errors='coerce').astype('Int64')
        summary_embryo_by_region_df = summary_embryo_by_region_df.iloc[:-1]
        summary_embryo_by_region_table = self.create_table_html(
            summary_df=summary_embryo_by_region_df.T,
            table_identifier="risk_summary_per_region_table",
            include_index=True,
            classes="table table-striped",
        )

        return summary_embryo_by_region_table


class XLinkedFormatter(EmbryoTableFormatter):
    """
    Formats summary tables for X-linked mode of inheritance."""

    def embryo_snp_table(
        self,
        embryo_risk_summary_df: pd.DataFrame,
        human_readable_headings: Dict[str, str],
    ) -> str:
        """
        Formats the summary table for X-linked mode of inheritance."""
        embryo_risk_summary_df = self.add_total_row_to_df(embryo_risk_summary_df, ["embryo_risk_category"])

        embryo_risk_summary_df = replace_column_names(embryo_risk_summary_df, human_readable_headings)
        embryo_risk_summary_df = embryo_risk_summary_df.apply(pd.to_numeric, errors='coerce').astype('Int64')
        summary_snps_table = self.create_table_html(
            summary_df=embryo_risk_summary_df.T,
            table_identifier="summary_embryo_table",
            include_index=True,
            classes="table table-striped",
        )

        return summary_snps_table

    def embryo_snp_table_by_region(
        self,
        summary_embryo_by_region_df: pd.DataFrame,
        human_readable_headings: Dict[str, str],
    ) -> str:
        """
        Formats the summary table for X-linked mode of inheritance by region.
        """
        summary_embryo_by_region_df = self.add_total_row_to_df(
            summary_embryo_by_region_df,
            ["embryo_risk_category", "gene_distance"],
            filter_values_1=["high_risk", "low_risk"],
            filter_column_1="embryo_risk_category",
        )

        summary_embryo_by_region_df = replace_column_names(summary_embryo_by_region_df, human_readable_headings)
        summary_embryo_by_region_df = summary_embryo_by_region_df.apply(pd.to_numeric, errors='coerce').astype('Int64')
        summary_embryo_by_region_df = summary_embryo_by_region_df.iloc[:-1]

        summary_embryo_by_region_table = self.create_table_html(
            summary_df=summary_embryo_by_region_df.T,
            table_identifier="risk_summary_per_region_table",
            include_index=True,
            classes="table table-striped",
        )

        return summary_embryo_by_region_table


def format_tables_for_html_report(self):
    """Format summary tables for display in HTML report"""
    SummaryFormatterClass = self.get_embryo_summary_formatter(self.family_data.mode_of_inheritance)
    summary_formatter_instance = SummaryFormatterClass()

    summary_formatter_instance.set_consanguinity_flag(self.family_data.consanguineous)

    if self.family_data.trio_only is False and self.family_data.embryo_ids:
        summary_snps_table = summary_formatter_instance.embryo_snp_table(
            self.embryo_risk_summary_df,
            self.human_readable_headings,
        )
        summary_embryo_by_region_table = summary_formatter_instance.embryo_snp_table_by_region(
            self.embryo_risk_summary_by_region_df,
            self.human_readable_headings,
        )
    else:
        summary_snps_table = ""
        summary_embryo_by_region_table = ""

    return summary_snps_table, summary_embryo_by_region_table


class SNPAnalysis:
    """
    Pipeline for SNP Analysis using family data and external files.
    """

    family_data: FamilyData
    snp_data_df: pd.DataFrame

    def __init__(self, family_data: FamilyData, snp_data_df: pd.DataFrame, args, timestr):
        """
        Initializes the SNPAnalysisPipeline with a FamilyData object and a dataframe produced from a ChAS csv output
        file.

        :param family_data: A FamilyData object containing relevant genetic and family information.
        :param file_path: Path to an external file for further analysis.
        """
        self.denovo = args.denovo
        sample_cols = [col for col in snp_data_df.columns if 'rhchp' in col]
        if args.command_line:
            self.num_embryo = len(sample_cols) - 3  # 3 less due to mother, fater and ref
            print("number of embryo processing:", self.num_embryo)
        else:
            self.num_embryo = args.num_embryo
            print("number of embryo processing:", self.num_embryo)
        total_sheet = math.ceil(self.num_embryo/config.FIGURE_NUM)
        self.family_data = family_data
        self.create_embryo_sex_lookup()
        self.human_readable_headings = create_human_readable_heading(
            embryo_sex_lookup=self.embryo_sex_lookup,
            male_partner=self.family_data.male_partner,
            female_partner=self.family_data.female_partner,
            reference=self.family_data.reference,
        )
        self.initialize_snp_data(snp_data_df)
        self.calculate_and_set_qc_metrics()
        if self.family_data.trio_only is False and self.family_data.embryo_ids:
            self.initialize_embryos_dict()
            self.embryo_summary_df = SNPAnalysis.collate_embryo_results(self.snp_data.snp_df, self.embryos)
            # Create summary embryo results table across all embryos
            self.embryo_risk_summary_df = self.summarise_embryo_results(self.embryos, "risk_summary_df")
            self.embryo_risk_summary_df = self.embryo_risk_summary_df.loc[
                        ~self.embryo_risk_summary_df["embryo_risk_category"].isin(
                            ["high_risk", "low_risk", "NoCall_in_trio", "NoCall_in_both"]
                        )
                    ].reset_index(drop=True)
            self.embryo_risk_summary_by_region_df = self.summarise_embryo_results(
                self.embryos, "risk_summary_per_region_df"
            )

            self.pytest_format_embryo_df = self.summarise_embryo_results(self.embryos, "risk_summary_for_testing_df")

        (
            self.summary_snps_table,
            self.summary_embryo_by_region_table,
        ) = format_tables_for_html_report(self)
        self.initialise_report_data()
        # if there are more than config.FIGURE_NUM embryos, need to write the plots into
        # multiple html sheets(each sheet has upto config.FIGURE_NUM plots)
        if self.num_embryo > config.FIGURE_NUM and not self.family_data.trio_only:
            n = 1
            for chunk in self.chunking_embryos(self.embryos, config.FIGURE_NUM):
                figures_dict = self.collate_figures(chunk)
                plots_as_html = generate_plots(figures_dict, static_plots=False)
                plot_html_by_chunks(plots_as_html, n, args.output_folder,
                                    args.output_prefix, total_sheet, timestr, args.command_line)
                n = n+1

    def create_embryo_sex_lookup(self) -> None:
        """Creates a lookup dictionary for embryo sex based on provided family data."""
        if self.family_data.embryo_sex and self.family_data.embryo_ids:
            self.embryo_sex_lookup = dict(zip(self.family_data.embryo_ids, self.family_data.embryo_sex))
        else:
            self.embryo_sex_lookup = {}

    def initialize_snp_data(self, snp_df: pd.DataFrame) -> None:
        """Initializes the SNP data attribute."""
        self.snp_data = SNPData(family_data=self.family_data, snp_df=snp_df)

    def calculate_and_set_qc_metrics(self) -> None:
        """Calculates and sets the QC metrics attribute."""
        self.qc_metrics = self.calculate_qc_metrics()

    def initialize_embryos_dict(self) -> None:
        """Initializes the embryos dictionary and creates an EmbryoData object for each embryo ID."""
        self.embryos: Dict[str, "EmbryoData"] = {}
        for embryo_id in self.family_data.embryo_ids:
            self.add_embryo(embryo_id)

    def filter_out_nocalls(self) -> None:
        """
        Adds a 'filter_out_nocalls' column in snp_data DataFrame.

        This method creates a new column 'filter_out_nocalls' in the snp_data DataFrame. If the male partner, female
        partner, or reference has "NoCall" for a probeset then this probeset is marked as False in the
        'filter_out_nocalls' column. For the x-linked conditions, NoCalls in male partner data are not considered,
        while for the autosomal and recessive cases, NoCalls in any of the male partner,
        female partner or reference data are considered.

        The 'filter_out_nocalls' column can be used later for filtering out these probesets. If a probeset has 'False'
        in this column, it should be filtered out, while if it has 'True', it should be retained.

        Note:
            This method does not return anything. It modifies the snp_data DataFrame in-place.
        """
        if self.family_data.mode_of_inheritance == InheritanceMode.X_LINKED:
            # For x-link cases we do not care if the male sample is a NoCall as only female or reference NoCalls should
            # be filtered out
            self.snp_data_df["filter_out_nocalls"] = (self.snp_data_df[self.family_data.female_partner] != "NoCall") | (
                self.snp_data_df[self.family_data.reference] != "NoCall"
            )
        else:
            # For autosomal dominant and autosomal recessive cases all NoCalls should be filtered out
            self.snp_data_df["filter_out_nocalls"] = (
                (self.snp_data_df[self.family_data.male_partner] != "NoCall")
                & (self.snp_data_df[self.family_data.female_partner] != "NoCall")
                & (self.snp_data_df[self.family_data.reference] != "NoCall")
            )

    def calculate_qc_metrics(self) -> Styler:
        """
        Calculates QC metrics based on genotype counts and the
        percentage of NoCalls per sample.

        Returns:
            A Styler containing the transposed QC metrics table.
        """
        samples = [
            self.family_data.male_partner,
            self.family_data.female_partner,
            self.family_data.reference,
            *self.family_data.embryo_ids,
        ]

        qc_metrics = (
            pd.DataFrame({
                sample: self.snp_data.snp_df[sample].value_counts()
                for sample in samples
            })
            .reindex(["AA", "BB", "AB", "NoCall"])
            .fillna(0)
            .astype(int)
        )

        qc_metrics = replace_column_names(
            qc_metrics, self.human_readable_headings
        )

        # Calculate total SNPs per sample
        totals = qc_metrics.sum()

        # Calculate NoCall percentages
        percentages = qc_metrics.loc["NoCall"] / totals * 100

        # Add total and percentage rows
        qc_metrics.loc["Total"] = totals
        qc_metrics.loc["NoCall %"] = percentages

        # Transpose the QC metrics table
        qc_metrics = qc_metrics.T

        # Apply formatting
        return qc_metrics.style.format(
            {
                "AA": "{:.0f}",
                "BB": "{:.0f}",
                "AB": "{:.0f}",
                "NoCall": "{:.0f}",
                "Total": "{:.0f}",
                "NoCall %": "{:.2f}",
            }
        )

    def add_embryo(self, embryo_id):
        """
        Adds an embryo to the embryos dictionary.
        """
        embryo_category_df = self.snp_data.snp_df.copy()

        # Remove current embryo_id from list of embryo IDs to create a list of irrelevant columns for this embryo
        irrelevant_columns = list(filter(lambda x: x != embryo_id, self.family_data.embryo_ids))

        # Remove irrelevant columns from embryo_category_df
        embryo_category_df.drop(columns=irrelevant_columns, inplace=True)

        self.embryos[embryo_id] = EmbryoData(
            embryo_id=embryo_id,
            embryo_sex=self.embryo_sex_lookup[embryo_id],
            family_genetic_data=self.family_data,
            embryo_category_df=embryo_category_df,
            snp_informative_summary=self.snp_data.informative_snps_summary
        )

    @staticmethod
    def collate_embryo_results(snp_data_df, embryos):
        """
        This static method takes a DataFrame snp_data_df and a dictionary embryos,
        and returns a DataFrame with added columns based on embryo data.

        :param snp_data_df: DataFrame with SNP data
        :param embryos: Dictionary with embryo data
        :return: Updated DataFrame
        """
        embryo_results_df = snp_data_df[["probeset_id", "rsID", "Position", "gene_distance", "snp_position"]].copy()

        # Define the categorical type with specific categories
        cat_type = pd.CategoricalDtype(
            categories=[
                "high_risk",
                "low_risk",
                "uninformative",
                "ADO",
                "miscall",
                "NoCall",
                "NoCall_in_trio",
            ],
            ordered=True,
        )

        for embryo_id, embryo_data in embryos.items():
            # Assign the new column and convert it to the categorical type
            embryo_results_df[embryo_id] = embryo_data.embryo_category_df["embryo_risk_category"].astype(cat_type)

        return embryo_results_df

    @staticmethod
    def summarise_embryo_results(embryos: Dict[str, EmbryoData], attribute_name: str) -> pd.DataFrame:
        """
        Summarise embryo results for each embryo in embryo_ids
        """
        df_list = []

        for embryo_id in embryos:
            embryo_data = embryos[embryo_id]

            # Check if the specified attribute exists in the EmbryoData object
            if hasattr(embryo_data, attribute_name) and getattr(embryo_data, attribute_name) is not None:
                df_list.append(getattr(embryo_data, attribute_name))

        # Initialize merged_df as None
        data = {
            "embryo_risk_category": ["high_risk", "low_risk",
                                     "miscall", "ADO", "NoCall",
                                     "NoCall_in_trio", "uninformative",
                                     "NoCall_in_both"],
                }
        merged_df = pd.DataFrame(data)
        # Iterate through the list of DataFrames and merge them one by one
        for df in df_list:
            if merged_df is None:
                # If merged_df is None, set it to the first DataFrame
                merged_df = df
            else:
                # Merge the current DataFrame with the existing merged_df
                merged_df = merged_df.merge(df, how="outer")

        if merged_df is None:
            # If merged_df is still None, return an empty DataFrame
            return pd.DataFrame()
        return merged_df

    def chunking_embryos(self, iterable: Dict[str, EmbryoData], size: int):
        """iterate the dict of embryos and chunk into size of config.FIGURE_NUM"""
        it = iter(iterable.items())
        for first in it:
            yield dict([first] + list(islice(it, size - 1)))

    def collate_figures(self, embryos: Dict[str, EmbryoData]) -> Dict[str, str]:
        """Reiterates over all the EmbryoData objects and collates the figures"""
        figures_dict = {}
        for embryo_id, embryo_data in embryos.items():
            embryo_data.results_plot
            figures_dict[embryo_id] = embryo_data.results_plot
        return figures_dict

    def get_qc_metrics(self, format="dataframe"):
        """
        Retrieve the QC metrics.
        """
        if format == "html":
            return self.qc_metrics.to_html(index=False)
        return self.qc_metrics

    def get_embryo(self, embryo_id=None):
        """
        Retrieve embryos from the dictionary.

        Parameters:
        - embryo_id: If provided, returns the embryo with the matching ID.

        Returns:
        - A single EmbryoData object if embryo_id is provided.
        - The whole embryos dictionary otherwise.
        """
        if embryo_id:
            return self.embryos.get(embryo_id, None)

        return self.embryos

    def get_table(
        self,
        summary_df,
        table_name,
        index=False,
        classes="table table-striped",
    ):
        """
        Return an HTML table from a DataFrame.
        """
        table = produce_html_table(summary_df, table_name, classes, index)
        return table

    @staticmethod
    def get_embryo_summary_formatter(mode_of_inheritance: InheritanceMode):
        """
        Formats summary reports for display in the HTML report.  Different modes of inheritance require different
        formatting.
        """
        formatter = {
            InheritanceMode.AUTOSOMAL_DOMINANT: AutosomalDominantFormatter,
            InheritanceMode.AUTOSOMAL_RECESSIVE: AutosomalRecessiveFormatter,
            InheritanceMode.X_LINKED: XLinkedFormatter,
        }
        return formatter.get(mode_of_inheritance, None)

    def initialise_report_data(self):
        """
        Initialize the report data for the HTML report.
        """
        # rename for denovo pre-cases
        if self.denovo == "Yes" and self.family_data.trio_only is True:
            df_reset = self.snp_data.informative_snps_summary.reset_index()
            if (self.family_data.mode_of_inheritance.value == "autosomal_recessive" or
               self.family_data.mode_of_inheritance.value == "x_linked"):                
                df_reset["snp_risk_category_summary"] = df_reset["snp_risk_category_summary"].replace("high_risk",
                                                                                                      "hap1")
                df_reset["snp_risk_category_summary"] = df_reset["snp_risk_category_summary"].replace("low_risk",
                                                                                                      "hap2")
                df_reset["snp_risk_category_summary"] = df_reset["snp_risk_category_summary"].replace("high_or_low_risk",
                                                                                                      "hap1_or_hap2")
            elif self.family_data.mode_of_inheritance.value == "autosomal_dominant":
                df_reset["level_0"] = df_reset["level_0"].replace("high_risk", "hap1")
                df_reset["level_0"] = df_reset["level_0"].replace("low_risk", "hap2")
                df_reset["level_0"] = df_reset["level_0"].replace("high_or_low_risk", "hap1_or_hap2")
            if self.family_data.mode_of_inheritance.value == "x_linked":
                self.snp_data.informative_snps_summary = df_reset.set_index(["snp_risk_category_summary",
                                                                             "gene_distance"])
            elif self.family_data.mode_of_inheritance.value == "autosomal_recessive":
                self.snp_data.informative_snps_summary = df_reset.set_index(["snp_inherited_from",
                                                                             "snp_risk_category_summary",
                                                                             "gene_distance"])
            elif self.family_data.mode_of_inheritance.value == "autosomal_dominant":
                df_reset = df_reset.rename(columns={"level_0": "snp_risk_category_summary"})
                df_reset = df_reset.rename(columns={"level_1": "gene_distance"})
                self.snp_data.informative_snps_summary = df_reset.set_index(["snp_risk_category_summary",
                                                                             "gene_distance"])
        self.snp_data.informative_snps_summary["sufficiency"] = ""

        mask = self.snp_data.informative_snps_summary.index.get_level_values("gene_distance").isin(
            ["0-1MB_from_start", "0-1MB_from_end"]
        )

        if "snp_count" in self.snp_data.informative_snps_summary.columns:
            # AD and AR
            snp_count = self.snp_data.informative_snps_summary["snp_count"]
        else:
            # X-linked: combine female and male SNP counts
            snp_count = (
                self.snp_data.informative_snps_summary["snp_count_female_AB"]
                + self.snp_data.informative_snps_summary["snp_count_male_AA_and_BB"]
            )

        self.snp_data.informative_snps_summary.loc[mask, "sufficiency"] = np.where(
            snp_count.loc[mask] >= 10,
            "sufficient",
            "insufficient"
        )
        self.report_data = ReportData(
            header_html=dict2html(self.family_data.report_header_info),
            mode_of_inheritance=str(self.family_data.mode_of_inheritance.value),
            gene_symbol=self.family_data.gene_symbol,
            chromosome=self.family_data.chr.value.upper(),  # corrected typo here
            gene_start=f"{int(self.family_data.gene_start):,}",
            gene_end=f"{int(self.family_data.gene_end):,}",
            genome_build=config.GENOME_BUILD,
            basher_version=config.BASHER_VERSION,
            input_file=(
                self.family_data.input_ChAS_filepath.name
                if isinstance(self.family_data.input_ChAS_filepath, Path)
                else self.family_data.input_ChAS_filepath
            ),
            male_partner=self.family_data.male_partner,
            male_partner_status=self.family_data.male_partner_status.value,
            female_partner=self.family_data.female_partner,
            female_partner_status=self.family_data.female_partner_status.value,
            reference=self.family_data.reference,
            reference_status=self.family_data.reference_status.value,
            reference_relationship=self.family_data.reference_relationship.value,
            results_table_1=produce_html_table(self.snp_data.snp_df, "results_table_1"),
            qc_table=self.qc_metrics.to_html(
                table_uuid="qc_table",
                index=True,
            ),
            report_date=datetime.today().strftime("%Y-%m-%d %H:%M:%S"),
            summary_snps_table=produce_html_table(
                summary_df=self.snp_data.informative_snps_summary,
                table_identifier="summary_snps_table",
                include_index=True,
                classes="table table-striped",
            ),
            summary_embryo_table=self.summary_snps_table,
            summary_embryo_by_region_table=self.summary_embryo_by_region_table,
            # If self.family_data.trio_only is True, assign an empty string, else assign the variable
            html_text_for_plots=(
                ""
                if self.family_data.trio_only or self.num_embryo > config.FIGURE_NUM
                else format_plot_html_str(
                    generate_plots(self.collate_figures(self.embryos), static_plots=False),
                    add_dropdown_selection=False,
                )
            ),
            # If self.family_data.trio_only is True, assign an empty string, else assign the variable
            pdf_text_for_plots=(
                ""
                if self.family_data.trio_only
                else format_plot_html_str(
                    generate_plots(self.collate_figures(self.embryos), static_plots=True),
                    add_dropdown_selection=False,
                )
            ),
            text_for_plots="",  # Dynamically updated when rendered selecting either html or pdf
            warning=(
                ""
                if config.RELEASED_TO_PRODUCTION
                else "<h3 style='color:red'> This is a pre-release version of the BASHer tool. \
                    Please contact the BASHer team if you have any questions.</h3>"
            ),
            consanguinity_flag="non-consanguineous" if self.family_data.consanguineous is False else "consanguineous",
        )
