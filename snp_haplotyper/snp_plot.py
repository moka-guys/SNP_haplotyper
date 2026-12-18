
import logging

import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
from EnumDataClasses import InheritanceMode

logger = logging.getLogger("BASHer_logger")


def plot_results(
    df,
    embryo_id,
    embryo_sex,
    gene_start,
    gene_end,
    mode_of_inheritance,
    embryo_count_data_df,
    flanking_region_size,
    consanguineous,
    snp_informative_summary
):
    """Plots SNP data

    For AD and XL produces a single plotly plot of the gene + mb flanking region with SNP information and summaries.
    For AR a faceted plot is produced further splitting the info by partner on the SNP inherited from.

    Args:
        df:
        embryo_ids:
        mode_of_inheritance:
    Returns:

    """
    df = df.loc[
            df["embryo_risk_category"] != "NoCall_in_trio"
        ].copy()
    bp_flanking_region_size = int(flanking_region_size * 10**6)

    # Ensure that the gene start and end are integers
    gene_start = int(gene_start)
    gene_end = int(gene_end)

    # Replace "unassigned" in "snp_inherited_from" with "uninformative"
    df["snp_inherited_from"] = df["snp_inherited_from"].replace({"unassigned": "uninformative"})
    if consanguineous:
        df["snp_inherited_from"] = df["snp_inherited_from"].replace({"both_partners": "uninformative"})
    else:
        # Ignore both_partners category for non-consanguineous families
        df["snp_inherited_from"] = pd.Categorical(
            df["snp_inherited_from"],
            categories=["male_partner", "female_partner", "uninformative"],
            ordered=True,
        )

    # Mapping for y-axis values
    y_mapped = df["embryo_risk_category"].map(
        {
            "high_risk": 2,
            "low_risk": -2,
            "NoCall": -1,
            "uninformative": 0,
            #"NoCall_in_trio": 1.5,
            "miscall": 1,
            "ADO": 1,
            "NoCall_in_both": -1.5
        }
    )

    # Determine if faceting is needed based on the mode of inheritance
    facet_col = "snp_inherited_from" if mode_of_inheritance == InheritanceMode.AUTOSOMAL_RECESSIVE else None
    facet_col_wrap = 1 if mode_of_inheritance == InheritanceMode.AUTOSOMAL_RECESSIVE else 0

    # Color mapping
    color_discrete_map = {
        "high_risk": "#e60e0e",
        "low_risk": "#0ee60e",
        "NoCall": "#0818a6",
        "miscall": "#f0690a",
        "uninformative": "#52555e",
        "ADO": "#00ccff",
    }

    # Symbol mapping
    symbol_map = {
        "high_risk": "line-ns-open",
        "low_risk": "line-ns-open",
        "NoCall": "x",
        "miscall": "line-ns-open",
        "ADO": "line-ns-open",
        "uninformative": "line-ns-open",
    }

    # Size mapping
    size_mapped = df["embryo_risk_category"].map(
        {
            "high_risk": 8,
            "low_risk": 8,
            "NoCall": 4,
            #"NoCall_in_trio": 4,
            "miscall": 1,
            "ADO": 1,
            "uninformative": 1,
            "NoCall_in_both": 4
        }
    )

    # Plotting

    fig = px.scatter(
        df,
        x="Position",
        y=y_mapped,
        facet_col=facet_col,
        facet_col_wrap=facet_col_wrap,
        color="embryo_risk_category",
        color_discrete_map=color_discrete_map,
        symbol="embryo_risk_category",
        symbol_map=symbol_map,
        category_orders={
            "embryo_risk_category": [
                "high_risk",
                "low_risk",
                "miscall",
                "ADO",
                "NoCall",
                #"NoCall_in_trio",
                "uninformative",
                "NoCall_in_both"
            ],
            "snp_inherited_from": ["male_partner", "uninformative", "female_partner"],
        },
        labels={"y": "SNP Category", "Position": "Genomic coordinates"},
        size=size_mapped,
        hover_data={"Position": ":.0f", "probeset_id": True, "rsID": True},
    )

    # Format facet plot labels
    fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[-1]))
    fig.for_each_annotation(lambda a: a.update(xshift=-680))

    # Highlight gene region
    fig.add_vrect(
        x0=gene_start,
        x1=gene_end,
        annotation_text="ROI",
        annotation_position="outside top",
        fillcolor="blue",
        opacity=0.25,
        line_width=0,
    )
    # add downstream line for each MB till flanking region
    for offset in range(1000000, bp_flanking_region_size + 1, 1000000):
        fig.add_vline(
            x=gene_start - offset,
            line_width=3,
            line_dash="dash",
            line_color="green",
            annotation_text=f"{offset // 1000000} Mb",
            annotation_position="left top",
            annotation_textangle=90,
        )
    # add upstream line for each MB till flanking region
    for offset in range(1000000, bp_flanking_region_size + 1, 1000000):
        fig.add_vline(
            x=gene_end + offset,
            line_width=1,
            line_dash="dash",
            line_color="green",
            annotation_text=f"{offset // 1000000} Mb",
            annotation_position="right top",
            annotation_textangle=90,
        )
    # Set reasonable axis size
    fig.update_xaxes(
        range=[
            gene_start - (bp_flanking_region_size + 100000),  # nicely place the annotation text within the plot
            gene_end + (bp_flanking_region_size + 100000),  # nicely place the annotation text within the plot
        ],
        exponentformat="none",
    )

    # Functions to add SNP count annotations to plot
    # add annotations to three different types of plots (and AR has three faceted plots)
    def add_snp_count_annotation(
        facet_row,
        annotation_name_high_risk,
        annotation_name_low_risk,
        summary_df,
        embryo_id,
        bp_flanking_region_size,
        snp_informative_summary,
        snp_inherited_from=None,
    ):

        mb = 1000000

        x_positions = []
        high_risk_counts = []
        low_risk_counts = []

        def get_count(risk, position, distance):
            if snp_inherited_from is None:
                # AD and X-linked
                numerator_key = (risk, position, distance)
                denominator_key = (risk, distance)
            else:
                # AR
                numerator_key = (risk, position, distance, snp_inherited_from)
                denominator_key = (snp_inherited_from, risk, distance)

            numerator = summary_df[embryo_id].loc[numerator_key]
            # Select the appropriate denominator column
            if mode_of_inheritance == InheritanceMode.X_LINKED:
                if embryo_sex.value == "female":
                    count_column = "snp_count_female_AB"
                elif embryo_sex.value == "male":
                    count_column = "snp_count_male_AA_and_BB"
                else:
                    raise ValueError(f"Unexpected embryo sex: {embryo_sex}")
            else:
                # AD and AR
                count_column = "snp_count"

            denominator = snp_informative_summary[count_column].loc[denominator_key]

            return f"{numerator}/{denominator}"

        # Upstream annotations
        for offset in range(0, bp_flanking_region_size, mb):
            start_mb = offset // mb
            end_mb = start_mb + 1

            gene_distance = f"{start_mb}-{end_mb}MB_from_start"

            midpoint = (
                offset + min(offset + mb, bp_flanking_region_size)
            ) / 2

            x_positions.append(gene_start - midpoint)

            high_risk_counts.append(
                get_count("high_risk", "upstream", gene_distance)
            )
            low_risk_counts.append(
                get_count("low_risk", "upstream", gene_distance)
            )

        # Within-gene annotation
        x_positions.append((gene_start + gene_end) / 2)

        high_risk_counts.append(
            get_count("high_risk", "within_gene", "within_gene")
        )
        low_risk_counts.append(
            get_count("low_risk", "within_gene", "within_gene")
        )

        # Downstream annotations
        for offset in range(0, bp_flanking_region_size, mb):
            start_mb = offset // mb
            end_mb = start_mb + 1

            gene_distance = f"{start_mb}-{end_mb}MB_from_end"

            midpoint = (
                offset + min(offset + mb, bp_flanking_region_size)
            ) / 2

            x_positions.append(gene_end + midpoint)

            high_risk_counts.append(
                get_count("high_risk", "downstream", gene_distance)
            )
            low_risk_counts.append(
                get_count("low_risk", "downstream", gene_distance)
            )

        # High-risk annotations
        fig.add_trace(
            go.Scatter(
                name=annotation_name_high_risk,
                x=x_positions,
                y=[3] * len(x_positions),
                mode="text",
                textfont_color="#e60e0e",
                text=high_risk_counts,
                textposition="top center",
            ),
            row=facet_row,
            col=1,
        )

        # Low-risk annotations
        fig.add_trace(
            go.Scatter(
                name=annotation_name_low_risk,
                x=x_positions,
                y=[-3] * len(x_positions),
                mode="text",
                textfont_color="#0ee60e",
                text=low_risk_counts,
                textposition="bottom center",
            ),
            row=facet_row,
            col=1,
        )

    if mode_of_inheritance in (
        InheritanceMode.X_LINKED,
        InheritanceMode.AUTOSOMAL_DOMINANT,
    ):
        summary_df = embryo_count_data_df.groupby(
            [
                "embryo_risk_category",
                "snp_position",
                "gene_distance",
            ]
        ).sum()

        add_snp_count_annotation(
            1,
            "High_risk count",
            "Low_risk count",
            summary_df,
            embryo_id,
            bp_flanking_region_size,
            snp_informative_summary
        )

    elif mode_of_inheritance == InheritanceMode.AUTOSOMAL_RECESSIVE:
        summary_df = embryo_count_data_df.groupby(
            [
                "embryo_risk_category",
                "snp_position",
                "gene_distance",
                "snp_inherited_from",
            ]
        ).sum()

        # Male partner plot
        add_snp_count_annotation(
            3,
            "High_risk count male",
            "Low_risk count male",
            summary_df,
            embryo_id,
            bp_flanking_region_size,
            snp_informative_summary,
            snp_inherited_from="male_partner",
        )

        # Female partner plot
        add_snp_count_annotation(
            1,
            "High_risk count female",
            "Low_risk count female",
            summary_df,
            embryo_id,
            bp_flanking_region_size,
            snp_informative_summary,
            snp_inherited_from="female_partner",
        )

        # Both partners plot
        if consanguineous:
            add_snp_count_annotation(
                2,
                "High_risk count both_partners",
                "Low_risk count both_partners",
                summary_df,
                embryo_id,
                bp_flanking_region_size,
                snp_informative_summary,
                snp_inherited_from="both_partners",
            )

    fig.update_yaxes(range=[-4, 4], showticklabels=False, automargin=True)
    fig.update_layout(
        height=540,
        width=1700,
        title_text=f"Results for {embryo_id} (Embryo: {embryo_sex})",
    )
    if mode_of_inheritance == InheritanceMode.AUTOSOMAL_RECESSIVE:
        fig.for_each_annotation(lambda a: a.update(text="" if a.text == "uninformative" else a.text))

    return fig
