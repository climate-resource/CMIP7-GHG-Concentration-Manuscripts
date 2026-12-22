"""
Generation of the tex inputs which summarise the gases processed like CFC-12

These gases all follow the same method,
but each takes its own inputs and choices
(which networks observe it, where its global mean comes from,
its pre-industrial value etc.).
Rather than write thirty-four sets of these into the text,
we pull them out of the original run's bundle
and write them into tex which the manuscript's text refers to.

The gas names are written the way the manuscript's source text writes them
(e.g. `C_2F_6`, `CFC-12`), so the manuscript's replacements
format them exactly as they are formatted in the text around them.
"""

from __future__ import annotations

from pathlib import Path

import xarray as xr
import yaml
from loguru import logger

from local.cmip_ghg_generation import BUNDLE_CONFIG_FILE
from local.historical_ghg_forcing_for_cmip7.cfc12_like_methods_figure import (
    CFC12_LIKE_GASES,
    SOURCE_BIBKEYS,
    get_cfc12_like_all_data_with_bins,
    get_global_mean_supplement,
    get_step_config,
    interim_dir,
    supplement_replaces_obs_network,
)

MANUSCRIPT_GAS_NAMES = {
    "c2f6": "C_2F_6",
    "c3f8": "C_3F_8",
    "ccl4": "CCl_4",
    "cf4": "CF_4",
    "cfc11": "CFC-11",
    "cfc113": "CFC-113",
    "cfc114": "CFC-114",
    "cfc115": "CFC-115",
    "cfc12": "CFC-12",
    "ch2cl2": "CH_2Cl_2",
    "ch3br": "CH_3Br",
    "ch3ccl3": "CH_3CCl_3",
    "ch3cl": "CH_3Cl",
    "chcl3": "CHCl_3",
    "halon1211": "Halon-1211",
    "halon1301": "Halon-1301",
    "halon2402": "Halon-2402",
    "hcfc141b": "HCFC-141b",
    "hcfc142b": "HCFC-142b",
    "hcfc22": "HCFC-22",
    "hfc125": "HFC-125",
    "hfc134a": "HFC-134a",
    "hfc143a": "HFC-143a",
    "hfc152a": "HFC-152a",
    "hfc227ea": "HFC-227ea",
    "hfc23": "HFC-23",
    "hfc236fa": "HFC-236fa",
    "hfc245fa": "HFC-245fa",
    "hfc32": "HFC-32",
    "hfc365mfc": "HFC-365mfc",
    "hfc4310mee": "HFC-43-10mee",
    "nf3": "NF_3",
    "sf6": "SF_6",
    "so2f2": "SO_2F_2",
}
"""How the manuscript's source text writes each gas' name

These are keys of the manuscript's `replacements.yaml`,
which is where they are turned into tex.
"""

NETWORK_LABELS = {
    "AGAGE": "AGAGE in-situ",
}
"""How each observation network is written in the manuscript

Keyed by the network's name in the `network` column
of the original run's binned observation network data.
NOAA is not here because its label depends on which of its HATS products
was used, see [`NOAA_HATS_PRODUCT_LABELS`][].
"""

NOAA_HATS_PRODUCT_LABELS = {
    "combined": "the NOAA combined record",
    "flask": "NOAA flask data",
}
"""How each NOAA HATS product is written in the manuscript

Keyed by the product, as [get_noaa_hats_product][] returns it.
The manuscript doesn't name HATS
(NOAA's Halocarbons and other Atmospheric Trace Species group),
following Steve Montzka, Geoff Dutton and Xin Lan's comments.
The wording follows their suggestions too
("NOAA flask data", "AGAGE in-situ and the NOAA combined record", "AGAGE in-situ only").
"""

PRE_INDUSTRIAL_SOURCE_CITATIONS = {
    "M17": r"\citet{meinshausen_historical-ghgs_2017}",
    "Velders et al., 2022": r"\citet{velders_hfcs_2022}",
    "Velders et al., 2022 (with adjustments to support interpolation)": (
        r"\citet{velders_hfcs_2022}\textsuperscript{a}"
    ),
}
"""Citation for each pre-industrial source, as the original run's config names it

The adjusted source is marked with a footnote, which the table explains.
The adjustment is HFC-134a's pre-industrial year, which the original run
moved from 1980 to 1988 because, with 1980, every gap-filling method
in `1304_sf6-like_create-global-annual-mean` fails
(the fits overshoot or go negative).
"""

PRE_INDUSTRIAL_SOURCE_CITATION_OVERRIDES = {
    "ch3cl": r"\citet{velders-daniel_ods-uncertainty_2014}\textsuperscript{c}",
    "ch3br": r"\citet{velders-daniel_ods-uncertainty_2014}\textsuperscript{c}",
    "chcl3": r"\citet{worton_chloroform-firn_2006,aucott_chloroform-emissions_1999}\textsuperscript{c}",
    "ch2cl2": r"\citet{trudinger_halocarbons-firn_2004}\textsuperscript{c}",
    "cf4": r"\citet{trudinger_pfcs_2016,muhle_pfcs_2010}\textsuperscript{c}",
    "ccl4": r"\citet{walker_cfc-histories_2000}",
}
"""Citation for the pre-industrial source of the gases where we cite the original source

The original run's config gives "M17" (Meinshausen et al., 2017) as the source for these gases.
For the gases with natural sources (non-zero pre-industrial values),
we instead cite the sources which M17's estimates are based on (M17 Sections 3.4 and 3.5).
These are marked with a footnote, which the table explains, because the values are M17's estimates.
For CCl_4, the original run uses zero (rather than M17's 0.025 ppt), in line with Walker et al. (2000).
For all other gases whose source is M17, the pre-industrial value is zero
because M17 assumes there are no natural sources, so M17 stays as the source.
"""

PRE_INDUSTRIAL_UNIT = "ppt"
"""Unit the pre-industrial values are given in

Every gas in this group uses it, so it goes in the column heading.
"""


def get_noaa_hats_product(gas: str, bundle_dir: Path) -> str:
    """
    Get which NOAA HATS product the original run used for a gas

    The binned observation network data doesn't say,
    so we take it from the URLs the original run downloaded the data from.

    Parameters
    ----------
    gas
        Gas of interest

    bundle_dir
        Directory which holds the original run's bundle

    Returns
    -------
    :
        `"combined"` for NOAA's combined HATS product,
        `"flask"` for the HATS flask data

    Raises
    ------
    AssertionError
        The bundle's config has no NOAA HATS download for `gas`,
        or its URLs aren't all for one of the products
    """
    with open(bundle_dir / BUNDLE_CONFIG_FILE) as fh:
        config = yaml.safe_load(fh)

    for step_config in config["retrieve_and_extract_noaa_data"]:
        if step_config["gas"] == gas and step_config["source"] == "hats":
            urls = [v["url"] for v in step_config["download_urls"]]
            break
    else:
        msg = f"No NOAA HATS download config for {gas=}"
        raise AssertionError(msg)

    if all("/combined/" in url for url in urls):
        return "combined"

    if all(url.endswith("_flask.txt") for url in urls):
        return "flask"

    msg = f"Can't tell which NOAA HATS product {gas=} used from {urls=}"
    raise AssertionError(msg)


def get_networks(gas: str, bundle_dir: Path) -> tuple[str, ...]:
    """
    Get the observation networks which observe a gas

    Parameters
    ----------
    gas
        Gas of interest

    bundle_dir
        Directory which holds the original run's bundle

    Returns
    -------
    :
        The networks' names, as the manuscript writes them, sorted

    Raises
    ------
    AssertionError
        The NOAA data is not all from HATS,
        in which case the label we use for NOAA would be wrong
    """
    all_data_with_bins = get_cfc12_like_all_data_with_bins(gas, bundle_dir)

    noaa_sources = set(
        all_data_with_bins.loc[all_data_with_bins["network"] == "NOAA", "source"]
    )
    if noaa_sources - {"hats"}:
        msg = f"Expected only NOAA HATS data for {gas=}, found {noaa_sources}"
        raise AssertionError(msg)

    labels = [
        NOAA_HATS_PRODUCT_LABELS[get_noaa_hats_product(gas, bundle_dir)]
        if network == "NOAA"
        else NETWORK_LABELS[network]
        for network in all_data_with_bins["network"].unique()
    ]

    return tuple(sorted(labels))


def generate_cfc12_like_obs_network_sources_list(
    outfile: Path,
    bundle_dir: Path,
    force_rerun: bool = False,
) -> Path:
    """
    Generate the list of which networks observe which gases processed like CFC-12

    Parameters
    ----------
    outfile
        File in which to write the list

    bundle_dir
        Directory which holds the original run's bundle

    force_rerun
        Re-generate the list, even if the output file already exists

    Returns
    -------
    :
        `outfile`
    """
    if outfile.exists() and not force_rerun:
        logger.info(f"Using existing {outfile}")
        return outfile

    gases_by_networks: dict[tuple[str, ...], list[str]] = {}
    for gas in CFC12_LIKE_GASES:
        gases_by_networks.setdefault(get_networks(gas, bundle_dir), []).append(gas)

    items = []
    # Most networks first, then the groups with the most gases in them first
    for networks, gases in sorted(
        gases_by_networks.items(), key=lambda kv: (-len(kv[0]), -len(kv[1]), kv[0])
    ):
        if len(networks) == 1:
            networks_label = f"{networks[0]} only"
        else:
            networks_label = " and ".join(networks)

        gas_names = ", ".join(MANUSCRIPT_GAS_NAMES[gas] for gas in gases)
        items.append(f"    \\item {networks_label} ({len(gases)}): {gas_names}")

    # Only the items, the list around them is in the manuscript's text
    res = "\n".join([*items, ""])

    outfile.parent.mkdir(exist_ok=True, parents=True)
    logger.info(f"Writing {outfile}")
    outfile.write_text(res)

    return outfile


def get_global_mean_source_cell(gas: str, bundle_dir: Path) -> str:
    """
    Get the table cell which says where a gas' global mean comes from

    Parameters
    ----------
    gas
        Gas of interest

    bundle_dir
        Directory which holds the original run's bundle

    Returns
    -------
    :
        Table cell
    """
    global_mean_supplement = get_global_mean_supplement(gas, bundle_dir)
    if global_mean_supplement is None:
        return "Obs. network"

    label, supplement = global_mean_supplement
    citation = f"\\citet{{{SOURCE_BIBKEYS[label]}}}"

    global_mean_extended = xr.load_dataset(
        interim_dir(gas, bundle_dir) / f"{gas}_global-annual-mean_allyears.nc"
    )
    if supplement_replaces_obs_network(
        supplement, int(global_mean_extended["year"].max())
    ):
        return citation

    return f"{citation}\\textsuperscript{{b}}"


def get_pre_industrial_source_citation(gas: str, source: str) -> str:
    """
    Get the citation for a gas' pre-industrial source

    Parameters
    ----------
    gas
        Gas of interest

    source
        The gas' pre-industrial source, as the original run's config names it

    Returns
    -------
    :
        The citation, as tex

    Raises
    ------
    AssertionError
        The gas has an override, but the original run's source for it is not M17
        (the overrides only replace M17 with the sources M17 builds on)
    """
    if gas not in PRE_INDUSTRIAL_SOURCE_CITATION_OVERRIDES:
        return PRE_INDUSTRIAL_SOURCE_CITATIONS[source]

    if source != "M17":
        msg = f"Expected {gas=}'s pre-industrial source to be M17, got {source}"
        raise AssertionError(msg)

    return PRE_INDUSTRIAL_SOURCE_CITATION_OVERRIDES[gas]


def get_per_gas_row(gas: str, bundle_dir: Path) -> str:
    """
    Get a gas' row in the per-gas table

    Parameters
    ----------
    gas
        Gas of interest

    bundle_dir
        Directory which holds the original run's bundle

    Returns
    -------
    :
        The row, as tex

    Raises
    ------
    AssertionError
        The gas' pre-industrial value is not in [`PRE_INDUSTRIAL_UNIT`][]
    """
    global_mean_from_obs_network = xr.load_dataset(
        interim_dir(gas, bundle_dir)
        / f"{gas}_observational-network_global-annual-mean.nc"
    )
    obs_network_years = (
        f"{int(global_mean_from_obs_network['year'].min())}--"
        f"{int(global_mean_from_obs_network['year'].max())}"
    )

    step_config = get_step_config(gas, bundle_dir)
    long_poleward_extension = (
        "Yes" if step_config["allow_long_poleward_extension"] else "No"
    )

    pre_industrial = step_config["pre_industrial"]
    pre_industrial_value, pre_industrial_unit = pre_industrial["value"]
    if pre_industrial_unit != PRE_INDUSTRIAL_UNIT:
        msg = (
            f"Expected {gas=}'s pre-industrial value in {PRE_INDUSTRIAL_UNIT}, "
            f"got {pre_industrial_unit}"
        )
        raise AssertionError(msg)

    cells = (
        MANUSCRIPT_GAS_NAMES[gas],
        long_poleward_extension,
        obs_network_years,
        get_global_mean_source_cell(gas, bundle_dir),
        str(pre_industrial["year"]),
        f"{pre_industrial_value:.2f}" if pre_industrial_value > 0.0 else "0",
        get_pre_industrial_source_citation(gas, pre_industrial["source"]),
    )

    return " & ".join(cells) + r" \\"


def generate_cfc12_like_per_gas_table(
    outfile: Path,
    bundle_dir: Path,
    force_rerun: bool = False,
) -> Path:
    """
    Generate the table of per-gas inputs and choices for the gases processed like CFC-12

    Parameters
    ----------
    outfile
        File in which to write the table

    bundle_dir
        Directory which holds the original run's bundle

    force_rerun
        Re-generate the table, even if the output file already exists

    Returns
    -------
    :
        `outfile`
    """
    if outfile.exists() and not force_rerun:
        logger.info(f"Using existing {outfile}")
        return outfile

    rows = [f"    {get_per_gas_row(gas, bundle_dir)}" for gas in CFC12_LIKE_GASES]

    # The three pre-industrial columns share a heading, which saves the width
    # that writing "Pre-industrial" over each of them would take up.
    header = " & ".join(
        (
            "Gas",
            "Long poleward",
            "Obs. network",
            "Global mean",
            r"\multicolumn{3}{l}{Pre-industrial}",
        )
    )
    sub_header = " & ".join(
        (
            "",
            "extension",
            "years",
            "source",
            "Departure year",
            f"value [{PRE_INDUSTRIAL_UNIT}]",
            "source",
        )
    )

    # Only the tabular, the caption, footnotes etc. are in the manuscript's text
    res = "\n".join(
        [
            r"\begin{tabular}{lcclcrl}",
            r"\tophline",
            f"{header} \\\\",
            f"{sub_header} \\\\",
            r"\middlehline",
            *rows,
            r"\bottomhline",
            r"\end{tabular}",
            "",
        ]
    )

    outfile.parent.mkdir(exist_ok=True, parents=True)
    logger.info(f"Writing {outfile}")
    outfile.write_text(res)

    return outfile
