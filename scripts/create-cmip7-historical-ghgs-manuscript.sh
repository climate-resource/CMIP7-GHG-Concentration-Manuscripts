#!/bin/bash
# Handy trick (full details here https://gist.github.com/mohanpedala/1e2ff5661761d3abd0385e8223e16425?permalink_comment_id=3799230):
# -e: exit immediately if any command fails
# -u: exit if you reference any unset variable
# -o: pipefail means that a non-zero exit code is returned if any command in the script fails
set -euo pipefail

# Create CMIP7 historical GHGs manuscript
#
# Our take on a build pipeline for latex-based manuscripts.
# Let's see what we can reuse.

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/.." && pwd)"

cd "${repo_root}"

zenodo_bundle_dir="${repo_root}/data/raw/cmip-ghg-concentration-generation/v1.0.0"
# Where we store the original zenodo bundle once downloaded.
# Careful: if you change this, make sure to gitignore the new destination too.
original_run_notebooks_dir="${repo_root}/../CMIP-GHG-Concentration-Generation/output-bundles/v1.0.0/notebooks-executed"
# Where the original run notebooks are.
# We didn't include these in the zenodo archive, stupidly.
# If you need these but don't have them, you have to ask Zeb or someone who does have them.

abstract_file="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/abstract.tex"
introduction_file="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/introduction.tex"
output_requirements_file="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/output-requirements.tex"

methods_file="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/methods.tex"
co2_methods_figure_file="${repo_root}/figures/historical-ghg-forcing-for-cmip7/co2_methods.pdf"
ch4_methods_figure_file="${repo_root}/figures/historical-ghg-forcing-for-cmip7/ch4_methods.pdf"
n2o_methods_figure_file="${repo_root}/figures/historical-ghg-forcing-for-cmip7/n2o_methods.pdf"
# The panels which show the working behind each methods figure,
# destined for an appendix
co2_methods_appendix_figure_file="${repo_root}/figures/historical-ghg-forcing-for-cmip7/co2_methods_appendix.pdf"
ch4_methods_appendix_figure_file="${repo_root}/figures/historical-ghg-forcing-for-cmip7/ch4_methods_appendix.pdf"
n2o_methods_appendix_figure_file="${repo_root}/figures/historical-ghg-forcing-for-cmip7/n2o_methods_appendix.pdf"
# Every gas processed like CFC-12. These all share one figure,
# so this is the list of gases to draw it for, not a list of figures.
# It has to match local.historical_ghg_forcing_for_cmip7.CFC12_LIKE_GASES;
# a gas which is not in that tuple is rejected before anything is drawn.
cfc12_like_gases=(
    c2f6 c3f8 ccl4 cf4
    cfc11 cfc113 cfc114 cfc115 cfc12
    ch2cl2 ch3br ch3ccl3 ch3cl chcl3
    halon1211 halon1301 halon2402
    hcfc141b hcfc142b hcfc22
    hfc125 hfc134a hfc143a hfc152a hfc227ea
    hfc23 hfc236fa hfc245fa hfc32 hfc365mfc hfc4310mee
    nf3 sf6 so2f2
)

cfc12_like_methods_figure_files=()
cfc12_like_methods_appendix_figure_files=()
for cfc12_like_gas in "${cfc12_like_gases[@]}"; do
    cfc12_like_methods_figure_files+=(
        "${cfc12_like_gas}=${repo_root}/figures/historical-ghg-forcing-for-cmip7/${cfc12_like_gas}_methods.pdf"
    )
    cfc12_like_methods_appendix_figure_files+=(
        "${cfc12_like_gas}=${repo_root}/figures/historical-ghg-forcing-for-cmip7/${cfc12_like_gas}_methods_appendix.pdf"
    )
done

# Every gas processed like C4F10. As with the CFC-12-like gases,
# these all share one figure, so this is the list of gases to draw it for.
# It has to match local.historical_ghg_forcing_for_cmip7.C4F10_LIKE_GASES.
c4f10_like_gases=(
    c4f10 c5f12 c6f14 c7f16 cc4f8
)

c4f10_like_methods_figure_files=()
for c4f10_like_gas in "${c4f10_like_gases[@]}"; do
    c4f10_like_methods_figure_files+=(
        "${c4f10_like_gas}=${repo_root}/figures/historical-ghg-forcing-for-cmip7/${c4f10_like_gas}_methods.pdf"
    )
done

# C8F18 is in a group of its own, so it is a plain file rather than a list.
c8f18_methods_figure_file="${repo_root}/figures/historical-ghg-forcing-for-cmip7/c8f18_methods.pdf"

# Every gas gets a results figure, and they all share one layout.
results_gases=(
    co2 ch4 n2o
    "${cfc12_like_gases[@]}"
    "${c4f10_like_gases[@]}"
    c8f18
    # The equivalent species we compare with CMIP6 in the results.
    cfc11eq cfc12eq hfc134aeq
)

results_figure_files=()
for results_gas in "${results_gases[@]}"; do
    results_figure_files+=(
        "${results_gas}=${repo_root}/figures/historical-ghg-forcing-for-cmip7/${results_gas}_results.pdf"
    )
done

# Summaries of the gases processed like CFC-12.
# These are inlined into the methods in place of their tags.
cfc12_like_obs_network_sources_list_file="${repo_root}/tables/historical-ghg-forcing-for-cmip7/cfc12_like_obs_network_sources.tex"
cfc12_like_per_gas_table_file="${repo_root}/tables/historical-ghg-forcing-for-cmip7/cfc12_like_per_gas.tex"
# The references of every gas' input data.
# These tables are inlined into the supplement in place of their tag.
input_data_references_tables_file="${repo_root}/tables/historical-ghg-forcing-for-cmip7/input_data_references.tex"

# methods_subfile="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/methods-detail.tex"
results_file="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/results.tex"
discussion_file="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/discussion.tex"
appendices_file="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/appendices.tex"
# The supplementary material, which is compiled to its own PDF
supplement_file="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/supplement.tex"
code_and_data_availability_file="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/code-and-data-availability.tex"
author_contribution_file="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/author-contribution.tex"
competing_interests_file="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/competing-interests.tex"
acknowledgments_file="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/acknowledgements.tex"

conclusion_file="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/conclusion.tex"

# The body sections, the appendices and the supplement, in the order they appear.
# These are the files which include figures,
# so the input generation reads them too
# (a figure they already include is left out of the generated appendix figures).
section_files=(
    "${output_requirements_file}"
    "${methods_file}"
    "${results_file}"
    "${discussion_file}"
)
appendix_files=(
    "${appendices_file}"
)
supplement_files=(
    "${supplement_file}"
)
latex_metadata_file="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/metadata.toml"
replacements_file="${repo_root}/manuscripts/historical-ghg-forcing-for-cmip7/replacements.yaml"
references_bib="${repo_root}/references/references.bib"

clean_copernicus_template_filename="template_clean.tex"
copernicus_latex_template_dir="${repo_root}/copernicus-latex-package"

build_dir="${repo_root}/build/historical-ghg-forcing-for-cmip7"
# Written by the input generation, read by the compilation.
# It says which tag in the latex each figure and table replaces,
# so the paths above don't have to be repeated for the compilation.
tex_inputs_manifest_file="${build_dir}/tex-inputs.json"
# The latex of the groups of appendix figures (e.g. all the CFC-12-like gases' figures).
# Written by the input generation, inlined by the compilation (like the tables).
appendix_figures_dir="${build_dir}/appendix-figures"
# The author contributions statement.
# Written by the input generation from the authors' contributions in the metadata file,
# inlined by the compilation into the author contributions in place of its tag.
author_contributions_file="${build_dir}/author-contributions.tex"

output_pdf_dir="${repo_root}/compiled-manuscripts"
output_pdf="${output_pdf_dir}/historical-ghg-forcing-for-cmip7.pdf"
output_supplement_pdf="${output_pdf_dir}/historical-ghg-forcing-for-cmip7-supplement.pdf"

mkdir -p "${output_pdf_dir}/"

# run python stuff to generate inputs
#   - caching in the python (just have user config to set the caching for each step with basic decorators)
# `${a[@]+"${a[@]}"}` rather than `"${a[@]}"` throughout:
# bash 3.2, which is what macOS ships, treats an empty array as unset
# and `set -u` then kills the script, so an empty list of gases
# would fail here rather than simply drawing no CFC-12-like figures.
cfc12_like_args=()
for cfc12_like_methods_figure_file in ${cfc12_like_methods_figure_files[@]+"${cfc12_like_methods_figure_files[@]}"}; do
    cfc12_like_args+=(--cfc12-like-methods-figure-file "${cfc12_like_methods_figure_file}")
done
for cfc12_like_methods_appendix_figure_file in ${cfc12_like_methods_appendix_figure_files[@]+"${cfc12_like_methods_appendix_figure_files[@]}"}; do
    cfc12_like_args+=(--cfc12-like-methods-appendix-figure-file "${cfc12_like_methods_appendix_figure_file}")
done

c4f10_like_args=()
for c4f10_like_methods_figure_file in ${c4f10_like_methods_figure_files[@]+"${c4f10_like_methods_figure_files[@]}"}; do
    c4f10_like_args+=(--c4f10-like-methods-figure-file "${c4f10_like_methods_figure_file}")
done

results_args=()
for results_figure_file in ${results_figure_files[@]+"${results_figure_files[@]}"}; do
    results_args+=(--results-figure-file "${results_figure_file}")
done

section_args=()
manuscript_file_args=()
for section_file in "${section_files[@]}"; do
    section_args+=(--section "${section_file}")
    manuscript_file_args+=(--manuscript-file "${section_file}")
done

appendix_args=()
for appendix_file in "${appendix_files[@]}"; do
    appendix_args+=(--appendix "${appendix_file}")
    manuscript_file_args+=(--manuscript-file "${appendix_file}")
done

supplement_args=()
for supplement_file in "${supplement_files[@]}"; do
    supplement_args+=(--supplement "${supplement_file}")
    manuscript_file_args+=(--manuscript-file "${supplement_file}")
done

uv run python "${script_dir}/historical-ghg-forcing-for-cmip7/generate-tex-inputs.py" \
    --co2-methods-figure-file "${co2_methods_figure_file}" \
    --ch4-methods-figure-file "${ch4_methods_figure_file}" \
    --n2o-methods-figure-file "${n2o_methods_figure_file}" \
    --co2-methods-appendix-figure-file "${co2_methods_appendix_figure_file}" \
    --ch4-methods-appendix-figure-file "${ch4_methods_appendix_figure_file}" \
    --n2o-methods-appendix-figure-file "${n2o_methods_appendix_figure_file}" \
    --c8f18-methods-figure-file "${c8f18_methods_figure_file}" \
    --cfc12-like-obs-network-sources-list-file "${cfc12_like_obs_network_sources_list_file}" \
    --cfc12-like-per-gas-table-file "${cfc12_like_per_gas_table_file}" \
    --input-data-references-tables-file "${input_data_references_tables_file}" \
    --metadata-file "${latex_metadata_file}" \
    --author-contributions-file "${author_contributions_file}" \
    ${cfc12_like_args[@]+"${cfc12_like_args[@]}"} \
    ${c4f10_like_args[@]+"${c4f10_like_args[@]}"} \
    ${results_args[@]+"${results_args[@]}"} \
    "${manuscript_file_args[@]}" \
    --appendix-figures-dir "${appendix_figures_dir}" \
    --tex-inputs-manifest-file "${tex_inputs_manifest_file}" \
    --bundle-dir "${zenodo_bundle_dir}" \
    --original-run-notebooks-dir "${original_run_notebooks_dir}"
# --force-rerun \

# create pdf or dump out to a single text file (that can then be dumped onto google docs, maybe easiest to do this with AI)
#   - caching here would be cool based on changes to the input hashes or content excluding comments, but likely overkill for many steps
uv run python "${script_dir}/compile-gmd-template-based-latex.py" \
    --abstract "${abstract_file}" \
    --introduction "${introduction_file}" \
    "${section_args[@]}" \
    --tex-inputs-manifest "${tex_inputs_manifest_file}" \
    --conclusion "${conclusion_file}" \
    "${appendix_args[@]}" \
    "${supplement_args[@]}" \
    --supplement-output "${output_supplement_pdf}" \
    --code-and-data-availability "${code_and_data_availability_file}" \
    --author-contribution "${author_contribution_file}" \
    --competing-interests "${competing_interests_file}" \
    --acknowledgements "${acknowledgments_file}" \
    --replacements "${replacements_file}" \
    --metadata "${latex_metadata_file}" \
    --references-bib-file "${references_bib}" \
    --copernicus-template-dir "${copernicus_latex_template_dir}" \
    --clean-copernicus-template-filename "${clean_copernicus_template_filename}" \
    --build-dir "${build_dir}" \
    --bundle-dir "${zenodo_bundle_dir}" \
    --output "${output_pdf}"
# --no-check-values
# --extra "${methods_subfile}" \

echo "Output file is in ${output_pdf}"
echo "Supplement output file is in ${output_supplement_pdf}"

# Export to Word, for review in Google Docs
# Uses the numbering from the latex build above, so must come after it.
output_docx="${output_pdf_dir}/historical-ghg-forcing-for-cmip7.docx"
uv run python "${script_dir}/export-latex-to-docx.py" \
    --latex-main "${build_dir}/latex/main.tex" \
    --work-dir "${build_dir}/docx" \
    --output "${output_docx}"

echo "Word file is in ${output_docx}"

output_supplement_docx="${output_pdf_dir}/historical-ghg-forcing-for-cmip7-supplement.docx"
uv run python "${script_dir}/export-latex-to-docx.py" \
    --latex-main "${build_dir}/latex-supplement/supplement.tex" \
    --work-dir "${build_dir}/docx-supplement" \
    --output "${output_supplement_docx}"

echo "Supplement Word file is in ${output_supplement_docx}"
