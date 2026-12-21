/*
 * STEP - RENDER_QC_REPORT
 *
 * Render the ampseqQC HTML report and write filtered allele tables.
 */

process RENDER_QC_REPORT {

  label 'process_low'
  conda 'envs/qc-report-env.yml'

  publishDir(
    path: "${params.outDIR}",
    mode: 'copy',
    pattern: "qc/*"
  )
  publishDir(
    path: "${params.outDIR}",
    mode: 'copy',
    pattern: "filtered/*"
  )

  input:
  path manifest
  path sample_coverage
  path amplicon_coverage
  path alleledata
  path alleledata_collapsed
  path amplicon_info
  path resmarker_table
  path resmarker_microhaplotype_table

  output:
  path "qc/QC_report.html", emit: report
  path "qc/*", emit: qc_outputs
  path "filtered/*", emit: filtered_outputs

  script:
  def standardise_sample_name = params.qc_standardise_sample_name
  def filter_wsaf = params.qc_filter_wsaf_final_allele_table
  """
  mkdir -p results/panel_information results/resistance_marker_module qc filtered

  cp ${sample_coverage} results/sample_coverage.txt
  cp ${amplicon_coverage} results/amplicon_coverage.txt
  cp ${alleledata} results/allele_data.txt
  cp ${alleledata_collapsed} results/allele_data_collapsed.txt
  cp ${amplicon_info} results/panel_information/amplicon_info.tsv

  if [ -s "${resmarker_table}" ] && [ "${resmarker_table}" != "NO_RESMARKERS" ]; then
    cp ${resmarker_table} results/resistance_marker_module/resmarker_table.txt
  fi
  if [ -s "${resmarker_microhaplotype_table}" ] && [ "${resmarker_microhaplotype_table}" != "NO_MICROHAPS" ]; then
    cp ${resmarker_microhaplotype_table} results/resistance_marker_module/resmarker_microhaplotype_table.txt
  fi

  Rscript ${projectDir}/bin/render_qc_report.R \\
    --results-dir results \\
    --manifest ${manifest} \\
    --qc-dir qc \\
    --filtered-dir filtered \\
    --amplicon-info results/panel_information/amplicon_info.tsv \\
    --standardise-sample-name ${standardise_sample_name} \\
    --read-threshold ${params.qc_read_threshold} \\
    --read-filter ${params.qc_read_filter} \\
    --af-filter ${params.qc_af_filter} \\
    --negative-control-read-threshold ${params.qc_negative_control_read_threshold} \\
    --reprep-threshold ${params.qc_reprep_threshold} \\
    --repool-threshold ${params.qc_repool_threshold} \\
    --allele-col ${params.qc_allele_col} \\
    --long-target-threshold ${params.qc_long_target_threshold} \\
    --filter-wsaf-final-allele-table ${filter_wsaf}
  """
}
