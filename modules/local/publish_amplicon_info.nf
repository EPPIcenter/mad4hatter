/*
 * STEP - PUBLISH_AMPLICON_INFO
 *
 * Copy a user-supplied amplicon information table into the results directory.
 */

process PUBLISH_AMPLICON_INFO {

  label 'process_single'

  publishDir(
    path: "${params.outDIR}/panel_information",
    mode: 'copy'
  )

  input:
  path amplicon_info

  output:
  path "amplicon_info.tsv", emit: amplicon_info

  script:
  """
  if [ "${amplicon_info}" != "amplicon_info.tsv" ]; then
    cp ${amplicon_info} amplicon_info.tsv
  fi
  """
}
