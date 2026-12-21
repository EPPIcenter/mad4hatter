/*
 * STEP - BUILD_POSTPROC_COVERAGE
 *
 * Build coverage tables for a postprocessing-only run when demultiplex
 * coverage files are not already available.
 */

process BUILD_POSTPROC_COVERAGE {

  label 'process_single'
  conda 'envs/qc-env.yml'

  input:
  path alleledata
  path clusters
  path amplicon_info

  output:
  path "sample_coverage.txt", emit: sample_coverage
  path "amplicon_coverage.txt", emit: amplicon_coverage

  script:
  """
  Rscript ${projectDir}/bin/build_postproc_coverage.R \\
    --alleledata ${alleledata} \\
    --clusters ${clusters} \\
    --amplicon-info ${amplicon_info}
  """
}
