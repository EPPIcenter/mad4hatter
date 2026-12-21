nextflow.enable.dsl = 2

workflow VALIDATE_INPUTS {

    // Check if the workflow is valid
    def allowed_workflow_names = ['qc', 'complete', 'postprocessing']
    workflow_name = params.workflow_name?.toLowerCase()

    if (!allowed_workflow_names.contains(workflow_name)) {
        log.error "Invalid workflow specified: ${params.workflow_name}. Allowed workflows are: qc, complete, postprocessing."
        exit 1
    }

    // Check pools input
    check_pools()

    // Check params based on workflow
    if (workflow_name == 'complete' || workflow_name == 'qc') {
        check_readdir_presence()
    } else if (workflow_name == 'postprocessing') {
        check_denoised_asvs_presence()
    }
    
    // Add warning if both params.refseq_fasta and params.genome are not null that params.refseq_fasta will be used
    if (params.refseq_fasta != null && params.genome != null) {
        log.warn "Both --refseq_fasta and --genome are specified. --refseq_fasta will be used and --genome will be ignored."
    }

    check_qc_report_inputs()
}

def is_true(value) {
    if (value == null) {
        return false
    }
    if (value instanceof Boolean) {
        return value
    }
    return value.toString().trim().toLowerCase() in ['true', '1', 'yes']
}

def check_qc_report_inputs() {
    if (!is_true(params.qc_report)) {
        return
    }

    def workflow_name = params.workflow_name?.toLowerCase()
    if (!(workflow_name in ['complete', 'postprocessing'])) {
        return
    }

    if (params.manifest == null) {
        log.warn "QC report is enabled but `--manifest` was not provided. The pipeline will continue and the QC report will be skipped."
        return
    }

    def manifest_file = file(params.manifest)
    if (!manifest_file.exists()) {
        log.error "Manifest file '${params.manifest}' does not exist."
        exit 1
    }

    def extension = manifest_file.name.tokenize('.').last().toLowerCase()
    if (extension in ['xls', 'xlsx']) {
        return
    }

    def header = manifest_file.withReader { reader -> reader.readLine() }
    if (header == null) {
        log.error "Manifest file '${params.manifest}' is empty."
        exit 1
    }

    def separator = header.contains('\t') ? '\t' : (header.contains(';') && !header.contains(',') ? ';' : ',')
    def columns = header.split(separator).collect { it.trim().replaceAll('^"|"$', '') }
    def required_columns = ['sample_name', 'SampleType', 'Batch', 'Column', 'Row', 'Parasitemia']
    def missing_columns = required_columns.findAll { !columns.contains(it) }
    if (missing_columns) {
        log.error "Manifest is missing required column(s): ${missing_columns.join(', ')}. Extra columns are allowed and will be kept."
        exit 1
    }
}

// Helper function to check if pools parameter is provided
def check_pools() {
    if (params.pools == null) {
        log.error "`--pools` must be specified."
        exit 1
    }

    def legacy_pools = [
        '1A': 'D1 or D1.1',
        '1B': 'R1.1',
        '2' : 'R2 or R2.1',
        '5' : 'R1 or R1.2'
    ]
    def warnings = []

    def selectedPools = params.pools.toString().split(',')
    def invalidPools = []

    // Check all pools first
    for (pool in selectedPools) {
        def trimmedPool = pool.trim()
        def paths = params.pool_options[trimmedPool]
        if (paths == null) {
            invalidPools << trimmedPool
        } else {
            legacy_pools.each { legacy, current ->
                if (trimmedPool == legacy) {
                    warnings << "You have input a legacy pool name: ${legacy}. Current name would be ${current}."
                }
            }
        }
    }

    // Report all invalid pools at once
    if (!invalidPools.isEmpty()) {
        // Using pools outside of preset in configuration is okay as long as other required files are provided.
        def workflow_name = params.workflow_name?.toLowerCase()
        
        if (workflow_name == 'qc') {
            if (params.amplicon_info == null) {
                log.error "Pools were not found in configuration: ${invalidPools.join(', ')}. `--amplicon_info` must be specified when using bespoke pools."
                exit 1
            }
        } else if (workflow_name == 'complete' || workflow_name == 'postprocessing') {
            if (params.amplicon_info == null || (params.refseq_fasta == null && params.genome == null)) {
                log.error "Pools were not found in configuration: ${invalidPools.join(', ')}. `--amplicon_info` and either `--refseq_fasta` or `--genome` must be provided when using bespoke pools."
                exit 1
            }
        } 
        
        log.warn "The following pools were not found in configuration: ${invalidPools.join(', ')}. Proceeding with bespoke pools."
        
    }

    if (!warnings.isEmpty()) {
        warnings.each { warning -> log.warn warning }
    }
}

// Helper function to check if readDIR parameter is provided
def check_readdir_presence() {
    if (params.readDIR == null) {
        log.error "`--readDIR` must be specified but is missing."
        exit 1
    }
}

// Helper function to check if denoised_asvs parameter is provided
def check_denoised_asvs_presence() {
    if (params.denoised_asvs == null) {
        log.error "`--denoised_asvs` must be specified but is missing."
        exit 1
    }
}
