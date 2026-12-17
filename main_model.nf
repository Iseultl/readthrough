#!/usr/bin/env nextflow

// Enable DSL2
nextflow.enable.dsl = 2

// Print help message if no parameters are provided
def printHelp() {
    log.info """
    Selenoprotein Hunter Pipeline with integrated geneid training
    =============
    
    Usage:
        nextflow run main_model.nf --species_taxid <taxid> --species_name <name> --annotation_url <url> --fasta_url <url> [options]
    
    Mandatory arguments:
            --species_taxid <taxid>  Taxonomic ID of the species
            --species_name <name>    Species name (for labeling)
            --annotation_url <url>   URL to the genome GFF/GTF annotation file
            --fasta_url <url>        URL to the genome FASTA file

    Optional arguments:
      --output_dir <dir>       Output directory (default: results)
      --max_cpus <int>         Maximum number of CPUs (default: 4)
      --max_memory <mem>       Maximum memory (default: 8GB)
      --geneid_param <file>    Path to geneid parameter file
      --debug                  Enable debug mode (default: false)
    """
    exit 0
}

// Print pipeline header
def printHeader() {
    log.info """
    ========================================
     Selenoprotein Hunter Pipeline - Nextflow Pipeline
    ========================================
    Input TaxID:  ${params.species_taxid}
    Input Species:  ${params.species_name}
    Annotation URL: ${params.annotation_url}
    FASTA URL: ${params.fasta_url}
    Output dir:  ${params.output_dir}
    CPU's:       ${params.max_cpus}
    Memory:      ${params.max_memory}
    ========================================
    """
}

// Workflow completion message
def workflowCompletionMessage() {
    log.info """
    ========================================
    Pipeline completed successfully!
    Results are in: ${params.output_dir}
    ========================================
    """
}

// Unique transcript ids of the input annotation, mapped to their scaffold
def readInputTranscripts(annotation) {
    def seqidById = [:]
    annotation.eachLine { line ->
        def f = line.startsWith('#') ? [] : line.split('\t')
        if (f.size() >= 9) {
            def ids = []
            def gtfId = f[8] =~ /transcript_id "([^"]+)"/
            if (gtfId.find()) {
                ids << gtfId.group(1)
            } else if (f[2] in ['transcript', 'mRNA', 'mrna']) {
                def gffId = f[8] =~ /(?:^|;)\s*ID=([^;]+)/
                if (gffId.find()) ids << gffId.group(1)
            } else if (f[2] == 'exon') {
                def parent = f[8] =~ /(?:^|;)\s*Parent=([^;]+)/
                if (parent.find()) ids.addAll(parent.group(1).split(','))
            }
            ids.each { id -> if (!seqidById.containsKey(id)) seqidById[id] = f[0] }
        }
    }
    return seqidById
}

// Unique values of the transcript_name column of the final table (csv or tsv)
def readFinalTranscripts(table) {
    def ids = new HashSet()
    def sep = ','
    def col = 0
    table.eachLine { line, n ->
        if (n == 1) {
            sep = line.contains('\t') ? '\t' : ','
            col = Math.max(line.split(sep, -1).collect { it.replace('"', '') }.indexOf('transcript_name'), 0)
        } else if (line) {
            def f = line.split(sep, -1)
            if (f.size() > col) ids << f[col].replace('"', '')
        }
    }
    return ids
}

// Per-transcript facts from the gffread fasta, mirroring recode_any_TGA.py:
// longer than the limit -> skipped, else case-sensitive search for "TGA"
def gffreadStats(fastas, limit) {
    return fastas
        .splitFasta(record: [id: true, seqString: true])
        .reduce([ids: new HashSet(), tooLong: new HashSet(), noTga: new HashSet()]) { acc, r ->
            acc.ids << r.id
            if (r.seqString.length() > limit) acc.tooLong << r.id
            else if (!r.seqString.contains('TGA')) acc.noTga << r.id
            acc
        }
}

def accountingRow(label, value) {
    return String.format('    %-52s %,10d', label, value)
}

// Transcript count summary; fastaScaffolds is null when every scaffold has sequence
def transcriptAccountingMessage(inputs, gffread, finalIds, fastaScaffolds, limit) {
    def noFasta = fastaScaffolds == null ? 0 : inputs.count { _id, seqid -> !(seqid in fastaScaffolds) }
    def lostAtGffread = inputs.size() - gffread.ids.size()
    def missing = gffread.ids.findAll { !(it in finalIds) }
    def missingTooLong = missing.count { it in gffread.tooLong }
    def missingNoTga = missing.count { it in gffread.noTga }
    def lines = [
        '    ========================================',
        '    Transcript accounting',
        '    ========================================',
        accountingRow('Input transcripts:', inputs.size()),
        accountingRow('Lost before/at gffread:', lostAtGffread)
    ]
    if (fastaScaffolds != null) lines << accountingRow('   on scaffolds with no genome FASTA:', noFasta)
    lines += [
        accountingRow('   dropped by gffread (other/malformed):', lostAtGffread - noFasta),
        accountingRow('Output by gffread:', gffread.ids.size()),
        accountingRow('Missing from final table:', missing.size()),
        accountingRow("   longer than recode limit (${limit} bp):", missingTooLong),
        accountingRow('   no TGA in sequence:', missingNoTga),
        accountingRow('   other (has TGA, lost after geneid):', missing.size() - missingTooLong - missingNoTga),
        accountingRow('No-TGA transcripts that DID reach final table:', gffread.noTga.count { it in finalIds }),
        accountingRow('Final table transcripts:', finalIds.size()),
        accountingRow('   of which not in gffread output:', finalIds.count { !(it in gffread.ids) }),
        '    ========================================'
    ]
    return '\n' + lines.join('\n') + '\n'
}


// Load modules
include { DOWNLOAD_TAXID } from './modules/download_taxid'
include { UNZIP_IF_NEEDED } from './modules/handle_zipped_input'
include { AGAT_GFF2GTF } from './modules/agat_gff2gtf'
include { AGAT_SPLITGFF } from './modules/agat_splitgff'
include { CLEAN_GTF } from './modules/clean_gtf'
include { CLEAN_GTF as CLEAN_SPLIT_GTF } from './modules/clean_gtf'
include { RELOCATE_TRANSCRIPTS } from './modules/relocate_transcripts'
include { SPLITFASTA } from './modules/splitfasta'
include { GFFREAD } from './modules/gffread'
include { RECODE_TGA } from './modules/recode_tga'
include { SPLIT_IF_TOO_LARGE } from './modules/split_if_too_large'
include { RUN_GENEID_ORIGINAL } from './modules/run_geneid_original'
include { CONCAT_SUMMARY_RESULTS } from './modules/concat_summary_results'
include { SELECT_INTERESTING } from './modules/select_interesting'
include { GET_ORIGINAL_PREDICTIONS } from './modules/get_original_predictions'
include { CREATE_SUMMARY_TABLE } from './modules/create_summary_table'
include { FILTER_FINAL_TABLE } from './modules/filter_final_table'
include { EXTRACT_SEQUENCE_LOGOS } from './modules/extract_sequence_logos'
include { SECISSEARCH } from './modules/secissearch'
include { FILTER_SECIS } from './modules/filter_secis'
include { COMBINE_ORFSECIS } from './modules/combine_orfsecis'
include { FILTER_FOR_SECISSEARCH } from './modules/filter_for_secissearch'
include { CREATE_PARAM_FILE } from './modules/create_param_file'


// Helper function to extract chromosome name (without extension)
def get_chr_name(file) {
    return file.getBaseName().replaceFirst(/\.fa$|\.gtf$/, '')
}

workflow {
    params.help = params.help ?: false
    params.output_dir = params.output_dir ?: 'results'
    params.max_cpus = params.max_cpus ?: 4
    params.max_memory = params.max_memory ?: '8GB'

    if (params.help) {
        printHelp()
        return
    }
    printHeader()

    // Step 1: Download genome files based on taxid
    downloaded_files = DOWNLOAD_TAXID(params.species_taxid, params.annotation_url, params.fasta_url)

    // Step 2: Run AGAT_GFF2GTF in parallel to standardise each GFF file 
    gtf_files_ch = AGAT_GFF2GTF(downloaded_files.gff)
    
    // Create a channel of cleaned GTF files for downstream processing
    cleaned_gtf_ch = CLEAN_GTF(gtf_files_ch.gtf_file)

    // Create a param file 
    param_file = CREATE_PARAM_FILE(downloaded_files.fasta, cleaned_gtf_ch.cleaned_gtf, params.species_name)

    // Step 3: Split the GTF files
    split_gtf_ch = AGAT_SPLITGFF(cleaned_gtf_ch.cleaned_gtf)

    // Step 4: Clean the split GTF files
    final_cleaned_gtf_ch = CLEAN_SPLIT_GTF(split_gtf_ch.gff_files)
    // Step 5: Now pass the paired channel to GFFREAD
    gffread_outputs = GFFREAD(final_cleaned_gtf_ch.cleaned_gtf, downloaded_files.fasta)

    // Step 6: Create relocated to transcript gff 
    relocated_gtf = RELOCATE_TRANSCRIPTS(final_cleaned_gtf_ch.cleaned_gtf).relocated_gtf
    relocated_gtf_val = relocated_gtf.first()
    
    // Step 7. Recode all transcripts 
    def recode_limit = 100000
    recoded_transcripts = RECODE_TGA(gffread_outputs.transcripts, recode_limit)

    // Step 8. Split recoded transcripts if too large
    split_transcripts_ch = SPLIT_IF_TOO_LARGE(recoded_transcripts).split_fasta.flatten()
     
    // Step 9: Run geneid on all the transcript sequences 
    geneid_results_ch = RUN_GENEID_ORIGINAL(split_transcripts_ch, param_file.param_file).geneid_results 
    // Step 14 & 15: Process original and recoded predictions
    interesting_predictions = SELECT_INTERESTING(geneid_results_ch).interesting_predictions
    original_predictions = GET_ORIGINAL_PREDICTIONS(geneid_results_ch).original_predictions
    
    // Combine the channels based on the scaffold ID
    combined_predictions = interesting_predictions.combine(original_predictions, by: 0)
    
    // Step 16: Final Output - Pass the combined channel to the summary table process
    summary_tables = CREATE_SUMMARY_TABLE(combined_predictions, relocated_gtf_val)

    result = summary_tables.summary_table.collectFile(name: 'ORFsearch.filter')
    
    // Step 17: Filter final table to handle the duplicates from split_if_too_large
    ORFsearch_result = FILTER_FINAL_TABLE(result)

    // Step 18: Extract sequences for logos
    extracted_sequences = EXTRACT_SEQUENCE_LOGOS(ORFsearch_result, gffread_outputs.gffread_dir, params.species_name)

    // Step 19: Run SECISearch on the transcripts
    filtered_transcripts = FILTER_FOR_SECISSEARCH(gffread_outputs.transcripts).split_for_secissearch.flatten()
    secissearch_results = SECISSEARCH(filtered_transcripts)
    merged_secis_gff = secissearch_results.collectFile(name: 'all_secis_combined.gff')

    // Step 20: Filter SECISearch results
    filtered_secis = FILTER_SECIS(merged_secis_gff)

    // Step 21: Combine ORFsearch results with filtered SECISearch results
    ORFsearch_result = COMBINE_ORFSECIS(ORFsearch_result, merged_secis_gff, filtered_secis, params.species_name)

    // Log how many transcripts reach each stage and why the rest were lost
    downloaded_files.gff.map { readInputTranscripts(it) }
        .combine(gffreadStats(gffread_outputs.transcripts, recode_limit))
        .combine(ORFsearch_result.map { [ids: readFinalTranscripts(it)] })
        .subscribe { inputs, gff, fin ->
            log.info transcriptAccountingMessage(inputs, gff, fin.ids, null, recode_limit)
        }

    workflowCompletionMessage()
}


