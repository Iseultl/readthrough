process orfsearch_filtering {
    tag "Filtering ORFsearch results with genomic annotations"
    label 'python'
    memory '8GB'

    input:
    path genome_gtf
    path orfsearch_result

    output:
    path "ORFsearch.result"

    script:
    """
    # Python script to filter ORFsearch results based on genomic extension tests
    orfsearch_filtering.py \\
        --genome-gtf ${genome_gtf} \\
        --orfsearch ${orfsearch_result}
    """
}
