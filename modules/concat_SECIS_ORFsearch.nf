process concat_SECIS_ORFsearch {
    tag "Concatenating SECIS and ORFsearch results"
    label 'python'
    memory '4GB'
     
    input:
    path merged_secis_gff
    path filtered_secis
    path orfsearch_result
    

    output:
    path "ORFsearch_SECIS.result"

    script:
    """
    # Python script to concatenate the results 
    add_SECIS_annotation.py \\
        --ORFsearch ${orfsearch_result} \\
        --all_secis ${merged_secis_gff} \\
        --filtered_secis ${filtered_secis} \\
        --output ORFsearch_SECIS.result
    """
}