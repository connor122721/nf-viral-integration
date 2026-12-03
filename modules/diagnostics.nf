// modules/diagnostics.nf
//
// Final reporting step: a single project-wide HTML with run diagnostics.
//
// Everything here is read-only with respect to the analysis -- it summarises
// files the pipeline has already produced, so it can never change a result.
// Inputs are staged through channels (never read back out of params.outdir),
// because these processes run in containers that only have the work directory
// bound.

// Read-length histogram for one sample: all input reads, and the reads that
// hit the viral panel. Binned by readlen_hist.sh so a multi-GB FASTQ still
// produces only a few dozen rows.
process DIAGNOSTIC_READ_STATS {
    tag "${sample_id}"
    container params.container

    input:
        tuple val(sample_id), path(raw_reads), path(unmasked_fa)
        path readlen_script

    output:
        tuple val(sample_id), path("*.readlen.tsv"), emit: tsv

    script:
        def sample_id_i = sample_id.toString().replaceAll(/\.(fastq|fq)(\.gz)?$/, '')
        """
        bash ${readlen_script} ${sample_id_i} raw ${raw_reads} fastq \\
            > ${sample_id_i}.readlen.tsv

        # The final unmasked FASTA holds one record per viral-hit read, at the
        # full read length (non-viral bases are N), so record length is the
        # whole-read length of a viral-positive read.
        bash ${readlen_script} ${sample_id_i} hiv ${unmasked_fa} fasta \\
            >> ${sample_id_i}.readlen.tsv
        """
}

// Project-wide HTML report. Runs once, after every sample has been annotated.
process DIAGNOSTIC_REPORT {
    publishDir "${params.outdir}/06_diagnostics", mode: 'copy'
    container params.container_R

    input:
        path annotated_csvs
        path readlen_tsvs
        path mapping_comparisons
        path diagnostics_script

    output:
        path "*.html", emit: html

    script:
        // run_name is free text, so a filesystem-safe copy is used for the
        // output filename while the original is kept for the report heading.
        def run_title = (params.run_name ?: 'viral_integration_run').toString().trim()
        def run_slug  = run_title.replaceAll(/[^A-Za-z0-9._-]+/, '_')
        """
        Rscript ${diagnostics_script} \\
            --indir . \\
            --run_name '${run_title.replace("'", "")}' \\
            --out ${run_slug}_diagnostics.html
        """
}
