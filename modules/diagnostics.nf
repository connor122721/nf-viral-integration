// modules/diagnostics.nf
//
// Reporting steps: one HTML per sample, plus one project-wide HTML.
//
// Everything here is read-only with respect to the analysis -- it summarises
// files the pipeline has already produced, so it can never change a result.
// Inputs are staged through channels (never read back out of params.outdir),
// because these processes run in containers that only have the work directory
// bound.
//
// Optional inputs arrive as empty placeholders from assets/ when a sample has
// no viral reads. They are deliberately named so they match none of the
// report's globs, so the report sees them as absent and renders the
// corresponding section as a short note.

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
        #
        # For a sample where no best reference was found this is the empty
        # placeholder, and readlen_hist.sh then reports n_reads 0 rather than
        # the sample dropping out of the reports entirely.
        bash ${readlen_script} ${sample_id_i} hiv ${unmasked_fa} fasta \\
            >> ${sample_id_i}.readlen.tsv
        """
}

// Per-sample HTML. Runs for every sample that produced reads, whether or not
// any viral integration was found, so a negative result is still reported.
// Only this sample's files are staged, so the report's globs pick up exactly
// one sample and nothing has to be filtered by name.
process DIAGNOSTIC_SAMPLE_REPORT {
    tag "${sample_id}"
    publishDir "${params.outdir}/final_results/${sample_id}", mode: 'copy'
    container params.container_R

    input:
        tuple val(sample_id), path(readlen_tsv), path(mapping_comparison), path(annotated_csv)
        path diagnostics_script

    output:
        tuple val(sample_id), path("*.html"), emit: html
        path "*.png", optional: true

    script:
        def sample_id_i = sample_id.toString().replaceAll(/\.(fastq|fq)(\.gz)?$/, '')
        """
        Rscript ${diagnostics_script} \\
            --indir . \\
            --sample '${sample_id_i}' \\
            --out ${sample_id_i}_diagnostics.html
        """
}

// Project-wide HTML. Runs once, after every sample has been annotated.
process DIAGNOSTIC_REPORT {
    publishDir "${params.outdir}/final_results", mode: 'copy'
    container params.container_R

    input:
        path annotated_csvs
        path readlen_tsvs
        path mapping_comparisons
        path diagnostics_script

    output:
        path "*.html", emit: html
        path "*_all_samples_annotated.csv", emit: db, optional: true
        path "*.png", optional: true

    script:
        // run_name is free text, so a filesystem-safe copy is used for the
        // output filename while the original is kept for the report heading.
        def run_title = (params.run_name ?: 'viral_integration_run').toString().trim()
        def run_slug  = run_title.replaceAll(/[^A-Za-z0-9._-]+/, '_')
        """
        Rscript ${diagnostics_script} \\
            --indir . \\
            --run_name '${run_title.replace("'", "")}' \\
            --db ${run_slug}_all_samples_annotated.csv \\
            --out ${run_slug}_diagnostics.html
        """
}
