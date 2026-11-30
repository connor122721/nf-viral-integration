#!/bin/env nextflow
nextflow.enable.dsl = 2

// ============================================================================
// Annotate integrations and generate a per-sample HTML report
// ============================================================================
process INTEGRATION_ANNOTATE {
    tag "${sample_id}"
    publishDir "${params.outdir}/final_results/${sample_id}", mode: 'copy'
    container params.container_R

    input:
        tuple val(sample_id), path(viral_fasta), path(unmasked_fa), path(host_flanks), path(input_sam),
              path(mapping_comparison), path(masked_fa)
        path clone_calling_script
        path annotate_script
        path blast_script
        path sample_report_script
        path gtf
	    path repeats

    output:
        tuple val(sample_id), path("*annotated.csv"), emit: csv_ann
        path("*mapping_comparison.txt"), optional: true
        path("logs_intermediates/")
        path("blast_output/")
        path("fastas/")

    script:
        def sample_id_i = sample_id.replaceAll(/.gz$/, '').replaceAll(/.fastq$/, '')
        def report_genome = params.report_genome ?: 't2t'
        """
        reference_name=\$(head -n1 ${viral_fasta} | cut -f1 -d" " | sed 's/>//g' | rev  | cut -f1 -d"." | rev )
        ref_name=\$(head -n1 ${viral_fasta} | cut -f1 -d" " | sed 's/>//g' )

        samtools view ${input_sam} -b > tmp_working.bam
        samtools index tmp_working.bam
        
        # Run Perl script for clone-calling
        perl ${clone_calling_script} \\
            tmp_working.bam \\
            \${ref_name} \\
            ${sample_id_i} \\
            ${unmasked_fa}

        # 1. BLAST viral genes -----------------------------------------------
        mkdir -p ${projectDir}/tmp

        perl ${blast_script} \\
            --prefix ${projectDir} \\
            --in ${unmasked_fa} \\
            --virus HIV \\
            --reference \${reference_name}* \\
            --out ${sample_id_i}.viral.txt
        
        # Strip the strand suffix mask.py/unmask.py append to each FASTA header
        # ('<readname>/0' forward, '<readname>/1' reverse). parseSAM keys the
        # master frame on the bare BAM QNAME, so the suffix has to come off or
        # the merge below matches nothing. Platform agnostic: PacBio names end
        # '.../ccs/0', ONT names are a bare UUID + '/0'.
        sed 's/\t/,/g' ${sample_id_i}.viral.txt > ${sample_id_i}.viral.csv
        sed -E 's#^([^,]+)/[01],#\\1,#' ${sample_id_i}.viral.csv > ${sample_id_i}.viral_tmp.csv
        sed -i 's/CCS_READ_ID/READ/g' ${sample_id_i}.viral_tmp.csv

        # 2. PROPER MERGE
        Rscript ${projectDir}/bin/merge_annotated_viral.R \\
            --annotated *_MasterOfMasterFrame.tsv \\
            --viral ${sample_id_i}.viral_tmp.csv \\
            --annot_key_col 1 \\
            --viral_key_col 1 \\
            --out ${sample_id_i}.combined.csv

        # Annotate with gtf/repeatmasker
        Rscript ${annotate_script} \\
            ${sample_id_i}.combined.csv \\
            ${gtf} \\
            ${repeats}/*bed.gz \\
            ${sample_id_i}.annotated.csv

        # Move over intermediates/log files and PNGs to respective folders.
        #
        # Anything this process needs should arrive as a staged input, not be
        # read back out of params.outdir: this process runs in a container that
        # only has the work directory bound, so an --outdir outside the work
        # tree is invisible here even though the files exist on the host. That
        # is why the mapping comparison and final FASTAs are now inputs.
        #
        # params.outdir is also already absolute (the default is
        # "\${projectDir}/output", and --outdir is passed as a full path), so it
        # must never be prefixed with projectDir again.
        #
        # What is left below is report housekeeping, not analysis output, so a
        # missing file must not throw away a finished sample. Each is guarded:
        # an unmatched glob is passed through literally and skipped by [ -e ].
        ref_sel="${params.outdir}/01_reference_selection/${sample_id_i}"
        mkdir -p logs_intermediates/ blast_output/ fastas/

        stage_if_present() {
            op=\$1; dest=\$2; shift 2
            for f in "\$@"; do
                if [ -e "\$f" ]; then
                    "\$op" "\$f" "\$dest"/
                else
                    echo "[INTEGRATION_ANNOTATE] skipped (not found): \$f" >&2
                fi
            done
        }

        # The mapping comparison and the final FASTAs arrive as staged inputs,
        # so they are already in this directory -- do not reach into outdir for
        # them. Only the pbmarkdup/dups logs still come from there, and they are
        # skipped when outdir is not visible inside the container.
        stage_if_present cp fastas ${masked_fa} ${unmasked_fa} ${host_flanks}

        stage_if_present cp logs_intermediates \${ref_sel}/*.pbmarkdup.log
        stage_if_present cp logs_intermediates \${ref_sel}/*\${ref_name}*.dups.readnames.txt
        stage_if_present mv logs_intermediates CCS_ReadIDs*
        stage_if_present mv logs_intermediates *png
        stage_if_present mv logs_intermediates *combined.csv
        stage_if_present mv logs_intermediates *viral.txt

        # Conditionally copy output files
        if ls *_matches.fa 1> /dev/null 2>&1; then
            cp *_matches.fa blast_output/
        else 
            echo "Proviral BLAST screen did not start OR was inconclusive." > blast_output/warning_log.txt
        fi

        rm tmp*
        echo "Finished!"
        """
}

// ============================================================================
// Generate consolidated HTML report across all samples (OLD - 05.05.2026)
// ============================================================================
process CREATE_HTML_REPORT {
    publishDir "${params.outdir}/05_report", mode: 'copy'
    container params.container_R

    input:
        path combined_csvs // collected *combined.csv files from INTEGRATION_ANNOTATE
        path report_script

    output:
        path("*_report.html"), emit: html

    script:
        def run_label = params.run_name ?: "viral_integration_run"
        """
        # Stage combined CSVs into a dedicated subdirectory.
        mkdir -p results_for_report
        for f in ${combined_csvs}; do
            cp "\${f}" results_for_report/
        done

        # Copy reference-selection summary files if available
        ref_sel_dir="${params.outdir}/01_reference_selection"
        if [ -d "\${ref_sel_dir}" ]; then
            find "\${ref_sel_dir}" -name "*_mapping_comparison.txt" -exec cp {} results_for_report/ \\;
            find "\${ref_sel_dir}" -name "*_detailed_metrics.txt"   -exec cp {} results_for_report/ \\;
        fi

        # Run the project-wide report.
        Rscript ${report_script} \\
            results_for_report \\
            ${run_label} \\
            "${run_label}"
        """
}