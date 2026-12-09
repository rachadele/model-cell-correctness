process addParams {
    conda '/home/rschwartz/anaconda3/envs/scanpyenv'
    publishDir "${params.outdir}/params_added", mode: 'copy'

    input:
    //val pipeline_run_dir_name
    tuple val(run_name), val(params_file), val(ref_obs), val(pipeline_results)


    output:
    path "*_predicted_meta_combined.tsv", emit:  predicted_meta_combined

    script:
    ref_keys = params.ref_keys.join(' ')
    """
    python $projectDir/bin/add_params.py --run_name ${run_name}  \\
				--pipeline_results ${pipeline_results} \\
				--params_file ${params_file} \\
				--subsample ${params.subsample} \\
                --ref_keys ${ref_keys} \\
                --mapping_file ${params.mapping_file}
						
    """

}

process aggregateResults {
    conda '/home/rschwartz/anaconda3/envs/scanpyenv'
    publishDir "${params.outdir}/aggregated_results", mode: 'copy'

    input:
    path predicted_meta_combined

    output:
	path "**predicted_meta_combined.tsv", emit: aggregated_results

    script:
    """
    python $projectDir/bin/aggregate_results.py --pipeline_results ${predicted_meta_combined} \\
                                                --ref_keys ${params.ref_keys.join(' ')} \\
                                                --cutoff ${params.cutoff} \\
                                                --reference "${params.reference}"


    """

}


process plotQC {
    conda '/home/rschwartz/anaconda3/envs/scanpyenv'
    publishDir "${params.outdir}/qc_plots", mode: 'copy'

    input:
    path predicted_meta_combined

    output:
    path "multiqc/", emit: multiqc_dir

    script:
    ref_keys = params.ref_keys.join(' ')
    """
    python $projectDir/bin/plotQC.py --predicted_meta ${predicted_meta_combined} \\
                                        --ref_keys ${ref_keys} \\
                                        --cutoff ${params.cutoff}
    """
}

process model_correct {
    conda '/home/rschwartz/anaconda3/envs/scanpyenv'
    publishDir "${params.outdir}/all_cells_model", mode: 'copy'

    input:
    path predicted_meta_combined

    output:
    path "**png", emit: plots
    path "**.tsv", emit: logreg_results

    script:
    """
    python $projectDir/bin/model_correct.py --predicted_meta ${predicted_meta_combined} \\
                                             --mapping_file ${params.mapping_file} \\
                                             --ref_keys ${params.ref_keys.join(' ')} \\
                                             --cell_type all
    """
}

process per_study_effects {
    conda '/home/rschwartz/anaconda3/envs/scanpyenv'
    publishDir "${params.outdir}/per_study_effects", mode: 'copy'

    input:
    path predicted_meta_combined

    output:
    path "**png", emit: forests
    path "**.tsv", emit: per_study_tsvs

    script:
    """
    python $projectDir/bin/per_study_effects.py --predicted_meta ${predicted_meta_combined} \\
                                                --ref_keys ${params.ref_keys.join(' ')}
    """
}

process split_by_label {
    conda '/home/rschwartz/anaconda3/envs/scanpyenv'
    publishDir "${params.outdir}/split_by_label", mode: 'copy'

    input:
    path predicted_meta_combined

    output:
    path "**predicted_meta_subset.tsv", emit: predicted_meta_labels
    script:
    """
    python $projectDir/bin/split_by_label.py --predicted_meta ${predicted_meta_combined} \\
                                                --ref_keys ${params.ref_keys.join(' ')}
    """
}

process model_per_celltype {
    conda '/home/rschwartz/anaconda3/envs/scanpyenv'
    publishDir "${params.outdir}/cell_type_models/${cell_type}", mode: 'copy'

    input:
    tuple val(cell_type), path(predicted_meta_subset)

    output:
    path "**png"
    path "**_coefficients.tsv", emit: coefficients

    script:
    """
    python $projectDir/bin/model_correct.py --predicted_meta ${predicted_meta_subset} \\
                                                  --mapping_file ${params.mapping_file} \\
                                                  --ref_keys ${params.ref_keys.join(' ')} \\
                                                    --cell_type ${cell_type}
    """
}

process run_multiqc {
    conda '/home/rschwartz/anaconda3/envs/scanpyenv'
    publishDir "${params.outdir}/multiqc", mode: 'copy'

    input:
    path qc_dir

    output:
    path "multiqc_report.html"

    script:
    """
    multiqc ${qc_dir} -d --config ${params.multiqc_config}
    """
}

workflow {

    Channel
    .fromPath("${params.results}/cutoff_${params.cutoff}", type: 'dir') // Single pipeline-run dir for selected cutoff
    .map { pipeline_run_dir ->
        def pipeline_run_dirname = pipeline_run_dir.getName().toString()
        def params_file = "${pipeline_run_dir}/params.yaml"
        def ref_obs = "${pipeline_run_dir}/refs/"
        // Collect method-specific directories (scvi or seurat per params.method)
        def pipeline_results = []
        pipeline_run_dir.eachDirRecurse { dir ->
                if (dir.getName() == params.method) {
                        def dir_path = dir.toString()
                        pipeline_results << dir_path
            }
        }

        [pipeline_run_dirname, params_file, ref_obs, pipeline_results.flatten().join(' ')] // Return collected results for this pipeline_run_dir
    }

    .set { all_pipeline_results }

    // add parameters to files  addParams(all_pipeline_results) 
    addParams(all_pipeline_results)
	aggregateResults(addParams.out.predicted_meta_combined.flatten().toList())


	predicted_meta_combined = aggregateResults.out.aggregated_results

    model_correct(predicted_meta_combined)

    per_study_effects(predicted_meta_combined)

    split_by_label(predicted_meta_combined)

    split_by_label.out.predicted_meta_labels.flatMap().set { predicted_meta_labels }

    predicted_meta_labels.map { predicted_meta_subset ->
        def cell_type = predicted_meta_subset.getName().replace("_predicted_meta_subset.tsv", "")
        [cell_type, predicted_meta_subset]
    }.set { cell_type_subset }

   // model_per_celltype(cell_type_subset) 

    plotQC(predicted_meta_combined)
    run_multiqc(plotQC.out.multiqc_dir)
}