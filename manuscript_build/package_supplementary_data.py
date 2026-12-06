from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile


ROOT = Path(__file__).resolve().parents[2]
FILES = {
    'Cox_models_TCGA.tsv': 'Results/round04/T1/Cox_models.tsv',
    'Cox_model_flow_TCGA.tsv': 'Results/round04/T1/sample_flow.tsv',
    'Paired_Cox_REML.tsv': 'Results/round04/T1/paired_random_effects.tsv',
    'Paired_Cox_all_estimable.tsv': 'Results/round04/T1/all_estimable_meta_sensitivity.tsv',
    'Cox_signed_input_sensitivity.tsv': 'Results/round04/T1/signed_input_gate_sensitivity.tsv',
    'Historical_Senbabaoglu_score_agreement.tsv': 'Results/three_cohorts/Sen2016/score_agreement.tsv',
    'SATO_time_varying_OS.tsv': 'Results/three_cohorts/Sen2016/sato_time_varying.tsv',
    'IMmotion150_time_varying_PFS.tsv': 'Results/IMmotion150/PFS_time_varying.tsv',
    'Matched_Wu_phenotype_tracking.tsv': 'Results/three_cohorts/Wu/paired_difference.tsv',
    'Paired_tracking_original_cohorts.tsv': 'Results/round04/T4/paired_differences.tsv',
    'Paired_tracking_pooled.tsv': 'Results/round04/T4/pooled.tsv',
    'External_lineage_controls.tsv': 'Results/round06/P1/positive_controls.tsv',
    'Reference_coverage_diagnostic.tsv': 'Results/round06/P2/coverage_diagnostic/signature_medians.tsv',
    'Reference_state_sensitivity.tsv': 'Results/round06/P2/cluster_comparison.tsv',
}

output = ROOT / 'Manuscript' / 'Supplementary_Data_1.zip'
with ZipFile(output, 'w', compression=ZIP_DEFLATED) as archive:
    description = [
        'Supplementary Data 1. Historical reconstructions and model and coverage diagnostics',
        '',
        'The tab-separated files preserve the original analysis outputs. The control file retains',
        'the original study-design labels for reproducing the protocol decision. The plotted',
        'continuous estimates and native-composition counts are in the separate Figure 7 Source Data.',
        '',
        'File\tProject analysis output',
    ]
    for filename, source in FILES.items():
        archive.write(ROOT / source, filename)
        description.append(f'{filename}\t{source}')
    archive.writestr('README.txt', '\n'.join(description) + '\n')
