#!/bin/bash
 # This contains a history of scripts used to run SPLASH for the mouse_TSC_splash_v1 experiment.


~/Genomics/Tools/stage_SRA.sh sra_mm9_SC.txt s3://jaimemain/PublicData/mm9_SC/

~/Genomics/Tools/splash_create_sample_sheet.sh .

splash_plus --n_most_freq_targets 5  --n_threads_stage_1 8 --kmc_max_mem_GB 12 --n_threads_stage_2 64  --dump_sample_anchor_target_count_txt --dump_sample_anchor_target_count_binary --with_effect_size_cts --with_pval_asymp_opt sample_sheet.txt
~/Genomics/Tools/Splash_tools/splash_plus_stage0.py --n_most_freq_targets 5  --n_threads_stage_1 8 --kmc_max_mem_GB 12 --n_threads_stage_2 64  --dump_sample_anchor_target_count_txt --dump_sample_anchor_target_count_binary --with_effect_size_cts --with_pval_asymp_opt sample_sheet.txt
~/Genomics/Tools/Splash_tools/splash_plus_stage1.py --n_most_freq_targets 5  --n_threads_stage_1 8 --kmc_max_mem_GB 12 --n_threads_stage_2 64  --dump_sample_anchor_target_count_txt --dump_sample_anchor_target_count_binary --with_effect_size_cts --with_pval_asymp_opt sample_sheet.txt --random_hex 723bb4a24db3462f986e43eaf2a66cea
~/Genomics/Tools/Splash_tools/splash_plus_stage2.py --n_most_freq_targets 5  --n_threads_stage_1 8 --kmc_max_mem_GB 12 --n_threads_stage_2 64  --dump_sample_anchor_target_count_txt --dump_sample_anchor_target_count_binary --with_effect_size_cts --with_pval_asymp_opt sample_sheet.txt
~/Genomics/Tools/Splash_tools/splash_plus_stage3.py --n_most_freq_targets 5  --n_threads_stage_1 8 --kmc_max_mem_GB 12 --n_threads_stage_2 64  --dump_sample_anchor_target_count_txt --dump_sample_anchor_target_count_binary --with_effect_size_cts --with_pval_asymp_opt sample_sheet.txt



~/Genomics/Tools/Splash_tools/splash_plus_stage2.py --n_most_freq_targets 5 --n_threads_stage_1 8 --kmc_max_mem_GB 12 --n_threads_stage_2 64 --dump_sample_anchor_target_count_binary --with_effect_size_cts --with_pval_asymp_opt sample_sheet.txt --random_hex 59aafa6f0a4845abbbc3f89cd0a854bc











# execute extendor test



# Rscript \
#     ../splash_extendor.R \
#     ~/Genomics/Projects/mouse_splash/mouse_TSC_splash_v1/extendor_test/ \
#     ~/Genomics/Projects/mouse_splash/mouse_TSC_splash_v1/reduced_result.after_correction.scores.tsv \
#     0.2 \
#     10 \
#     /usr/local/bin/STAR \
#     /usr/local/bin/samtools \
#     /usr/local/bin/bedtools \
#     /usr/bin/bowtie2 \
#     ~/Data/Reference/mm39/STAR_index_files/ \
#     ~/Data/Reference/mm39/Bowtie_index_files/ \
#     ~/Data/Reference/univec/Bowtie_index_files/ \
#     ~/Data/Reference/mm39/mm39_mouse_known_splice_sites.txt \
#     ~/Data/Reference/mm39/mm39_mouse_exon_coordinates.bed 


python \
    ~/Genomics/Tools/Splash_tools/splash_extendor.py \
    /home/ubuntu/Genomics/Projects/mouse_splash/mouse_test_example/result.after_correction.scores.tsv \
    --effect_size_cutoff 0.2 \
    --num_samples_cutoff 10 \
    --annotated_splice_juncs_file ~/Data/Reference/mm39/mm39_mouse_known_splice_sites.txt \
    --annotated_exon_boundaries_file ~/Data/Reference/mm39/mm39_mouse_exon_coordinates.bed \
    --gene_coords_file ~/Data/Reference/mm39/mm39_genes.bed 
