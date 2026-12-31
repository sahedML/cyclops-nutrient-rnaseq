# Cyclops nutrient RNA-seq

Cyclops transcriptomes from the nutrient experiment. Includes transcript quantification, differential expression and functional summaries.

## Using these scripts

Data and external reference files are excluded. Check input paths, software dependencies and computing environment in each script before running it. The list below is a file index and does not specify execution order.

## Scripts

- `scripts/2. trimming/run_trimming.sh`
- `scripts/3. de_novo_assembly/01. spades_denovo.sh`
- `scripts/4. salmon/02. salmon_index.sh`
- `scripts/4. salmon/04. salmon_quant_array.sh`
- `scripts/4. salmon/06. salmon_summary.sh`
- `scripts/4. salmon/08. merge_salmon_counts.py`
- `scripts/5. DGE/3. DGE_cyclop.py`
- `scripts/6. primary_functional_screening/2. BLASTP_results/6. create_cyclops_master_annotation_fixed.py`
- `scripts/6. primary_functional_screening/3. functional_families/05_build_cyclops_nutrient_master.py`
- `scripts/6. primary_functional_screening/3. functional_families/2. Cyclops_functional_families_script.py`
- `scripts/7. find_P_dominant_proteins/2. screen_cyclops_phosphorus_related_proteins.py`
- `scripts/heatmap/4. Cyclops_nutrient_heatmap.py`
