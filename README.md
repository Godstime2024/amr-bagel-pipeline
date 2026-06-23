# amr-bagel-pipeline

A reproducible AMR and bacteriocin detection pipeline for long-read Nanopore
rumen metagenomes. Integrates AMRFinderPlus and ABRicate (against CARD,
ResFinder, NCBI, and ARG-ANNOT) for antimicrobial resistance gene detection,
combined with BAGEL4 web submission and a local keyword screen on
Prodigal-predicted proteins for bacteriocin biosynthetic gene mining. Designed
to compare two treatment groups (default: CON vs SCFP) across the same
sample cohort, with publication-ready CON-versus-SCFP visualizations and a
plain-text summary report.

This pipeline was developed as a companion to the
[stratified-humann-coexpression](https://github.com/Godstime2024/stratified-humann-coexpression)
workflow for the resistome analysis component of a SCFP supplementation study
in cattle. It is generalizable to any two-group long-read metagenomic
resistome and bacteriocin comparison.

## Citation

If you use this pipeline, please cite both the companion paper and the
pipeline release:

> Taiwo G, et al. 2026. Long-read metagenomic profiling of the rumen
> resistome reveals reduced AMR gene diversity with preserved bacteriocin
> landscape under Saccharomyces cerevisiae fermentation product
> supplementation. mSystems [in preparation].

> Taiwo G. 2026. amr-bagel-pipeline: AMR and bacteriocin detection pipeline
> for long-read rumen metagenomes (v1.0.0). Zenodo. [DOI to be minted
> on Zenodo release]

## Quick start

```bash
# 1. Clone
git clone https://github.com/Godstime2024/amr-bagel-pipeline.git
cd amr-bagel-pipeline

# 2. Create conda environment with tools
conda env create -f workflow/envs/amr_bagel.yaml
conda activate amr_bagel

# 3. Update tool databases (one-time setup)
abricate --setupdb
amrfinder --update

# 4. Place inputs (see Inputs section below)
#    - assemblies/SAMPLE/assembly.fasta        (one folder per sample)
#    - predicted_genes/SAMPLE_proteins.faa     (Prodigal protein output)
#    - metadata/metadata_13_example.csv        (or your own equivalent)

# 5. Run on a single sample (test)
python amr_bagel_pipeline.py \
    --assembly-dir assemblies \
    --protein-dir  predicted_genes \
    --metadata     metadata/metadata_13_example.csv \
    --sample       RUM_KSU_17 \
    --output       amr_bagel_results \
    --offline

# 6. Run on all samples (full analysis)
python amr_bagel_pipeline.py \
    --assembly-dir assemblies \
    --protein-dir  predicted_genes \
    --metadata     metadata/metadata_13_example.csv \
    --output       amr_bagel_results
```

## Inputs

| Path | Description | Format |
|---|---|---|
| `assemblies/SAMPLE/assembly.fasta` | Polished metaFlye assembly, one folder per sample | Multi-FASTA nucleotide |
| `predicted_genes/SAMPLE_proteins.faa` | Prodigal-predicted protein sequences | Multi-FASTA protein |
| `metadata/metadata_13_example.csv` | Per-sample treatment assignment | CSV: `sample_id,treatment` |

Metadata schema:

```
sample_id,treatment
RUM_KSU_17,CON
RUM_KSU_18,SCFP
...
```

The pipeline expects each sample folder to be named exactly as the sample ID
in the metadata file (e.g., `assemblies/RUM_KSU_17/assembly.fasta`). Prodigal
proteins should be named `{sample_id}_proteins.faa`.

## Outputs

```
amr_bagel_results/
├── abricate/
│   ├── card/         SAMPLE.tsv         (one per sample, per DB)
│   ├── resfinder/    SAMPLE.tsv
│   ├── ncbi/         SAMPLE.tsv
│   └── argannot/     SAMPLE.tsv
├── amrfinder/        SAMPLE.tsv         (AMRFinderPlus output per sample)
├── bagel4/           SAMPLE_bagel4.json (BAGEL4 web result per sample, online mode)
├── merged/
│   ├── all_abricate_hits.tsv
│   ├── abricate_{db}_summary.tsv         (one per DB)
│   ├── all_amrfinder_hits.tsv
│   ├── amr_gene_matrix.tsv               (sample x gene count matrix)
│   ├── amr_drugclass_matrix.tsv          (sample x drug class count matrix)
│   └── bacteriocin_screen.tsv
├── figures/
│   ├── amr_drugclass_CON_vs_SCFP.png
│   ├── amr_heatmap_by_sample.png
│   ├── amr_richness_boxplot.png
│   ├── amr_total_load_barplot.png
│   ├── bacteriocin_by_treatment.png
│   └── abricate_db_comparison.png
└── summary_report.txt
```

## CLI options

```
--assembly-dir PATH   Directory with metaFlye assemblies (one subfolder per sample)
--protein-dir  PATH   Directory with Prodigal predicted proteins
--metadata     PATH   CSV file with sample_id,treatment columns
--output       PATH   Output directory (default: amr_bagel_results/)
--sample       ID     Process a single sample ID (default: all in metadata)
--email        EMAIL  Email for BAGEL4 web submission (default: gtaiwo@nmsu.edu)
--threads      N      Threads for ABRicate/AMRFinderPlus (default: 8)
--offline             Skip BAGEL4 web submission (local protein screen only)
--merge-only          Skip per-sample analysis, only merge existing results and plot
```

## Running on HPC (SLURM)

The repository includes `amr_bagel_slurm.sh`, a SLURM array job script
configured for a 13-sample cohort. To use it, edit the `WORKDIR` and sample
list at the top of the script to match your environment, then:

```bash
# Run all 13 samples as a SLURM array
sbatch amr_bagel_slurm.sh

# Run a subset (e.g., just RUM_KSU_17 = array index 0)
sbatch --array=0 amr_bagel_slurm.sh

# After all array tasks finish, run the merge step
sbatch amr_bagel_slurm.sh --merge
```

The script requests 8 CPUs, 16 GB RAM, and 6 hours per sample (typically
finishes much faster). Adjust `--partition`, `--account`, and the
`module load conda/2026a` line to match your cluster.

## Tool versions tested

| Tool | Version | Source |
|---|---|---|
| Python | 3.10 | conda-forge |
| ABRicate | 1.0+ | bioconda |
| AMRFinderPlus | 4.0+ | bioconda |
| BAGEL4 | web server | http://bagel4.molgenrug.nl |
| metaFlye | 2.9+ | bioconda (input assemblies) |
| Prodigal | 2.6.3+ | bioconda (input proteins) |

## Reference databases used

- **CARD** (Comprehensive Antibiotic Resistance Database): https://card.mcmaster.ca
- **ResFinder**: https://cge.food.dtu.dk/services/ResFinder/
- **NCBI Reference Gene Catalog**: https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/
- **ARG-ANNOT**: https://www.mediterranee-infection.com/arg-annot/
- **BAGEL4**: http://bagel4.molgenrug.nl

## Companion paper

This pipeline implements the resistome and bacteriocin analyses described in:

> Taiwo G, et al. 2026. Long-read metagenomic profiling of the rumen
> resistome reveals reduced AMR gene diversity with preserved bacteriocin
> landscape under Saccharomyces cerevisiae fermentation product
> supplementation. mSystems [in preparation].

## Related pipelines

| Pipeline | Purpose | Repository |
|---|---|---|
| `stratified-humann-coexpression` | Stratified functional metagenomic analysis (KEGG, WGCNA, ANCOM-BC2, MetaCyc) | https://github.com/Godstime2024/stratified-humann-coexpression |
| `amr-bagel-pipeline` (this repo) | AMR and bacteriocin detection | https://github.com/Godstime2024/amr-bagel-pipeline |

## License

MIT License. See `LICENSE`.

## Contact

**Godstime Taiwo**
Department of Animal and Range Sciences
New Mexico State University, Las Cruces, New Mexico, USA
gtaiwo@nmsu.edu

## Acknowledgments

This pipeline uses ABRicate by Torsten Seemann
(https://github.com/tseemann/abricate), AMRFinderPlus by Feldgarden et al.
(2021), BAGEL4 by van Heel et al. (2018), and a curated bacteriocin keyword
library compiled from BAGEL, MIBiG, and antiSMASH classifications.
Please cite these tools when using the pipeline.
