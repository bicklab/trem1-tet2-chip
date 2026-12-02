#  TREM1 signaling associated with increased cardiovascular risk in TET2 clonal hematopoiesis 

## Study Cohort
The UK Biobank is a large-scale, prospective cohort study comprising over 500,000 men and women aged 40 to 70 years at the time of recruitment (2006–2010) from across the United Kingdom. For this analysis, we included a subset of 487,071 participants with available whole-exome sequencing data (40x). The mean age at the time of DNA sample collection was 56.5 years (±8.1), and 46% participants were male. BioVU is a biobank at Vanderbilt University Medical Center, containing de-identified electronic health records (EHRs) linked to genetic data, spanning from 2006 to 2021. Whole-genome sequencing (40x) was available for 250,391 participants, with 114,288 were 40-90. The mean age at the time of DNA sample collection was 51.1 years (±22.1), with 42% male participants. 

## CHIP variant calls
Putative somatic SNPs and short indels were called with GATK Mutect2 (https://software.broadinstitute.org/gatk). Mutect2 first identifies candidate sites with evidence of variation and then performs local reassembly to refine variant calling. It employs an external reference, known as a “panel of normal samples,” to filter out recurrent sequencing artifacts and calls variants only at sites with evidence of somatic variation. The panel of normal samples comprised 100 randomly selected individuals under 40 years of age, with the absence of hotspot CHIP mutations confirmed prior to their inclusion. 

Variants included in the preliminary dataset met the following criteria: presence in a pre-established list of candidate CHIP variants, total sequencing depth ≥ 20, alternate allele read depth count ≥ 5, and representation in both sequencing directions (i.e., F1R2 ≥ 1 and F2R1 ≥ 1). CHIP mutations were defined as those with a variant allele fraction (VAF) ≥ 0.02.


## Calculation for genetically predicted TREM1 levels
We calculated genetically predicted scores of TREM1 expression using 49 variants from a model trained with Somalogic protein measurements from the INTERVAL study (OPGS000019)

Code:
  

    file_df = pd.read_table('filetable.txt')
    batch_df = pd.read_table('batch_file.txt') 

    
    for chrom in range(1,23): 
      bgen = batch_df.iloc[chrom][1]
      bgen_bgi = batch_df.iloc[chrom][2]
      sample = batch_df.iloc[chrom][3]
      for index, row in df.iterrows():
        name = row['file_name']
        file_id = row['file_id']
        command = f"dx run swiss-army-knife \
      --priority high \
      --instance-type "mem3_ssd1_v2_x16" \
      -iin=project-GbjJ860J2p5ZJqZKZZVY883Z:file-FxY60F8JkF63k38X9V5BFY55 \
      -iin=project-GbjJ860J2p5ZJqZKZZVY883Z:file-FxZ2byjJkF65g2vX9Vx8vgb3 \
      -iin=project-GbjJ860J2p5ZJqZKZZVY883Z:file-GbxY6YQJ5YqBqx9qX6Yyv4Bk \
      -iin=project-GbjJ860J2p5ZJqZKZZVY883Z:file-Gx33yX8J2p5bpFKJQ356G20G \
      -icmd="plink2 --bgen ukb22828_c22_b0_v3.bgen ref-first \
                  --sample ukb22828_c22_b0_v3.sample \
                  --score TREM1.txt 1 4 6 header list-variants cols=scoresums \
                  --out TREM1" \
      --destination "project-GbjJ860J2p5ZJqZKZZVY883Z:/omics_pred/score_files/" \
      --tag plink2_score \
      -y"



      %%sh
      dx run swiss-army-knife \
         --priority low \
         --instance-type "mem3_ssd1_v2_x16" \
         -iin=project-GbjJ860J2p5ZJqZKZZVY883Z:file-FxY60F8JkF63k38X9V5BFY55 \
         -iin=project-GbjJ860J2p5ZJqZKZZVY883Z:file-FxZ2byjJkF65g2vX9Vx8vgb3 \
         -iin=project-GbjJ860J2p5ZJqZKZZVY883Z:file-GbxY6YQJ5YqBqx9qX6Yyv4Bk \
         -iin=project-GbjJ860J2p5ZJqZKZZVY883Z:file-Gx33yX8J2p5bpFKJQ356G20G \
         -icmd="plink2 --bgen ukb22828_c22_b0_v3.bgen ref-first \
                  --sample ukb22828_c22_b0_v3.sample \
                  --score TREM1.txt 1 4 6 header list-variants cols=scoresums \
                  --out TREM1" \
         --destination "project-GbjJ860J2p5ZJqZKZZVY883Z:/omics_pred/score_files/" \
         --tag plink2_score \
         -y
## Predictive performance of the plasma TREM1 genetic score

The 49-SNP gTREM1 score was developed using SomaScan measurements of plasma TREM1 in the INTERVAL cohort (n = 3,175), where it explained 16.6% of the variance in measured plasma TREM1 levels (R² = 0.166). In the independent Fenland validation cohort (n = 8,832), the score explained 9.7% of the variance (R² = 0.097), with a Spearman correlation of 0.31 between predicted and measured levels. 

## Supplementary Methods
For the adipose tissue, data derive from the HATIM cohort (NCT04451980; Bailin et al., Front Immunol 2023; GEO: GSE198809), with CHIP genotyping as previously reported (Parker et al., eLife 2025, doi:10.7554/eLife.109131.1). Abdominal subcutaneous adipose tissue (~5 g) was collected by mini-liposuction approximately 3 cm lateral to the umbilicus using a 2.1 mm blunt side-ported catheter. Tissue was dissociated with collagenase D (2 mg/mL) on a gentleMACS dissociator; the stromal vascular fraction was isolated by Ficoll-Paque density gradient and cryopreserved in FBS with 10% DMSO. Samples were labeled with TotalSeq-C hashtag and surface-marker antibodies and multiplexed in groups of four. Libraries were generated with the 10x Chromium Single Cell 5′ assay and sequenced on an Illumina NovaSeq 6000 S2. Reads were aligned to hg38 (STAR v2.7.2a) and counted with CellRanger v6.0.0; samples were genetically demultiplexed with Souporcell and ambient RNA removed with SoupX.
For the whole blood, whole blood was lysed with ACK buffer to deplete erythrocytes, preserving granulocytes. Libraries were prepared with the 10x Genomics 3′ v3 kit and sequenced on an Illumina NovaSeq targeting 20,000 reads per cell.
Quality control and analysis was performed for both. Cells with >25% mitochondrial reads, <800 total transcripts, or <200 detected genes were removed. Hashtag oligonucleotides were assigned with HTODemux and doublets identified with DoubletFinder (v2.0.3). Analyses used Seurat (v4.4.0) with Harmony (v0.1.1) batch correction. Cell types were annotated per the reference with scType v1.0. Donors contributing <30 cells to a given subset were excluded from compositional analysis, consistent with the source atlas. Compositional comparisons used donor-level Wilcoxon rank-sum tests with Benjamini-Hochberg correction.

## Modeling TET2 clone size in the gTREM1 interaction analysis

The analysis included TET2-CHIP carriers and participants without CHIP. We calculated variant allele fraction (VAF) tertiles among carriers only and assigned each participant a clone-size score of 0 (no CHIP), 1 (lowest VAF tertile), 2 (middle tertile), or 3 (highest tertile).

We entered the 0–3 score as a single numeric term in the Cox model, without further transformation or standardization, and tested its interaction with gTREM1, which was Z-standardized within each cohort. The interaction HR was 1.07 (P = 1.8 × 10⁻⁴). Under this coding, each one-category increase multiplies the incident CVD HR associated with a 1-SD higher gTREM1 by 1.07. This trend includes the transition from no CHIP to the lowest VAF tertile as well as transitions between tertiles among carriers.

## Association between gTREM1 and CVD incidence
BioVU Code available in: [BioVU code](https://github.com/bicklab/trem1-tet2-chip/blob/main/KZ_TREM1_CVD_BioVU.r)

UKB Code available in: [UKB code](https://github.com/bicklab/trem1-tet2-chip/blob/main/KZ_TREM1_CVD_UKB.r)

## Data
This analysis was performed on the [UK Biobank DNA Nexus Research Analysis Platform](https://ukbiobank.dnanexus.com) and BioVU Terra.bio environment.

## Acknowledgements
Individual-level sequence data and CHIP calls have been deposited with UK Biobank and are available to approved researchers by application (https://www.ukbiobank.ac.uk/register-apply/). Vanderbilt BioVU data are available through an application to the Vanderbilt Institute for Clinical and Translational Research (VICTR) BioVU Review Committee.

## Contact
Kun Zhao, kun.zhao@vumc.org; Yash Pershad, yash.pershad@vanderbilt.edu
