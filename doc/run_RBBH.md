---
author: Jelmer Poelstra
date: 2025-06-28
---

# Orthology analysis via RBBH and Orthofinder

--------------------------------------------------------------------------------

## Prep

- Working directory:

```bash
#/fs/ess/PAS0471/jelmer/assist/00_misc/2025-05_kavya/
```

- Download the MCIC-script repository:

```bash
git clone https://github.com/mcic-osu/mcic-scripts.git
```

- Load the conda module:


```bash
module load miniconda3/24.1.2-py310
```

- Create the necessary directories:

```bash
# Set output dir
outdir=results/RBBH && mkdir -p "$outdir"/genomes
```

- Download both genomes:

```bash
ID_file="$outdir"/genomes/genome_IDs.txt
echo -e "GCF_004193775.1\nGCF_000004515.6\n" > "$ID_file"
sbatch mcic-scripts/download/dl-genomes.sh --accession_file "$ID_file" -o "$outdir"/genomes
```

- Settings:

```bash
g1_id=gsojae
g2_id=gmax

# Define input files
genes=/fs/ess/PAS0471/kavya/trial_2/genes.fasta

faa1_init="$outdir"/genomes/GCF_004193775.1.faa
gtf1="$outdir"/genomes/GCF_004193775.1.gtf
fna1="$outdir"/genomes/GCF_004193775.1.fna
faa2_init="$outdir"/genomes/GCF_000004515.6.faa
gtf2="$outdir"/genomes/GCF_000004515.6.gtf
fna2="$outdir"/genomes/GCF_000004515.6.fna
ls -lh "$faa1_init" "$faa2_init" "$gtf1" "$gtf2" "$fna1" "$fna2"
```

--------------------------------------------------------------------------------

## Find the focal genes in their own genome (G. max)

- The genes have Ensembl IDs, so we need to find the corresponding gene IDs in the GTF files.
  Use BLAST to find the genes in the genome sequence:

```bash
# Create a BLAST database for the G. max genome
sbatch mcic-scripts/blast/blastdb_make.sh -i "$fna2" -o "$outdir"/find_genes/db

# BLAST our genes to this database
sbatch mcic-scripts/blast/blast.sh -i "$genes" -o "$outdir"/find_genes \
    --db "$outdir"/find_genes/db/GCF_000004515.6 --top_n_query 1 --local

# Process the BLAST output to create a BED file with the hits
blast_out="$outdir"/find_genes/blast_out_final.tsv && ls -lh "$blast_out"
selfhits_bed="$outdir"/find_genes/hits.bed
tail -n+2 "$blast_out" |
    awk -v OFS="\t" '{print $2,$11,$12,$1}' |
    sed 's/NC_038254/NC_038254.2/' > "$selfhits_bed"

cat "$selfhits_bed"
# NC_038254.2     55700038        55702611        Glyma.18G270700.1-cds
# NC_038254.2     55705112        55706541        Glyma.18G270800.1-cds
# NC_038254.2     55713453        55716080        Glyma.18G270900.1-cds
# NC_038254.2     55721619        55724210        Glyma.18G271000.1-cds
# NC_038254.2     55730315        55732966        Glyma.18G271100.1-cds
# NC_038254.2     55741168        55743732        Glyma.18G271200.1-cds

# Intersect the BLAST-hits-BED with the GTF file to find the gene IDs
conda activate /fs/ess/PAS0471/jelmer/conda/bedtools
# Using 'CDS' features:
bedtools intersect -a <(awk '$3 == "CDS"' "$gtf2") -b "$selfhits_bed" -wb |
    sed -E 's/.*gene_id "([^"]+)"; .*protein_id "([^;]+)";.*(Glyma.)/\1\t\2\t\3/' |
    sed 's/-cds//' \
    > "$outdir"/find_genes/IDs_CDS.tsv

# Using 'gene' features:
bedtools intersect -a <(awk '$3 == "gene"' "$gtf2") -b "$selfhits_bed" -wb |
    sed -E 's/.*gene_id "([^"]+)";.*(Glyma.)/\1\t\2/' |
    sed 's/-cds//' \
    > "$outdir"/find_genes/IDs_genes.tsv
```

- One gene is a pseudogene and not present in the protein/CDS file:
  `LOC102662273    Glyma.18G271200.1`

--------------------------------------------------------------------------------

## Run a protein-based RBBH

- Define settings with variables:

```bash
# Settings
PCT_ID=80
PCT_QCOV=60
PCT_SCOV=60

# Define output files
outdir_prot="$outdir"/protein_based
faa_dir="$outdir_prot"/single-isoform-faa && mkdir -p "$faa_dir"
faa1="$faa_dir"/$(basename "$faa1_init")
faa2="$faa_dir"/$(basename "$faa2_init")
diamond_direction1="$outdir_prot"/"$g1_id"_to_"$g2_id"/diamond_out.tsv
diamond_direction2="$outdir_prot"/"$g2_id"_to_"$g1_id"/diamond_out.tsv
RBBH_prot="$outdir_prot"/RBBH.tsv
```

- Create single-isoform protein files:

```bash
sbatch mcic-scripts/annot/longest_tx.sh -i "$faa1_init" --gtf "$gtf1" -o "$faa_dir" --keep_intermed
sbatch mcic-scripts/annot/longest_tx.sh -i "$faa2_init" --gtf "$gtf2" -o "$faa_dir" --keep_intermed
```

- Create DIAMOND databases from single-isoform protein files:

```bash
ls -lh "$faa1" "$faa2"
sbatch mcic-scripts/blast/diamond_db.sh -i "$faa1" -o "$outdir_prot" --db_name "$g1_id".dmnd
sbatch mcic-scripts/blast/diamond_db.sh -i "$faa2" -o "$outdir_prot" --db_name "$g2_id".dmnd
```

- Run DIAMOND in both directions:

```bash
sbatch mcic-scripts/blast/diamond.sh \
    -i "$faa1" \
    --db "$outdir_prot"/"$g2_id".dmnd \
    -o "$outdir_prot"/"$g1_id"_to_"$g2_id" \
    --max_target_seqs 1 \
    --pct_id "$PCT_ID" \
    --pct_qcov "$PCT_QCOV" \
    --pct_scov "$PCT_SCOV"

sbatch mcic-scripts/blast/diamond.sh \
    -i "$faa2" \
    --db "$outdir_prot"/"$g1_id".dmnd \
    -o "$outdir_prot"/"$g2_id"_to_"$g1_id" \
    --max_target_seqs 1 \
    --pct_id "$PCT_ID" \
    --pct_qcov "$PCT_QCOV" \
    --pct_scov "$PCT_SCOV"
```

- Get reciprocal best blast hits:

```bash
echo -e "$g1_id\t$g2_id" > "$RBBH_prot"
join -t $'\t' -1 1 -2 2 \
    <(tail -n+4 "$diamond_direction1" | cut -f 1,2 | sort -k1,1) \
    <(tail -n+4 "$diamond_direction2" | cut -f 1,2 | sort -k2,2) |
    awk '$2 == $3' |
    cut -f1,2 \
    >> "$RBBH_prot"

# Check the number of RBBH hits:
wc -l "$RBBH_prot" # 41,212 - 1 = 41,211
```

- Find the 5 protein-coding genes in the RBBH output:

```bash
gene2iso_psoj="$outdir"/protein_based/single-isoform-faa/GCF_004193775.1_gene2iso.tsv
CDS_genes="$outdir"/find_genes/IDs_CDS.tsv

echo -e "glyma\tgmax_gene\tgmax_prot\tgsoj_gene\tgsoj_prot" > "$outdir_prot"/RBBH_genes.tsv
while read -r gene protein query; do
    gsoj_prot=$(grep "$protein" "$RBBH_prot" | cut -f1)
    gsoj_gene=
    [[ -n "$gsoj_prot" ]] && gsoj_gene=$(grep "$gsoj_prot" "$gene2iso_psoj" | cut -f1)
    echo -e "$query\t$gene\t$protein\t$gsoj_gene\t$gsoj_prot"
done < "$CDS_genes" >> "$outdir_prot"/RBBH_genes.tsv

cat "$outdir_prot"/RBBH_genes.tsv
#glyma                   gmax_gene       gmax_prot       gsoj_gene       gsoj_prot
#Glyma.18G270700.1       LOC106797139    XP_014626371.3
#Glyma.18G270800.1       LOC100779523    XP_040867792.1  LOC114394605    XP_028212040.1
#Glyma.18G270900.1       LOC113000103    XP_025982400.1  LOC114396671    XP_028214568.1
#Glyma.18G271000.1       LOC100780062    NP_001364248.1
#Glyma.18G271100.1       LOC116423798    NP_001364249.1  LOC114396670    XP_028214567.1
```

--------------------------------------------------------------------------------

## Run a nucleotide-based RBBH

```bash
outdir_nuc="$outdir"/nuc_based && mkdir -p "$outdir_nuc"
```

- Create BLAST databases:

```bash
sbatch mcic-scripts/blast/blastdb_make.sh -i "$fna1" -o "$outdir_nuc"/blast_dbs
sbatch mcic-scripts/blast/blastdb_make.sh -i "$fna2" -o "$outdir_nuc"/blast_dbs
```

- Run forward BLAST:

```bash
sbatch mcic-scripts/blast/blast.sh -i "$genes" -o "$outdir_nuc"/gene2gsoj \
    --db "$outdir_nuc"/blast_dbs/GCF_004193775.1 --local --top_n_query 1
```

- Generate stranded BED file from the forward BLAST output,
  and find gene IDs corresponding to best-hit coordinates:

```bash
blast_out="$outdir_nuc"/gene2gsoj/blast_out_final.tsv
genes2gsoj_bed="$outdir_nuc"/gene2gsoj/hits.bed

tail -n+2 "$blast_out" |
    awk '{OFS="\t";
         start=($11<$12)?$11:$12;
         end=($11>$12)?$11:$12;
         strand=($11<$12)?"+":"-";
         print $2, start-1, end, $1, ".", strand}' |
    sed 's/NC_041019/NC_041019.1/' \
    > "$genes2gsoj_bed"

bedtools intersect \
    -a <(awk '$3 == "gene"' "$gtf1" | grep "protein_coding") \
    -b "$genes2gsoj_bed" -wb |
    sed -E 's/.*gene_id "([^"]+)";.*(Glyma[^-]+).*/\1\t\2/' |
    sort -k2,2 \
    > "$outdir_nuc"/gene2gsoj/hits_lookup.tsv

ls -lh "$genes2gsoj_bed" "$outdir_nuc"/gene2gsoj/hits_lookup.tsv
```

- Extract sojae sequences based on the best-hit coords:

```bash
hits_fna="$outdir"/nuc_based/gsoja_hits.fa
bedtools getfasta -fi "$fna1" -bed "$genes2gsoj_bed" -name -s -fo "$hits_fna"
```

- Reverse BLAST:

```bash
sbatch mcic-scripts/blast/blast.sh -i "$hits_fna" -o "$outdir_nuc"/hits2gmax \
    --db "$outdir_nuc"/blast_dbs/GCF_000004515.6 --local --top_n_query 1
```

- Generate stranded BED file from the reverse BLAST output,
  and find gene IDs corresponding to best-hit coordinates:

```bash
blast_out="$outdir_nuc"/hits2gmax/blast_out_final.tsv
hits2gmax_bed="$outdir_nuc"/hits2gmax/hits.bed

tail -n+2 "$blast_out" |
    awk '{OFS="\t";
         start=($11<$12)?$11:$12;
         end=($11>$12)?$11:$12;
         strand=($11<$12)?"+":"-";
         print $2, start-1, end, $1, ".", strand}' |
    sed 's/NC_038254/NC_038254.2/' \
    > "$hits2gmax_bed"

bedtools intersect -a <(awk '$3 == "gene"' "$gtf2") -b "$hits2gmax_bed" -wb |
    sed -E 's/.*gene_id "([^"]+)";.*(Glyma[^-]+).*/\1\t\2/' \
    > "$outdir_nuc"/hits2gmax/hits_lookup.tsv
```

- Create table showing Glyma genes and best gmax hits side-by-side:

```bash
join -t $'\t' -1 2 -2 2 \
    <(sed 's/-cds//' "$outdir"/find_genes/IDs_genes.tsv | sort -k2,2) \
    <(sort -k2,2 "$outdir_nuc"/hits2gmax/hits_lookup.tsv) \
    > "$outdir_nuc"/RBBH_tmp.tsv
```

- Merge the previous table with the best sojae hits:

```bash
echo -e "glyma\tgmax\tgmax_best-reciproc-hit\tgsoj" > "$outdir_nuc"/RBBH.tsv
join -t $'\t' -1 1 -2 2 "$outdir_nuc"/RBBH_tmp.tsv "$outdir_nuc"/gene2gsoj/hits_lookup.tsv \
    >> "$outdir_nuc"/RBBH.tsv

#glyma                   gmax            gmax_best-reciproc-hit  gsoj
#Glyma.18G270700.1       LOC106797139    LOC100776868            LOC114396384
#Glyma.18G270800.1       LOC100779523    LOC102662273            LOC114396670
#Glyma.18G270900.1       LOC113000103    LOC113000103            LOC114396671
#Glyma.18G271000.1       LOC100780062    LOC102662273            LOC114394605
#Glyma.18G271100.1       LOC116423798    LOC116423798            LOC114396670
#Glyma.18G271200.1       LOC102662273    LOC102662273            LOC114396670
```

--------------------------------------------------------------------------------

## Run Orthofinder

```bash
# Run Orthofinder
sbatch mcic-scripts/compgenom/orthofinder.sh -i "$faa_dir" -o "$outdir"/orthofinder
```

```bash
# Find the orthogroups for the focal genes
ortho_file="$outdir"/orthofinder/Orthogroups/Orthogroups.tsv
focal_ortho_file="$outdir"/orthofinder/focal_orthogroups.tsv
cat "$outdir"/find_genes/IDs_CDS.tsv | while read -r gene protein query; do
    grep "$protein" "$ortho_file"
done | sort -k1,1 | uniq > "$focal_ortho_file"

cat "$focal_ortho_file"
#OG0001639       XP_025982400.1  XP_028213972.1, XP_028214568.1, XP_028214569.1, XP_028215512.1
#OG0009365       XP_014625820.1, XP_014626371.3, XP_040868126.1  XP_028214120.1
#OG0010027       NP_001364248.1, XP_040867792.1  XP_028212040.1
#OG0015007       NP_001364249.1  XP_028214567.1
```

--------------------------------------------------------------------------------

## Make orthogroup phylogenetic trees

- Find an outgroup gene - shouldn't be in the focal orthogroups,
  but should have a fairly close BLAST hit:

```bash
outgroup_dir="$outdir"/outgroup_gene && mkdir -p "$outgroup_dir"
proteome="$outdir"/protein_based/single-isoform-faa/GCF_000004515.6.faa

# Create a FASTA file for one of the focal proteins (randomly selected)
conda activate /fs/ess/PAS0471/jelmer/conda/seqkit
seqkit grep --pattern "XP_014626371.3" "$proteome" > "$outgroup_dir"/XP_014626371.3.faa

# BLAST this protein against its own proteome
sbatch mcic-scripts/blast/blastdb_make.sh \
    -i "$proteome" -o "$outgroup_dir"/blast_db --db_type prot
sbatch mcic-scripts/blast/blast.sh -i "$outgroup_dir"/XP_014626371.3.faa \
    -o "$outgroup_dir"/blast --db "$outgroup_dir"/blast_db/GCF_000004515.6 \
    --blast_type blastp --local --top_n_query 25

#> Manually check the output file (results/RBBH/outgroup_gene/blast/blast_out_final.tsv)
#> Try as outgroup: XP_014620763.1
```

- Create a tree separately for each orthogroup (protein and nucleotide trees):

```bash
genome_dir="$outdir"/genomes/fna_and_annot && mkdir -p "$genome_dir"
ln -sv $PWD/"$outdir"/genomes/*fna "$genome_dir"
ln -sv $PWD/"$outdir"/genomes/*gtf "$genome_dir"

cut -f2 "$outdir"/find_genes/IDs_CDS.tsv | while read -r protein_id; do
    sbatch mcic-scripts/trees/orthotree.sh \
        --protein_id "$protein_id" \
        --ortho_dir "$outdir"/orthofinder \
        -i "$genome_dir" \
        -o "$outdir"/orthotree/"$protein_id"
done
```

- Create a tree for all orthogroups at once (protein tree):

```bash
allprot_dir="$outdir"/orthotree_all_prot && mkdir -p "$allprot_dir"
focal_ortho_file="$outdir"/orthofinder/focal_orthogroups.tsv

# Create a FASTA file with all orthogroups:
faa_allOGs="$allprot_dir"/all_OGs.faa
> "$faa_allOGs"
cut -f1 "$focal_ortho_file" | while read -r OG; do
    cat "$outdir"/orthofinder/MultipleSequenceAlignments/"$OG".fa
done | seqkit seq --remove-gaps >> "$faa_allOGs"

# Add an outgroup protein:
seqkit grep --pattern "XP_014620763.1" "$faa2_init" |
    sed 's/ .*//' | sed 's/>/>GCF_000004515.6_/' >> "$faa_allOGs"
# Check that it's been added:
grep ">" "$faa_allOGs"

# Align the sequences:
sbatch mcic-scripts/align/align_fa.sh -i "$faa_allOGs" -o "$allprot_dir"

# Build the tree:
faa_aln="$allprot_dir"/all_OGs_aln.fa && ls -lh "$faa_aln"
sbatch mcic-scripts/trees/iqtree.sh -i "$faa_aln" -o "$allprot_dir" \
    --nboot 10000 --root "GCF_000004515.6_XP_014620763.1"
```

- All orthogroups at once (nucleotide tree):

```bash
allnuc_dir="$outdir"/orthotree_all_nuc && mkdir -p "$allnuc_dir"

# Create a FASTA file for the pseudogene (LOC102662273 / Glyma.18G271200.1)
pseudo_id=LOC102662273
pseudo_gtf="$allnuc_dir"/"$pseudo_id"_pseudo.gtf
pseudo_fna="$allnuc_dir"/"$pseudo_id"_pseudo.fna
awk '$3 == "gene"' $gtf2 | grep "$pseudo_id" > "$pseudo_gtf"
conda activate /fs/ess/PAS0471/jelmer/conda/bedtools
bedtools getfasta -fi "$fna2" -bed "$pseudo_gtf" |
    sed "s/>.*/>GCF_000004515.6_${pseudo_id}/" > "$pseudo_fna"

# Create a FASTA file for the outgroup gene (GCF_000004515.6_XP_014620763.1)
outgroup_id=XP_014620763.1
outgroup_gtf="$allnuc_dir"/"$outgroup_id"_outgroup.gtf
outgroup_fna="$allnuc_dir"/"$outgroup_id"_outgroup.fna
outgroup_gene=$(awk '$3 == "CDS"' $gtf2 | grep "$outgroup_id" | sed -E 's/.*gene_id "([^"]+)".*/\1/')
awk '$3 == "gene"' $gtf2 | grep "$outgroup_gene" > "$outgroup_gtf"
bedtools getfasta -fi "$fna2" -bed "$outgroup_gtf" |
    sed "s/>.*/>GCF_000004515.6_${outgroup_id}/" > "$outgroup_fna"

# Create a FASTA file with all orthogroups
conda activate /fs/ess/PAS0471/jelmer/conda/seqkit
fna_allOGs="$allnuc_dir"/all_OGs.fna
find "$outdir"/orthotree -name "*aln.fna" | xargs -I{} cat {} |
    seqkit rmdup --by-name |
    seqkit seq --remove-gaps |
    sed 's/ .*//' \
    > "$fna_allOGs"
cat "$pseudo_fna" "$outgroup_fna" >> "$fna_allOGs"
grep ">" "$fna_allOGs"

# Align the sequences:
sbatch mcic-scripts/align/align_fa.sh -i "$fna_allOGs" -o "$allnuc_dir"

# Build the tree:
fna_aln="$allnuc_dir"/all_OGs_aln.fa && ls -lh "$fna_aln"
sbatch mcic-scripts/trees/iqtree.sh -i "$fna_aln" -o "$allnuc_dir" \
    --nboot 10000 --root "GCF_000004515.6_XP_014620763.1"
```

- Next, visualize the trees with `scripts/genes.qmd`
