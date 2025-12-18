---
author: Jelmer Poelstra
date: 2025-05-30
---

## Aligning sequences and building a phylogenetic tree

- Download the MCIC-script repository:

```bash
git clone https://github.com/mcic-osu/mcic-scripts.git
```

- Convert the reference FASTA file to Unix format:

```bash
dos2unix data/three_genes_ref.fasta
```

- Align the sequences using MAFFT:

```bash
sbatch mcic-scripts/align/align_fa.sh -i data/three_genes_ref.fasta -o results/aln
```

- Run IQ-TREE to build the phylogenetic tree:

```bash
sbatch mcic-scripts/trees/iqtree.sh -i results/aln/three_genes_ref_aln.fa -o results/iqtree
```

- Include bootstraps in the IQ-TREE run:

```bash
sbatch mcic-scripts/trees/iqtree.sh -i results/aln/three_genes_ref_aln.fa \
    -o results/iqtree_wboot --nboot 10000
```
