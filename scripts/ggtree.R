# Load packages
library(ggtree)
library(tidyverse)

# Define the input files
tree_file <- "results/iqtree_wboot/three_genes_ref_aln.treefile"

# Read the tree file
tree <- read.tree(tree_file)

# Get the size of the tree along the x-axis
tree_size <- sum(tree$edge.length)

# Build annotation dataframe
annot_df <- tibble(
  tiplab = tree$tip.label,
  gene = sub("_.*", "", tree$tip.label),
  line = sub(".*_", "", tree$tip.label)
)

# Plot the tree
ggtree(tree, layout = "rectangular") %<+% annot_df +
  # Different color for each gene:
  geom_tiplab(aes_string(color = "gene"), align = TRUE, offset = 0.005) +
  # Different color for each gene, and shape for each soybean line:
  geom_tippoint(aes_string(shape = "line", color = "gene"), size = 3) +
  # Draw a root edge:
  geom_rootedge(rootedge = tree_size / 50) +
  # Add bootstrap support:
  geom_text2(
    aes(subset = !isTip, label = label),
    color = "grey50",
    size = 3,
    nudge_y = 0.25,
    nudge_x = -(tree_size / 40)
  ) +
  coord_cartesian(clip = "off") +
  guides(color = "none") +
  theme(plot.margin = margin(0.3, 2, 0.3, 0.3, "cm")) +
  theme(legend.position = "top")

ggsave("results/plots/tree.png", width = 7, height = 7)
