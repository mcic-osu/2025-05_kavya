# Load packages
library(DECIPHER)
library(RSQLite)

# "Load" the oligo-array-aux software by adding the dir with binary files to the $PATH
OLIGO_BINDIR <- "/fs/ess/PAS0471/jelmer/assist/2025-05_kavya/software/oligoarrayaux-3.8.1/bin"
Sys.setenv(PATH = paste(Sys.getenv("PATH"), OLIGO_DIR, sep = ":"))

# Copy the oligo-array-aux data files
# Very strangely, it seems to be necessary to have these files in the WORKING DIR.
# So my workaround below is to create a dir, copy those files in there, and move R into that dir
# (You may want to move elsewhere later if you're using other files and relative paths)
OLIGO_DATADIR <- "/fs/ess/PAS0471/jelmer/assist/2025-05_kavya/software/oligoarrayaux-3.8.1/data"
oligo_datafiles <- list.files(OLIGO_DATADIR, full.names = TRUE)
WORKDIR <- "results/decipher/oligo_files"
dir.create(WORKDIR, showWarnings = FALSE, recursive = TRUE)
setwd(WORKDIR)
file.copy(from = oligo_datafiles, to = ".", overwrite = TRUE)

# Test-run DECIPHER
# This is the example that is provided in the documentation for the DesignPrimers function
db <- system.file("extdata", "Bacteria_175seqs.sqlite", package = "DECIPHER")
tiles <- TileSeqs(db, identifier = c("Rhizobiales", "Sphingomonadales"))
primers <- DesignPrimers(
  tiles,
  identifier = "Rhizobiales",
  start = 280,
  end = 420,
  minProductSize = 50,
  numPrimerSets = 1
  )
