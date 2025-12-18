---
author: Jelmer Poelstra
date: 2025-10-30
---

## 2025-10-30: Install OligoArrayAux

- Needed for certain functions in DECIPHER
  (see https://rdrr.io/bioc/DECIPHER/man/DesignPrimers.html)

- https://www.unafold.org/Dinamelt/software/oligoarrayaux.php

```bash
wget -P software https://www.unafold.org/download/oligoarrayaux-3.8.1.tar.gz
cd software
tar -xzvf oligoarrayaux-3.8.1.tar.gz
cd oligoarrayaux-3.8.1
./configure
make
export PATH=$PATH:/fs/ess/PAS0471/jelmer/assist/2025-05_kavya/software/oligoarrayaux-3.8.1/src

cp src/hybrid-min src/hybrid-ss-min src/ct2rnaml src/ct-energy bin/
cp machine.pl bin/
cp data/stack.DGD bin/
export PATH=$PATH:/fs/ess/PAS0471/jelmer/assist/2025-05_kavya/software/oligoarrayaux-3.8.1/bin

hybrid-min -h
hybrid-min -n DNA -t 64 -T 64 -N 0.224783720074173 -E GACGATCAGTAGCTGGT ACCAGCTACTGATCGTC ACGATCAGTAGCTGGTC
```
