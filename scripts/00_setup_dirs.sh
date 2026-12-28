#!/bin/bash
# Creates the project layout in scratch. Run once from a login node or OOD terminal:
#   bash 00_setup_dirs.sh
PROJ=/scratch/pradhan.din/qtl_mr
mkdir -p $PROJ/{scripts,logs,results/{mr,coloc,smr,figures}}
mkdir -p $PROJ/data/{gwas,eqtl,pqtl,mqtl,ld_ref}
mkdir -p $HOME/R/library   # personal R library (home is not purged like scratch)

# Optional: 1000 Genomes EUR LD reference used by ieugwasr for local clumping
# and by SMR/coloc checks. Large download, so it is commented out for now.
# cd $PROJ/data/ld_ref && wget http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz && tar -xzf 1kg.v3.tgz

echo "Project created at $PROJ"
tree -d $PROJ 2>/dev/null || find $PROJ -type d
