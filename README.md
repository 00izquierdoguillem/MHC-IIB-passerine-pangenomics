# MHC-IIB-passerine-pangenomics

Code used in the analyses of "Evolution of the MHC class II B region in passerine birds: evidence from pangenomes and population-scale haplotype assemblies" - Izquierdo-Arànega et al. 2027. This study evaluates the extent of copy-number variation in the MHC-II complex in passerines using three previously-published pangenomes. This repository has been divided into the following directories:

  * **1. Orthology inference**: analyses to define orthogroups and create a common gene name dataset between the TOGA and miniprot annotations for the 3 pangenomes used in this study.
  * **2. MHC characterization and synteny**: code to filter BLAST and miniprot annotations to use throughout the rest of the manuscript.
  * **3. Pseudogene identification**: scripts to get fasta sequences for each of the MHC-IIB exon 2 & 3 copies throughout the assemblies and quantify in-frame stop codons and frameshift mutations.
  * **4. Repeat content**: scripts to quantify repeat content per haplotype across MHC-IIB copies.
  * **5. Phylogenetics and diversity**: scripts to infer phylogenetic trees and quantify sequence diversity across MHC-IIB copies.
  * **6. Positive selection**: scripts to run OmegaMap and quantify balancing selection at peptide-binding regions.
  * **7. Gene expression**: quantification of RNAseq data mapping to MHC-IIB copies in Woodhouse's and Florida Scrub-Jays.
  * **8. Pangenome depth**: scripts to quantify pangenome graph depth at MHC-II loci.

