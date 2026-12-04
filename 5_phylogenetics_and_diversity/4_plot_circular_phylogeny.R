library(ape)
library(ggtree)
library(ggtreeExtra)
library(dplyr)
library(ggplot2)
library(ggnewscale)

ex3tree<-read.tree("allspecies_outgroups_ex3_mafft.fa.tre")
coretab<-read.table("allspecies.final_blast_summary.exon2_exon3_combined.Feb26.Scott.csv",sep = ",",header = T,comment.char = "@")

#Treat AA as AW

coretab[coretab$SPECIES=="AA",]$SPECIES<-"AW"

#shorten longest branches from outgroup to ingroup to make internal branches longer

which(ex3tree$edge.length == max(ex3tree$edge.length))
#ex3tree$edge.length[80]<-0.3516375409/10
which(ex3tree$edge.length == max(ex3tree$edge.length))
#ex3tree$edge.length[11]<-0.1927897858/10
which(ex3tree$edge.length == max(ex3tree$edge.length))
ex3tree$edge.length[2596]<-0.49/10
which(ex3tree$edge.length == max(ex3tree$edge.length))
ex3tree$edge.length[2615]<-0.49/10
which(ex3tree$edge.length == max(ex3tree$edge.length))
ex3tree$edge.length[2621]<-0.49/10
which(ex3tree$edge.length == max(ex3tree$edge.length))
ex3tree$edge.length[2618]<-0.49/10


#create groups to color branches by species
allspgroups<-split(coretab$BLAST_ID,coretab$SPECIES)
ex3tree<-groupOTU(ex3tree,allspgroups)

#make color scheme for branches colored by species
taxcols<-c("brown","#A9ADB8","#114EF2","#8AA5EE","#114EF2",rep("#EF3B39",2),"#8BB19C")

taxcols_for_meta<-data.frame(cols=c("brown","#A9ADB8","#114EF2","#8AA5EE","#114EF2",rep("#EF3B39",2),"#8BB19C"),
                              species=c("0", "AC","AI","AW","CY","HF_E","HF_W","HM"))
meta <- data.frame(
  label = ggtree(ex3tree)$data[ggtree(ex3tree)$data$isTip == TRUE,]$label,
  species = ggtree(ex3tree)$data[ggtree(ex3tree)$data$isTip == TRUE,]$group,
  node = ggtree(ex3tree)$data[ggtree(ex3tree)$data$isTip == TRUE,]$node
)

meta_def <- merge(meta, taxcols_for_meta)

#plot tree and modify offset to change distance between circles - add internal and external white cercles for better resolution

tree_plot <- ggtree(ex3tree,aes(color=group),size=0.5)

tree_plot + scale_color_manual(values=taxcols) +
 geom_treescale()

ggsave("Fig5.reviews.pdf",width = 20,height = 20)







#### Optional

# Get tip labels starting with "HMRG"
hmrg_tips <- grep("^HMRG", ex3tree$tip.label, value = TRUE)

# Keep only those tips
ex3tree_HMRG <- keep.tip(ex3tree, hmrg_tips)

ggtree(ex3tree_HMRG, size=1) + geom_fruit(data=coretab,geom=geom_tile,                                          
                                mapping=aes(y=BLAST_ID,fill=GENE_TYPE),width=0.045,offset=0.08) + scale_fill_manual(values=c("darkgreen","red")) +
  new_scale_fill() + geom_fruit(data=coretab,geom=geom_tile,
                                mapping=aes(y=BLAST_ID,fill=CONTIG_TYPE),width=0.045,offset=0.115) + scale_fill_manual(values=c("lightgreen","black","gray")) + geom_treescale()

sj_tips <- grep("^(AI|AC|AW)", ex3tree$tip.label, value = TRUE)

metadata_sj <- coretab[coretab$BLAST_ID %in% sj_tips, ]
ex3tree_sj <- keep.tip(ex3tree, sj_tips)
ggtree(ex3tree_sj, aes(color = SPECIES), size = 1) %<+% metadata_sj

# Keep only those tips
ex3tree_sj <- keep.tip(ex3tree, sj_tips)

ggtree(ex3tree_sj, aes(color=SPECIES), size=1) %<+% metadata_sj + scale_color_manual(values=taxcols) + geom_fruit(data=metadata_sj,geom=geom_tile,                                          
                                mapping=aes(y=BLAST_ID,fill=GENE_TYPE),width=0.045,offset=0.08) + scale_fill_manual(values=c("darkgreen","red")) +
  new_scale_fill() + geom_fruit(data=metadata_sj,geom=geom_tile,
                                mapping=aes(y=BLAST_ID,fill=CONTIG_TYPE),width=0.045,offset=0.115) + scale_fill_manual(values=c("lightgreen","black","gray"))

hf_tips <- grep("^(AL|AZ|CA|NM|OH|NY|WA|MA)", ex3tree$tip.label, value = TRUE)

# Keep only those tips
ex3tree_hf <- keep.tip(ex3tree, hf_tips)

ggtree(ex3tree_hf, size=1) + scale_color_manual(values=taxcols) + geom_fruit(data=coretab,geom=geom_tile,                                          
                                mapping=aes(y=BLAST_ID,fill=GENE_TYPE),width=0.045,offset=0.08) + scale_fill_manual(values=c("darkgreen","red")) +
  new_scale_fill() + geom_fruit(data=coretab,geom=geom_tile,
                                mapping=aes(y=BLAST_ID,fill=CONTIG_TYPE),width=0.045,offset=0.115) + scale_fill_manual(values=c("lightgreen","black","gray"))
