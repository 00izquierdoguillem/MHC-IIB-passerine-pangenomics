library(tidyr)
library(dplyr)
library(ggplot2)
library(ggbreak)
library(grid)
library(ggpattern)
library(patchwork)

#---------------------------------------------------------

palette_SVE <- c(
  AA   = "#F7F00B",
  AC   = "#A9ADB8",
  AI   = "#114EF2",
  AW   = "#8AA5EE",
  HM = "#8BB19C",
  HF_E  = "#EF3B39",
  HF_W = "#EF9D39",
  HF  = "#EF3B39",
  CY   = "#231F20"
)


abs_genes<- read.table("summary_abs_non_abs_omega_values_five_sp.txt", header = TRUE, sep = ",", stringsAsFactors = FALSE,comment.char = "")
abs_genes <- unique(subset(abs_genes, select=c(species,omega,class)))
abs_genes$species <- factor(abs_genes$species,  levels=c("AI","AW","AC","HF","HM"),ordered = TRUE) 

a <- ggplot(abs_genes, aes(x = species, y = omega, col = class, fill=species)) +
  geom_boxplot() +
   labs(y = "W",
    x = "Species") +
  theme_classic() + scale_fill_manual(values=palette_SVE) + scale_colour_manual(values=c("black", "grey"))

a

ggsave("Supplementary_Fig_11.pdf", a)

abs_genes$pval_groups <- paste0(abs_genes$species,abs_genes$class)
pvals <- pairwise.t.test(abs_genes$omega, abs_genes$pval_groups, p.adjust.method = "BH")


## If you want by pocket:

abs_genes<- read.table("summary_abs_non_abs_omega_values_five_sp.txt", header = TRUE, sep = ",", stringsAsFactors = FALSE,comment.char = "")
abs_genes$species <- factor(abs_genes$species,  levels=c("AI","AW","AC","HF","HM"),ordered = TRUE)

b <- ggplot(abs_genes[abs_genes$species=="AI",], aes(x = pocket, y = omega, col = class, fill=species)) +
  geom_boxplot() +
   labs(y = "W",
    x = "Peptide-binding pocket") +
  theme_classic() + scale_fill_manual(values=palette_SVE) + scale_colour_manual(values=c("black", "grey"))

b

c <- ggplot(abs_genes[abs_genes$species=="AW",], aes(x = pocket, y = omega, col = class, fill=species)) +
  geom_boxplot() +
   labs(y = "W",
    x = "Peptide-binding pocket") +
  theme_classic() + scale_fill_manual(values=palette_SVE) + scale_colour_manual(values=c("black", "grey"))

c

d <- ggplot(abs_genes[abs_genes$species=="AC",], aes(x = pocket, y = omega, col = class, fill=species)) +
  geom_boxplot() +
   labs(y = "W",
    x = "Peptide-binding pocket") +
  theme_classic() + scale_fill_manual(values=palette_SVE) + scale_colour_manual(values=c("black", "grey"))

d

e <- ggplot(abs_genes[abs_genes$species=="HF",], aes(x = pocket, y = omega, col = class, fill=species)) +
  geom_boxplot() +
   labs(y = "W",
    x = "Peptide-binding pocket") +
  theme_classic() + scale_fill_manual(values=palette_SVE) + scale_colour_manual(values=c("black", "grey"))

e

f <- ggplot(abs_genes[abs_genes$species=="HM",], aes(x = pocket, y = omega, col = class, fill=species)) +
  geom_boxplot() +
   labs(y = "W",
    x = "Peptide-binding pocket") +
  theme_classic() + scale_fill_manual(values=palette_SVE) + scale_colour_manual(values=c("black", "grey"))

  f

final_per_species <- b+c+d+e+f + plot_layout(ncol=1, guides="collect")

ggsave("Pocket_per_species.pdf", final_per_species)

#-------------------------------------------------------------------------------

g <- ggplot(abs_genes[abs_genes$pocket=="P1",], aes(x = species, y = omega, col = class, fill=species)) + geom_hline(yintercept = 1, linetype = "dotted", color = "black", alpha=0.5) +
  geom_boxplot() +
   labs(y = "W (P1)",
    x = "Peptide-binding pocket") +
  theme_classic() + scale_fill_manual(values=palette_SVE) + scale_colour_manual(values=c("black", "grey")) + scale_y_continuous(limits=c(-0.5, max(abs_genes$omega)))

g

h <- ggplot(abs_genes[abs_genes$pocket=="P2",], aes(x = species, y = omega, col = class, fill=species)) +geom_hline(yintercept = 1, linetype = "dotted", color = "black", alpha=0.5) +
  geom_boxplot() +
   labs(y = "W (P2)",
    x = "Peptide-binding pocket") +
  theme_classic() + scale_fill_manual(values=palette_SVE) + scale_colour_manual(values=c("black", "grey")) + scale_y_continuous(limits=c(-0.5, max(abs_genes$omega)))

h

i <- ggplot(abs_genes[abs_genes$pocket=="P4",], aes(x = species, y = omega, col = class, fill=species)) +geom_hline(yintercept = 1, linetype = "dotted", color = "black", alpha=0.5) +
  geom_boxplot() +
   labs(y = "W (P4)",
    x = "Peptide-binding pocket") +
  theme_classic() + scale_fill_manual(values=palette_SVE) + scale_colour_manual(values=c("black", "grey")) + scale_y_continuous(limits=c(-0.5, max(abs_genes$omega)))

i

j <- ggplot(abs_genes[abs_genes$pocket=="P6",], aes(x = species, y = omega, col = class, fill=species)) +geom_hline(yintercept = 1, linetype = "dotted", color = "black", alpha=0.5) +
  geom_boxplot() +
   labs(y = "W (P6)",
    x = "Peptide-binding pocket") +
  theme_classic() + scale_fill_manual(values=palette_SVE) + scale_colour_manual(values=c("black", "grey")) + scale_y_continuous(limits=c(-0.5, max(abs_genes$omega)))

j

k <- ggplot(abs_genes[abs_genes$pocket=="P7",], aes(x = species, y = omega, col = class, fill=species)) +geom_hline(yintercept = 1, linetype = "dotted", color = "black", alpha=0.5) +
  geom_boxplot() +
   labs(y = "W (P7)",
    x = "Peptide-binding pocket") +
  theme_classic() + scale_fill_manual(values=palette_SVE) + scale_colour_manual(values=c("black", "grey")) + scale_y_continuous(limits=c(-0.5, max(abs_genes$omega)))

k

l <- ggplot(abs_genes[abs_genes$pocket=="P9",], aes(x = species, y = omega, col = class, fill=species)) +geom_hline(yintercept = 1, linetype = "dotted", color = "black", alpha=0.5) +
  geom_boxplot() +
   labs(y = "W (P9)",
    x = "Peptide-binding pocket") +
  theme_classic() + scale_fill_manual(values=palette_SVE) + scale_colour_manual(values=c("black", "grey")) + scale_y_continuous(limits=c(-0.5, max(abs_genes$omega)))

l

m <- ggplot(abs_genes[abs_genes$pocket=="P10",], aes(x = species, y = omega, col = class, fill=species)) +geom_hline(yintercept = 1, linetype = "dotted", color = "black", alpha=0.5) +
  geom_boxplot() +
   labs(y = "W (P10)",
    x = "Peptide-binding pocket") +
  theme_classic() + scale_fill_manual(values=palette_SVE) + scale_colour_manual(values=c("black", "grey")) + scale_y_continuous(limits=c(-0.5, max(abs_genes$omega)))

m

n <- ggplot(abs_genes[abs_genes$pocket=="",], aes(x = species, y = omega, col = class, fill=species)) +geom_hline(yintercept = 1, linetype = "dotted", color = "black", alpha=0.5) +
  geom_boxplot() +
   labs(y = "W (non-ABS)",
    x = "Peptide-binding pocket") +
  theme_classic() + scale_fill_manual(values=palette_SVE) + scale_colour_manual(values=c("grey", "grey")) + scale_y_continuous(limits=c(-0.5, max(abs_genes$omega)))

n

final_per_pocket <- g+h+i+j+k+l+m+n + plot_layout(ncol=2, guides="collect")
final_per_pocket

ggsave("Pocket_omega.pdf", final_per_pocket)

abs_genes$pval_groups <- paste0(abs_genes$species,abs_genes$pocket)
pvals <- pairwise.t.test(abs_genes$omega, abs_genes$pval_groups, p.adjust.method = "BH")

#### Greater than 0

for (i in unique(abs_genes$pocket)) {
  subset_data <- abs_genes[
    abs_genes$species == "AI" & abs_genes$pocket == i,
  ]$omega
  
  print(i)
  print(t.test(subset_data, mu = 1, alternative = "greater"))
}
