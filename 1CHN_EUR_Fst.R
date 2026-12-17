
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(adegenet)
library(hierfstat)
library(ggrepel)
library(scales)
ILCCO<-read.table('ILCCO.imputed.HLA.genotype.txt',h=T)
NJLCC<-read.table('All23116_HLA_I.WGS3020.Pgroup_2_4field.2field.HLAmarker.tsv.imgt3600.2field.updated.txt',h=T)
ILCCO[ILCCO==0]<-NA
NJLCC[NJLCC==0]<-NA

NJLCC$Population <- "Chinese"
ILCCO$Population <- "European"

NJLCC$Sample <- paste0("CN_", NJLCC$Sample)
ILCCO$Sample <- paste0("EU_", ILCCO$Sample)
hla_loci <- c(
  "A",
  "B",
  "C",
  "DPA1",
  "DPB1",
  "DQA1",
  "DQB1",
  "DRB1"
)



make_genotype_df <- function(dat, loci) {
  out <- data.frame(
    Sample = dat$Sample,
    Population = dat$Population
  )
  for (locus in loci) {
    a1 <- dat[[paste0(locus, "_1")]]
    a2 <- dat[[paste0(locus, "_2")]]
    out[[locus]] <- paste(
      a1,
      a2,
      sep = "/"
    )

    out[[locus]][
      is.na(a1) | is.na(a2)
    ] <- NA
  }
  out
}

hla_all <- bind_rows(
  NJLCC,
  ILCCO
)
geno_df <- make_genotype_df(
  hla_all,
  hla_loci
)


genind_all <- df2genind(
  geno_df[, hla_loci],
  sep = "/",
  ploidy = 2,
  type = "codom",
  ind.names = geno_df$Sample,
  pop = as.factor(geno_df$Population),
  NA.char = NA
)

hf_data <- genind2hierfstat(genind_all)
fst_result <- basic.stats(
  hf_data,
  diploid = TRUE
)
loc_names <- locNames(genind_all)

rownames(fst_result$perloc)<-loc_names

         Ho     Hs     Ht    Dst    Htp   Dstp    Fst   Fstp    Fis   Dest
A    0.8633 0.8845 0.9058 0.0213 0.9271 0.0426 0.0235 0.0459 0.0240 0.3686
B    0.9334 0.9500 0.9637 0.0138 0.9775 0.0275 0.0143 0.0281 0.0175 0.5499
C    0.8943 0.9107 0.9264 0.0158 0.9422 0.0315 0.0170 0.0335 0.0180 0.3531
DPA1 0.4658 0.4932 0.5910 0.0978 0.6889 0.1956 0.1655 0.2840 0.0557 0.3860
DPB1 0.7706 0.7933 0.8502 0.0570 0.9072 0.1139 0.0670 0.1256 0.0286 0.5510
DQA1 0.8087 0.8250 0.8350 0.0100 0.8450 0.0200 0.0120 0.0237 0.0197 0.1143
DQB1 0.8684 0.8855 0.8978 0.0123 0.9101 0.0246 0.0137 0.0271 0.0192 0.2152
DRB1 0.9102 0.9284 0.9429 0.0145 0.9574 0.0290 0.0154 0.0303 0.0196 0.4051





library(ggplot2)
library(dplyr)


hs_fst <- fst_result$perloc %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Locus") %>%
  select(Locus, Hs, Fst) %>%
  mutate(
    group = ifelse(
      Locus %in% c("DPA1", "DPB1"),
      "HLA-DP",
      "Other"
    )
  )

ggplot(hs_fst,aes(x = Hs, y = Fst)) +
  geom_point(
    aes(fill = group),
    shape = 21,
    size = 8,
    color = "white",
    stroke = 2
  ) +
  
  geom_text(
    aes(label = Locus,color = group),
    nudge_x = 0.008,
    nudge_y = 0.004,size = 4.0,fontface = "bold"
  ) +
  scale_fill_manual(
    values = c(
      "HLA-DP" = "#D55E00",
      "Other"  = "#4C78A8"
    )
  )+
  scale_x_continuous(
    name = "Within-population diversity (Hs)",
    limits = c(0.45, 0.98),
    breaks = seq(0.5, 0.95, 0.1),
    expand = c(0.015, 0.015)
  ) +
  
  scale_y_continuous(
    name = "Between-population differentiation (FST)",
    limits = c(0, 0.18),
    breaks = seq(0, 0.15, 0.05),
    expand = c(0, 0)
  ) +
  theme_classic(base_size = 13) +
  theme(
    text = element_text(,color = "black"),
    axis.title = element_text(size = 14,face = "bold"),
    axis.text = element_text(size = 11.5,color = "black"),
    axis.line = element_line(linewidth = 0.55,color = "black"),
    axis.ticks = element_line(linewidth = 0.5,color = "black"),
    axis.ticks.length = unit(2, "mm"),
    legend.position = "none",
    plot.margin = margin(8, 12, 8, 8)
  )






