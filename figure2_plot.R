if (!requireNamespace("BiocManager", quietly = TRUE))
	install.packages("BiocManager")
BiocManager::install("karyoploteR")

library(biomaRt)
library(regioneR)
library(karyoploteR)
library(dplyr)
library(gtools)

gene.symbols <- c("FMN2", "CDK19", "RP1L1", "SVIL", "p2RX", "MORN3", "COL4A2") #update gene names here
ensembl <- useEnsembl(biomart="ensembl", dataset="hsapiens_gene_ensembl")
genes <- toGRanges(getBM(attributes=c('chromosome_name', 'start_position', 'end_position', 'hgnc_symbol'),
                         filters = 'hgnc_symbol', values = gene.symbols, mart = ensembl)) 
seqlevelsStyle(genes) <- "UCSC"

probes_filepath <- "/Users/Delaney_Smith_1/Desktop/ibd_metformin_probes.csv" #file path change
probes <- read.table(probes_filepath, sep = "\t", header = TRUE, stringsAsFactors = FALSE)

probes_reformat <- probes %>%
  dplyr::select("ProbeChr", "Probe_bp", "ProbeName", "b_ivw", "EWAS_hits") %>%
  dplyr::rename(chr = "ProbeChr", pos = "Probe_bp") %>%
  mutate(chr = paste0("chr", chr)) %>%
  mutate(color = ifelse(as.double(b_ivw) >= 0, "green", "red")) %>%
  mutate(
    shape = case_when(
      EWAS_hits == 1 ~ "■",
      EWAS_hits == 2 ~ "●",
      EWAS_hits == 3 ~ "▲",
      EWAS_hits == "1,2,3" ~ "◆"
    )
  ) %>%
  dplyr::select("ProbeName", "chr", "pos", "color", "shape", "b_ivw")
  
gr_probes <- GRanges(seqnames = probes_reformat$chr,
                             ranges = IRanges(start = probes_reformat$pos,
                                              end = probes_reformat$pos),
                             ProbeName = probes_reformat$ProbeName,
                             color = probes_reformat$color,
                             shape = probes_reformat$shape)

gene_regions <- as.data.frame(genes)
gene_regions <- subset(gene_regions, seqnames %in% probes_reformat$chr)

# gr_gene_regions <- GRanges(seqnames = gene_regions$seqnames,
#                            ranges = IRanges(start = gene_regions$start,
#                                             end = gene_regions$end),
#                            width = gene_regions$width,
#                            strand = gene_regions$strand,
#                            hgnc_symbol = gene_regions$hgnc_symbol)

gr_gene_regions <- GRanges(
  seqnames = gene_regions$seqnames,
  ranges = IRanges(start = gene_regions$start, end = gene_regions$end),
  strand = gene_regions$strand,
  hgnc_symbol = gene_regions$hgnc_symbol
)

cairo_pdf("~/Desktop/metformin_Ideogram.pdf", width = 8, height = 4)
#png("~/Desktop/metformin_Ideogram.png", width = 3200, height = 2400, res = 300)
pp <- getDefaultPlotParams(plot.type=2)
#pp$data1outmargin <- 60

kp <- plotKaryotype(genome = "hg38", chromosomes = mixedsort(unique(probes_reformat$chr)),
                    plot.type = 2, plot.params = pp)
kpAddBaseNumbers(kp, add.units=TRUE, cex = 0.7)

kpPlotMarkers(kp, data=gr_probes, labels=probes_reformat$shape, 
              x=probes_reformat$pos, label.color = probes_reformat$color,
              text.orientation = "vertical", cex = 1, label.margin = 0, 
              r0=0, r1=0.7, data.panel = 1)

kpPlotMarkers(
  kp,
  data = gr_gene_regions,
  labels = gr_gene_regions$hgnc_symbol,
  text.orientation = "horizontal",
  adjust.label.position = TRUE,
  max.iter = 5000,
  label.dist = 0.04,
  label.margin = 60,
  line.color = "#D3D3D3",
  cex = 0.8,
  data.panel = 2
)


kpPlotRegions(kp, data=gene_regions, col= "#bfe0f4", data.panel = "ideogram", 
              layer.margin = 0, r0=0, r1=1)

# kpRect(kp, chr=gene_regions$seqnames, x0=gene_regions$start, x1=gene_regions$end,
#        y0=0, y1=1, col="#AAFFCBDD", data.panel="ideogram")

dev.off()

##############not currently using below this

#png("~/Desktop/Statins_Ideogram_Black.png", width = 3200, height = 2400, res = 300)

cairo_pdf("~/Desktop/Statins_Ideogram_Black.pdf", width = 8, height = 4)
pp <- getDefaultPlotParams(plot.type=2)

kp <- plotKaryotype(genome = "hg38", chromosomes = mixedsort(unique(probes_reformat$chr)), 
                    plot.type = 2, plot.params = pp)
kpAddBaseNumbers(kp, add.units=TRUE, cex = 0.7)

kpPlotMarkers(kp, data=gr_probes, labels=rep("●", length(probes_reformat$shape)), 
              x=probes_reformat$pos, label.color = "black",
              text.orientation = "horizontal", cex = 1, label.margin = 0, 
              r0=0, r1=0.7, data.panel = 1)

kpPlotMarkers(kp, data=gr_gene_regions, labels=gr_gene_regions$hgnc_symbol, 
              text.orientation = "horizontal", adjust.label.position = TRUE, 
              max.iter = 5000, label.dist=0.02,
              line.color = "#D3D3D3", r1=0.5, cex=1, data.panel = 2,
              label.margin = 20)

kpPlotRegions(kp, data=gene_regions, col= "#bfe0f4", data.panel = "ideogram", 
              layer.margin = 0, r0=0, r1=1)

# kpRect(kp, chr=gene_regions$seqnames, x0=gene_regions$start, x1=gene_regions$end,
#        y0=0, y1=1, col="#AAFFCBDD", data.panel="ideogram")

dev.off()
