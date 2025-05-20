log <- file(snakemake@log[[1]], open="wt")
sink(log)
sink(log, type="message")
rlang::global_entrace()

library(IRanges)
library(RnBeads)
library(wateRmelon)
library(RnBeads.hg38)
library(MethylSeekR)
library("GOstats")
library("LOLA")
library("simpleCache")
library("IRanges")
library("GenomicRanges")
assembly <- snakemake@params[["assembly"]]
if (assembly == "hg19" || assembly == "GRCh37"){
  assembly <- "hg19"
} else if (assembly == "hg38" || assembly == "GRCh38"){
  assembly <- "hg38"
} else if (assembly == "mm9" || assembly == "NCBIM37"){
  assembly <- "mm9"
} else if (assembly == "mm10" || assembly == "GRCm38"){
  assembly <- "mm10"
} else if (assembly == "rn5" || assembly == "Rnor_5.0"){
  assembly <- "rn5"
} else {
  cli_abort(c(
          "genome build not compatible with rnbeads:",
    "i" = 'available builds: "hg19", "hg38", "mm10", "mm9", "rn5"',
    "x" = "You've specicified: {assembly}"
  ))
}
# set parallelization
logger.start(fname=NA)
parallel.setup(snakemake@threads)
#set RNBeads options
rnb.options(
  assembly = assembly,
  analyze.sites = TRUE,
  import.bed.style = "bismarkCov",
  preprocessing = TRUE,
  filtering.coverage.threshold = 10,
  filtering.low.coverage.masking = TRUE,
  differential.site.test.method = "limma",
  differential.comparison.columns = "condition",
  export.to.csv = TRUE,
  identifiers.column="sample_name"
  )
if (snakemake@params[["switch_to_disk_backed"]] == "yes") {
  rnb.options(
    disk.dump.big.matrices=TRUE, # for putting very large matrices on the disk
    disk.dump.bigff=TRUE,
    enforce.memory.management=TRUE  
  )
}
logger.start(fname=NA)
parallel.setup(snakemake@threads)
rnb.options("differential.enrichment.go"=TRUE)
rnb.options("differential.enrichment.lola"=TRUE)

#Data import
rnb.initialize.reports(snakemake@output[["report"]])
logger.start(fname=NA)
#files <- read.bed.files(file.names = snakemake@input[["cov"]], sample.sheet = snakemake@input[["sample_annotation"]])
rnb.set <- rnb.execute.import(
  data.source=c(
    snakemake@params[["bed_dir"]],
    snakemake@input[["sample_annotation"]],
    "Sample_ID"
  ),
  data.type="bs.bed.dir"
)
#Quality Control
rnb.run.qc(rnb.set, snakemake@output[["report"]])
#Filtering

# Remove CpGs on sex chromosomes
rnb.set.filtered <- rnb.execute.sex.removal(rnb.set)$dataset
# SNP filtering allowing no SNPs in the probe sequence
rnb.set.filtered <- rnb.execute.snp.removal(rnb.set.filtered, snp="any")$dataset
# Remove sites containing NA for beta values
rnb.set.filtered <- rnb.execute.na.removal(rnb.set.filtered)$dataset
# Remove sites for which the beta values have low standard deviation
rnb.set.filtered <- rnb.execute.variability.removal(rnb.set.filtered, 0.005)$dataset
#Save object
save.rnb.set(rnb.set.filtered, snakemake@output[["rnbeads_set_filtered"]], archive = TRUE)
#Check number of CpG sites
nsites(rnb.set.filtered)
#Check N° samples
samples(rnb.set.filtered)
#Check phenodata
pheno(rnb.set.filtered)
#Extract Methylation ß-values
mm <- meth(rnb.set.filtered, type = "sites", row.names = TRUE)
#Check distribution of methylation values
pdf(snakemake@output[["site_histogram"]])
hist(mm, col="steelblue", breaks=50)
dev.off()
#Summarize region-level methylation values
summarized.regions(rnb.set.filtered)

# beta values at the first five gene promoters for the first three samples
mm_prom= meth(rnb.set.filtered, type="promoters", row.names=TRUE)
mm_genes= meth(rnb.set.filtered, type="genes", row.names=TRUE)
mm_tiling= meth(rnb.set.filtered, type="tiling", row.names=TRUE)
mm_cpg= meth(rnb.set.filtered, type="cpgislands", row.names=TRUE)
head(mm_prom)
#Get coordinates of sites and regions
annot.sites <- annotation(rnb.set.filtered)
head(annot.sites)
annot.prom <- annotation(rnb.set.filtered, type="promoters")
annot.genes <- annotation(rnb.set.filtered, type="genes")
annot.tiling <- annotation(rnb.set.filtered, type="tiling")
annot.cpg <- annotation(rnb.set.filtered, type="cpgislands")
head(annot.prom)
Matrix_sites = merge(annot.sites,mm, by.x="row.names", by.y="row.names")
Matrix_prom = merge(annot.prom,mm_prom, by.x="row.names", by.y="row.names")
Matrix_genes = merge(annot.genes,mm_genes, by.x="row.names", by.y="row.names")
Matrix_cpg = merge(annot.cpg,mm_cpg, by.x="row.names", by.y="row.names")
Matrix_tiling = merge(annot.tiling,mm_tiling, by.x="row.names", by.y="row.names")
#write annotated matrix
write.table(Matrix_sites, file = snakemake@output[["matrix_sites"]] ,sep ="\t")
write.table(Matrix_prom, file = snakemake@output[["matrix_prom"]], sep ="\t")
write.table(Matrix_genes, file = snakemake@output[["matrix_gene"]], sep ="\t")
write.table(Matrix_cpg, file = snakemake@output[["matrix_cpg"]], sep ="\t")
write.table(Matrix_tiling, file = snakemake@output[["matrix_tiling"]], sep ="\t")
# Immune Cell Content Estimation
immune.content <- rnb.execute.lump(rnb.set.filtered)
immune = as.data.frame(immune.content)
write.table(immune,file = snakemake@output[["immune_content"]])

#Exploratory Analysis
rnb.run.exploratory(rnb.set.filtered, snakemake@output[["report"]])

#Plotting Methylation Value Distributions
#rnb.plot.betadistribution.sampleGroups(meth(rnb.set.filtered),
#rnb.sample.groups(rnb.set.filtered)[["Sample_Group"]], "pcfDNA or hcfDNA")

#Generating Locus Profile Plots (aka Genome-Browser-Like Views)
# Coordinates around the HOXD3 locus
#chrom <- "chr2"
#start <- 177010000
#end <- 177040000
#sample.grouping <- rnb.sample.groups(rnb.set.filtered)[[1]]
#rnb.plot.locus.profile(rnb.set.filtered, chrom, start, end, grps=sample.grouping)

#Differential Methylation Analysis
#Differential analysis accross all regions and sites

cmp.cols <- "condition"
reg.types <- c("genes", "promoters")
diffmeth <- rnb.execute.computeDiffMeth(rnb.set.filtered, cmp.cols,region.types=reg.types)
comparison <- get.comparisons(diffmeth)[1]
rnb.options("differential.enrichment.go"=TRUE)
rnb.options("differential.enrichment.lola"=TRUE)
enrich.go <- performGoEnrichment.diffMeth(rnb.set.filtered, diffmeth, verbose=TRUE)

enrich.table.go_bp <- enrich.go[["region"]][[comparison]][["BP"]][["promoters"]][["rankCut_500"]][["hyper"]]
GO_BP <- as.data.frame(summary(enrich.table.go_bp))
write.table(GO_BP, file = snakemake@output[["go_bp"]])

enrich.table.go_mf <- enrich.go[["region"]][[comparison]][["MF"]][["promoters"]][["rankCut_500"]][["hyper"]]
GO_MF <- as.data.frame(summary(enrich.table.go_mf))
write.table(GO_MF, file = snakemake@output[["go_mf"]])
#Pathway_plot
#data <- read.delim("Go_pathway_plot.txt", sep ="\t", header = TRUE, stringsAsFactors = FALSE)
#head(data)
#S1<- ggplot(data, aes(x= Group, y=Pathway, size=OddsRatio, color=Pvalue, group=Group)) + geom_point(alpha = 0.8) + 
#  theme_classic()
#S1 
#S1 = S1+scale_color_gradient(low = "darkgreen",  high = "red", space = "Lab", limit = c(0.000000000000000007, 
                                                                                          0.002))
#S1 = S1+scale_size(range = c(2, 8)) + theme(text=element_text(size=12,  family="arial"))
#S1
