vcf_dir = 'data/01_vcfs/'

library(data.table)
library(stringr)

# Derive a clean sample name from filename, robust to your patterns
.clean_sample <- function(path){
  s <- basename(path)
  # drop everything from first "_somatic_functional" onward
  s <- sub("_somatic_functional.*$", "", s)
  # drop project prefix, if present
  s <- sub("^N9SB5N_", "", s)
  # drop trailing control/buffy descriptor if it slipped into name
  s <- sub("([_-]buffy.*)$", "", s, ignore.case = TRUE)
  s <- sub("[_-]+$", "", s)
  s <- sub("-01",'',s)
  s
}

# Find a column by any of several candidate names (case-insensitive regex)
.find_col <- function(nms, patterns){
  ix <- which(sapply(patterns, function(p) any(grepl(p, nms, ignore.case = TRUE))))
  if(length(ix)==0) return(NA_character_)
  # Return the first concrete column name that matches the first matching pattern
  for(p in patterns){
    m <- grep(p, nms, ignore.case = TRUE, value = TRUE)
    if(length(m)) return(m[1])
  }
  NA_character_
}

# Normalise consequence strings and rank by severity (smaller = more severe)
.norm_cons <- function(x){
  y <- tolower(trimws(x))
  y <- gsub("\\s+", " ", y)
  # common normalisations
  y <- gsub("non frameshift", "nonframeshift", y)
  y <- gsub("frame shift", "frameshift", y)
  y <- gsub("stop gain", "stopgain", y)
  y <- gsub("stop loss", "stoploss", y)
  y
}

.severity_rank <- function(cons){
  # ordering roughly: truncating > frameshift > splice > missense > inframe > synonymous > exonic/other
  cons <- .norm_cons(cons)
  map <- c(
    "stopgain"=1, "stoploss"=1, "nonsense"=1,
    "frameshift insertion"=2, "frameshift deletion"=2, "frameshift indel"=2, "frameshift"=2,
    "splicing"=3, "splice_site"=3, "splice site"=3,
    "nonsynonymous snv"=4, "missense"=4, "missense mutation"=4,
    "nonframeshift insertion"=5, "nonframeshift deletion"=5, "inframe insertion"=5, "inframe deletion"=5, "inframe"=5,
    "synonymous snv"=6, "synonymous"=6,
    "exonic"=7, "utr"=8, "intronic"=9, "intergenic"=10
  )
  # exact match first; if not matched, try startsWith
  out <- rep(7L, length(cons)) # default to 'exonic-like'
  for (i in seq_along(cons)){
    if(cons[i] %in% names(map)) { out[i] <- map[[cons[i]]]; next }
    # try prefix matches
    hits <- names(map)[startsWith(cons[i], names(map))]
    if(length(hits)) out[i] <- map[[hits[1]]]
  }
  out
}

parse_one_file <- function(path, genes_interest){
  smp <- .clean_sample(path)
  dt  <- tryCatch(
    fread(path, data.table = TRUE, skip = "#CHROM", showProgress = FALSE),
    error = function(e) fread(path, data.table = TRUE, showProgress = FALSE)
  )
  if(nrow(dt)==0){
    return(data.table(sample=smp, gene=genes_interest, has_mut=0L, best_class=NA_character_))
  }
  
  nms <- names(dt)
  gene_col <- .find_col(nms, c("^GENE$", "Gene", "SYMBOL", "Gene[._]refGene", "Gene[._]ensGene"))
  if(is.na(gene_col)){
    at_col <- .find_col(nms, c("ANNOVAR_TRANSCRIPTS","Transcript"))
    if(!is.na(at_col)){
      dt[, GENE := sub("^([^:,;]+).*","\\1", get(at_col))]
      gene_col <- "GENE"
    }
  }
  if(is.na(gene_col) || !(gene_col %in% names(dt))){
    warning("No gene column in ", path)
    return(data.table(sample=smp, gene=genes_interest, has_mut=0L, best_class=NA_character_))
  }
  
  cons_col <- .find_col(nms, c("EXONIC_CLASSIFICATION","ExonicFunc","ANNOVAR_FUNCTION"))
  if(is.na(cons_col)) dt[, CONS := NA_character_] else dt[, CONS := get(cons_col)]
  
  sel <- dt[, .(GENE_RAW = get(gene_col), CONS)]
  
  # Split multi-gene entries safely
  sel <- sel[, .(GENE = unlist(strsplit(as.character(GENE_RAW), "[,;]")), CONS), by=seq_len(nrow(sel))]
  sel[, GENE := trimws(GENE)]
  
  # Filter to genes of interest
  sel <- sel[GENE %in% genes_interest]
  if(nrow(sel)==0){
    return(data.table(sample=smp, gene=genes_interest, has_mut=0L, best_class=NA_character_))
  }
  
  # Normalise consequence
  sel[, CONS_NORM := .norm_cons(CONS)]
  sel[, sev := .severity_rank(CONS_NORM)]
  
  out <- sel[, .(
    has_mut = 1L,
    best_class = CONS_NORM[which.min(sev)][1]
  ), by=.(gene=GENE)]
  
  out[, sample := smp]
  setcolorder(out, c("sample","gene","has_mut","best_class"))
  
  # Pad missing
  missing <- setdiff(genes_interest, out$gene)
  if(length(missing)){
    out <- rbind(out,
                 data.table(sample=smp, gene=missing, has_mut=0L, best_class=NA_character_),
                 fill=TRUE)
  }
  out
}



# inputs
vcf_dir <- "data/01_vcfs"
#genes_interest <- c("TP53","RB1","MYC","PTEN","CTNNB1","APC","AXIN1","AXIN2","RNF43","ZNRF3")
genes_interest <- c("FGFR1", "FGFR2", "FGFR3", "FGFR4", paste0('FGF', c(1:10,19)))

files <- list.files(vcf_dir, pattern = "somatic_functional_.*\\.vcf(\\.gz)?$", full.names = TRUE)

# parse all
hits_list <- lapply(files, parse_one_file, genes_interest = genes_interest)
hits <- rbindlist(hits_list, use.names = TRUE, fill = TRUE)

# (A) Presence wide (0/1)
pres_long <- hits[, .(has_mut = as.integer(has_mut > 0)), by = .(gene, sample)]
pres_wide <- dcast(
  pres_long, 
  gene ~ sample, 
  value.var = "has_mut", 
  fun.aggregate = max,   # take max → 0 stays 0, >=1 becomes 1
  fill = 0
)

# (B) Best class wide (string labels)
# ensure one label per (gene,sample) already; dcast with fill=""
class_long <- hits[, .(best_class = ifelse(is.na(best_class), "", best_class)), by = .(gene, sample)]
class_collapsed <- class_long[
  , .(best_class = {
       vals <- best_class[!is.na(best_class) & best_class != ""]
       if(length(vals) == 0) "" else vals[which.min(.severity_rank(vals))][1]
     }),
  by=.(gene, sample)
]

class_wide <- dcast(class_collapsed,
                    gene ~ sample,
                    value.var = "best_class",
                    fill = "")


# write out
dir.create("data/revisions/WGS/FGF", recursive = TRUE, showWarnings = FALSE)
fwrite(hits,       "data/revisions/WGS/FGF/mutation_hits_long.tsv", sep = "\t")
fwrite(pres_wide,  "data/revisions/WGS/FGF/mutation_presence_matrix.tsv", sep = "\t")
fwrite(class_wide, "data/revisions/WGS/FGF/mutation_class_matrix.tsv",    sep = "\t")







# build oncoplot

parse_cnv_genemetrics <- function(path){
  smp <- sub("_genemetrics\\.txt$", "", basename(path))
  dt  <- fread(path)
  
  # Find gene column
  gcol <- grep("gene", names(dt), ignore.case=TRUE, value=TRUE)[1]
  if(is.na(gcol)) return(NULL)
  setnames(dt, gcol, "gene")
  
  # Determine CNV state
  if("log2" %in% names(dt)){
    dt[, state := fifelse(log2 >= 0.9, "AMP",
                          fifelse(log2 >= 0.3, "GAIN",
                                  fifelse(log2 <= -0.7, "DEL", "NEUT")))]
  } else if("cn" %in% names(dt)){
    dt[, state := fifelse(cn >= 6, "AMP",
                          fifelse(cn >= 3, "GAIN",
                                  fifelse(cn <= 1, "DEL", "NEUT")))]
  } else {
    return(NULL)
  }
  
  dt[, sample := smp]
  dt[, .(sample, gene, cnv_state=state)]
}

# long mutation table
mut_long <- melt(class_wide, id.vars="gene", variable.name="sample", value.name="mut_class")

# CNV
cnv_files <- list.files("data/04_CNVkit/results", pattern="genemetrics\\.txt$", full.names=TRUE)
cnv_long  <- rbindlist(lapply(cnv_files, parse_cnv_genemetrics), use.names=TRUE, fill=TRUE)

# filter CNVs to same gene list
cnv_long  <- cnv_long[gene %in% mut_long$gene]

# merge
comb <- merge(mut_long, cnv_long, by=c("gene","sample"), all=TRUE)
comb[is.na(mut_class), mut_class := ""]
comb[is.na(cnv_state), cnv_state := "NEUT"]

# decide event
comb[, event := fifelse(mut_class!="", mut_class,
                        fifelse(cnv_state %in% c("DEL","GAIN","AMP"), cnv_state, "NEUT"))]

# normalise naming
norm_sample <- function(s){
  s <- sub("^N9SB5N_", "", s)              # drop project prefix if present
  s <- sub("[-_]01.*$", "", s)             # drop trailing run bits like "-01_buffy-coat1-01"
  s <- sub("_merged.*$", "", s)            # drop _merged.* tails
  s <- sub("[._-]+$", "", s)               # strip dangling separators
  s
}



# wide event matrix
event_mat <- dcast(comb, gene ~ sample, value.var="event", fill="NEUT")



# Oncoplot with Complex Heatmap

library(ComplexHeatmap)
library(circlize)

M <- as.matrix(event_mat[,-1,with=FALSE])
rownames(M) <- event_mat$gene

# Define colours
cols <- c(
  "NEUT"="white",
  "DEL"="royalblue",
  "GAIN"="orange",
  "AMP"="red3",
  "nonsynonymous snv"="tomato",
  "frameshift"="purple",
  "frameshift insertion"="purple",
  "frameshift deletion"="purple",
  "stopgain"="black",
  "stoploss"="black",
  "splicing"="goldenrod",
  "synonymous snv"="grey80",
  "inframe deletion"="chocolate",
  "inframe insertion"="chocolate"
)

# Handle unexpected labels
unk <- setdiff(unique(as.vector(M)), names(cols))
if(length(unk)) cols <- c(cols, setNames(rep("grey90", length(unk)), unk))

pdf("data/revisions/WGS/FGF/oncoplot_drivers.pdf", width=8, height=5)
Heatmap(M, name="Alteration", col=cols,
        cluster_rows=FALSE, cluster_columns=FALSE,
        rect_gp=gpar(col="grey85", lwd=0.4),
        row_names_side="left", column_names_rot=45)
dev.off()

