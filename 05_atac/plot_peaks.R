
library("wiggleplotr")
library("GenomicRanges")
library("GenomicFeatures")
library("biomaRt")
library("dplyr")
library(ggplot2)
library(data.table)

namescolours = read.csv('~/Documents/03_Bioinformatics/IBC1058/naming_colour_table.csv')
COL = namescolours$HEX
plot(NULL, xlim=c(0,length(COL)), ylim=c(0,1), 
     xlab='', ylab="", xaxt="n", yaxt="n")
rect(0:(length(COL)-1), 0, 1:length(COL), 1, col=COL)



files = list.files('/Users/paulSK/Documents/03_Bioinformatics/IBC1058/230509_atac/bigwigs/', pattern='bigWig', full.names = T)
files
#track_data = data.frame(sample_id = c('Culture ++', 'Culture +-', 'Culture --'), track_id = rep('ERBB2', 3),scaling_factor = c(0.0073178, 0.00588461, 0.00696543), bigWig = files)
track_data = data.frame(sample_id = c('Culture ++', 'Culture +-', 'Culture --'),scaling_factor = c(0.0073178, 0.00588461, 0.00696543),colour_group = factor(c("+/+","+/-","-/-"), levels = c("+/+","+/-","-/-")), bigWig = files)

outdir="~/Documents/03_Bioinformatics/IBC1058/230509_atac/plots/"
dir.create(outdir)
# download genome annotations (exoxns and transcripts from ensembl)

#proxy settings if inside dkfz network
Sys.setenv(http_proxy='http://www-int.dkfz-heidelberg.de:80')
Sys.setenv(https_proxy='http://www-int.dkfz-heidelberg.de:80')

mart <- biomaRt::useEnsembl(biomart="ENSEMBL_MART_ENSEMBL")
#biomaRt::listDatasets(mart)
#txdb = makeTxDbFromBiomart(dataset="hsapiens_gene_ensembl")
#saveDb(txdb, "~/Documents/03_Bioinformatics/IBC1058/230509_atac/txdb.rds")
txdb = loadDb(file = "~/Documents/03_Bioinformatics/IBC1058/230509_atac/txdb.rds")
seqlevelsStyle(txdb) <- "UCSC"

# retrieve the exons and coding seuqences from downloaded txdb

exons = exonsBy(txdb, by = "tx", use.names = TRUE)
cdss = cdsBy(txdb, by = "tx", use.names = TRUE)


# retreive the transcript annotations as well
ensembl_mart = useMart("ENSEMBL_MART_ENSEMBL")
ensembl_dataset = useDataset("hsapiens_gene_ensembl",mart=ensembl_mart)

attributes = listAttributes(ensembl_dataset)
head(attributes)
selected_attributes = c("ensembl_transcript_id", "ensembl_gene_id", 
                        "external_gene_name", "strand", 
                        "gene_biotype", "transcript_biotype")
transcript_metadata = getBM(attributes = selected_attributes, mart = ensembl_dataset)
#rename the columns
transcript_metadata = dplyr::rename(transcript_metadata, 
                                    transcript_id = ensembl_transcript_id, 
                                    gene_id = ensembl_gene_id, 
                                    gene_name = external_gene_name)
head(transcript_metadata)



# load adapted function for plotting encode cCREs
load('~/Documents/03_Bioinformatics/IBC1058/230509_atac/plotTranscriptStructure2_function.Rdata')

# find canonical transcripts from ensembl https://www.ensembl.org/Homo_sapiens/Transcript/Summary?db=core;g=ENSG00000136997;r=8:127735434-127742951;t=ENST00000651626
#for(goi in c("ERBB2", "EPCAM", "MYCN", "NEUROD1")){
for(goi in c("MYC", "MYCN", "MYCL")){ 
  if(goi == "ERBB2") {
    canonical_tx = 'ENST00000269571' 
    } else if(goi == "EPCAM") {
      canonical_tx = 'ENST00000263735' 
    } else if(goi == "MYCN") {
      canonical_tx = 'ENST00000281043'
    } else if(goi == 'NEUROD1'){
      canonical_tx = 'ENST00000295108'
    } else if(goi == 'MYC'){
      canonical_tx = 'ENST00000621592'
    } else if(goi == 'MYCL'){
      canonical_tx = 'ENST00000372816'
    }
  
  goi_tx = transcript_metadata[transcript_metadata$transcript_id == canonical_tx,]
  
  goi_exons = exons[canonical_tx]
  
  goi_cdss = cdss[canonical_tx]
  
  # Define the genomic region of interest
  chr <- as.character(seqnames(goi_exons[[canonical_tx]]))[1]
  
  if(goi == 'NEUROD1'){
  start <- min(start(ranges(goi_exons[[canonical_tx]]))) - 4000
  end <- max(end(ranges(goi_exons[[canonical_tx]]))) + 5000
  } else {
    start <- min(start(ranges(goi_exons[[canonical_tx]]))) - 3000
    end <- max(end(ranges(goi_exons[[canonical_tx]]))) + 50
  }
  
  
  # create the coverage plot
  track_data$track_id = goi
  goip =plotCoverage(goi_exons, goi_cdss, 
                       transcript_metadata, 
                       track_data,
                       heights = c(2,1), 
                       fill_palette = c("#808080", "#FC9898", "#FC6666"), 
                       coverage_type = "both",
                       connect_exons = FALSE, 
                       transcript_label = T, 
                       rescale_introns = F, 
                       plot_fraction = 1,
                       return_subplots_list = T,
                       region_coords = c(start,end))
  
  # add legend to coverage plot
  goip[[1]] = goip[[1]] + theme(legend.position = "bottom") +
    theme(legend.key.size = unit(0.3, 'cm'), #change legend key size
          legend.key.height = unit(0.3, 'cm'), #change legend key height
          legend.key.width = unit(0.3, 'cm'), #change legend key width
          legend.title = element_text(size=8), #change legend title font size
          legend.text = element_text(size=6))
  
  #make x axis title smaller
  goip[[2]] = goip[[2]] +theme(axis.title = element_text(size=8))
  
  
  # plot ENCODE cCREs as well
  
  
  # Create a GRanges object for the genomic region
  region <- GRanges(seqnames = chr, ranges = IRanges(start, end))
  #import BED with cCRE annotations
  bedFile <- fread("~/Documents/03_Bioinformatics/IBC1058/230509_atac/encodeCcreCombined.bed")
  names(bedFile) = c('chrom',	'Start',	'End',	'name',	'score',	'strand',	'thickStart',	'thickEnd',	  'reserved',	'ccre',	'encodeLabel',	'zScore',	'ucscLabel',	'accessionLabel',	'description')
  bedFile
  
  # subset to only promoters
  #table(bedFile$ucscLabel)
  #bedFile = filter(bedFile, ucscLabel == 'prom')
  
  ccre_ranges = GRanges(bedFile)
  ccre_ranges = subsetByOverlaps(ccre_ranges, region)
  ccre_ranges
  
  # set as grangeslist (required for plotting in wiggleplotr package)
  ccre_ranges_list = GRangesList(ccre_ranges)
  names(ccre_ranges_list) = 'ENCODE_cCREs'
  
    plotting_annotations = dplyr::data_frame(transcript_id = names(ccre_ranges_list), 
                                             strand = wiggleplotr:::extractStrandsFromGrangesList  (ccre_ranges_list)) %>% 
      wiggleplotr:::prepareTranscriptAnnotations()
    transcript_struct = wiggleplotr:::prepareTranscriptStructureForPlotting(ccre_ranges_list, ccre_ranges_list  , plotting_annotations)
    

    
    
    tx_structure = plotTranscriptStructure2(transcript_struct, 
                                           c(start,end), F, '', T)
    tx_structure  = tx_structure + theme(legend.position = "bottom") +
      theme(legend.key.size = unit(0.3, 'cm'), #change legend key size
            legend.key.height = unit(0.3, 'cm'), #change legend key height
            legend.key.width = unit(0.3, 'cm'), #change legend key width
            legend.title = element_text(size=8), #change legend title font size
            legend.text = element_text(size=6))
    tx_structure
  
  
  
  ggpubr::ggarrange(goip[[1]], tx_structure,goip[[2]], ncol = 1, heights = c(1.5,1, 0.75), align = "v")
  
  ggsave(paste0(outdir,goi,"_bigwig_coverage.pdf"), width=8, height =5, dpi = 600)

}

# epcam

canonical_epcam = "ENST00000263735"
track_data$track_id = "EPCAM"

epcam_tx = transcript_metadata[transcript_metadata$transcript_id == canonical_epcam,]
epcam_exons = exons[canonical_epcam]
epcam_cdss = cdss[canonical_epcam]



# create the coverage plot
epcamp =plotCoverage(epcam_exons, epcam_cdss, 
                     transcript_metadata, 
                     track_data,
                     heights = c(2,1), 
                     fill_palette = c("#DC9E82","#151E3F","#3C7A89"), 
                     coverage_type = "area",
                     connect_exons = FALSE, 
                     transcript_label = T, 
                     rescale_introns = F, 
                     flanking_length = c(1000,50),
                     plot_fraction = 1,
                     return_subplots_list = T)
epcamp[[1]] + theme(legend.position = "bottom", legend.title = element_text("Culture"))
ggsave(paste0(outdir,"EPCAM_bigwig_coverage.pdf"), width=8, height =3.5, dpi = 600)



#mycn

canonical_mycn = "ENST00000281043"
track_data$track_id = "MYCN"

mycn_tx = transcript_metadata[transcript_metadata$transcript_id == canonical_mycn,]
mycn_exons = exons[canonical_mycn]
mycn_cdss = cdss[canonical_mycn]



# create the coverage plot

mycnp =plotCoverage(mycn_exons, mycn_cdss, 
                transcript_metadata, 
                track_data,
                heights = c(2,1), 
                fill_palette = c("#DC9E82","#151E3F","#3C7A89"), 
                coverage_type = "line",
                connect_exons = FALSE, 
                transcript_label = T, 
                rescale_introns = F, 
                flanking_length = c(1000,50),
                plot_fraction = 1,
                return_subplots_list = T)
mycnp[[1]] + theme(legend.position = "bottom", legend.title = element_text("Culture"))
ggsave(paste0(outdir,"MYCN_bigwig_coverage.pdf"), width=8, height =3.5, dpi = 600)

