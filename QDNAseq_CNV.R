
##import libraries
library(QDNAseq)
library(QDNAseq.hg19)
library(DNAcopy)
library(GenomicRanges)

bin_size <- 50
#obtain bin annotations for hg19 with a bin size of 15kb
bins<-getBinAnnotations(binSize=bin_size)
bins

Sample_dir <- "/network/NIRB_Output/370646_NIRB_53_Results/BAMs"

# List all files ending in .abra.sorted.bam
bam_list <- list.files(
  path = Sample_dir,
  pattern = "*\\.abra\\.sorted\\.bam$",
  #pattern = "\\.bam$",
  full.names = TRUE
)



for (x in bam_list) {
  tryCatch({
    bam_filename <- basename(x)

    sample_name <- sub(
      "^(.+_S[0-9]+)_L[0-9]+.*$",
      "\\1",
      bam_filename
    )

    print(paste0("Processing ", sample_name))


    
    #obtain read counts for the BAM file using the bin annotations
    readCounts<-binReadCounts(bins,bamfiles=x)

    #
    readCountsFiltered<-applyFilters(readCounts,residual=TRUE,blacklist=TRUE)

    #
    readCountsFiltered<-estimateCorrection(readCountsFiltered)

    #
    copyNumbers <- correctBins(readCountsFiltered)
    print(copyNumbers)

    #
    copyNumbersNormalized <- normalizeBins(copyNumbers)
    copyNumbersSmooth <- smoothOutlierBins(copyNumbersNormalized)

    #
    copyNumbersSegmented <- segmentBins(copyNumbersSmooth, transformFun="sqrt")

   
    #
    copyNumbersCalled <- callBins(copyNumbersSegmented)

    # Add gene name annotations


    outdir <- "/network/NIRB_Output/370646_NIRB_53_Results/QDNAseq/Segments"
    #
    pdf(file.path(outdir, paste0(sample_name, "_BS", bin_size, ".pdf")))
    plot(copyNumbersSegmented, main = paste0(sample_name, " Normalised to median"), ylim = c(-6, 6))
    dev.off()

    exportBins(copyNumbersSegmented, file = file.path(outdir, paste0(sample_name, "_BS", bin_size, "_sample_segments.tsv")), format = "tsv", type = "segments")


    outdir <- "/network/NIRB_Output/370646_NIRB_53_Results/QDNAseq/VCFs"

    #export VCF into the specified outdir
    exportBins(copyNumbersCalled, file = file.path(outdir, paste0(sample_name, "_BS", bin_size, "_copyNumbersCalled.vcf")), format = "vcf")
   
    outdir <- "/network/NIRB_Output/370646_NIRB_53_Results/QDNAseq/CopyNumbers"

    exportBins(copyNumbers, file = file.path(outdir, paste0(sample_name, "_BS", bin_size, "_sample_bins.tsv")), format = "tsv", type = "copynumber")

    #write.csv(annotated_output,
    #  file = file.path(out_dir, paste0(sample_name, "_segmented.csv")),
    #  row.names = FALSE)


  }, error = function(e) {
    message("ERROR on file: ", x)
    message("  Reason: ", conditionMessage(e))
  })
}
