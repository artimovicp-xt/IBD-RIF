# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

root=normalizePath('.',winslash='/');rev=file.path(root,'Revision_2026-11-15');o=file.path(root,'out')
library(Biobase);library(limma)
for (id in c('GSE111974','GSE103465')) {
  dest <- file.path(rev,'external',id)
  con <- gzfile(file.path(dest,paste0(id,'_series_matrix.txt.gz')))
  lines <- readLines(con)
  close(con)
  z <- lines[(match('!series_matrix_table_begin',lines)+1):(match('!series_matrix_table_end',lines)-1)]
  a <- read.delim(text=z,check.names=FALSE,colClasses="character")
  x <- as.matrix(a[-1]);rownames(x) <- a[[1]];storage.mode(x) <- 'double'
  meta <- read.delim(file.path(dest,'included_samples.tsv'),row.names='sample_id')
  meta <- meta[colnames(x),,drop=FALSE]
  stopifnot(identical(colnames(x),rownames(meta)),!anyDuplicated(colnames(x)),all(is.finite(x)))
  group <- ifelse(grepl('RIF',meta$title,ignore.case=TRUE),'RIF','Fertile')
  stopifnot(all(table(group)>=3))
  cat(id,' range=',range(x),' quantiles=',quantile(x,c(.01,.5,.99)),'\n')
  # Processed data are already normalized; only log2 linear intensities when needed.
  transformed <- FALSE
  if (quantile(x,.99)>100 || (max(x)-min(x)>50 && quantile(x,.25)>0)) {
    x <- log2(pmax(x,1)); transformed <- TRUE
  }
  platform <- if(id=='GSE111974') 'GPL17077' else 'GPL16043'
  ann <- read.delim(file.path(dest,paste0(platform,'_annotation.tsv')),check.names=FALSE,quote='',stringsAsFactors=FALSE)
  symbolcol <- if ('GENE_SYMBOL'%in%names(ann)) 'GENE_SYMBOL' else 'Gene Symbol'
  symbols <- trimws(ann[[symbolcol]][match(rownames(x),ann$ID)])
  keep <- !is.na(symbols)&nzchar(symbols)&!grepl('///|;| // ',symbols)
  x <- x[keep,,drop=FALSE]; symbols <- symbols[keep]
  # Highest mean probe, selected without group labels.
  ord <- order(-rowMeans(x),rownames(x)); x <- x[ord,,drop=FALSE]; symbols <- symbols[ord]
  keep <- !duplicated(symbols); x<-x[keep,,drop=FALSE]; symbols<-symbols[keep]; rownames(x)<-symbols
  group <- factor(group,levels=c('Fertile','RIF'))
  design <- model.matrix(~group)
  fit <- eBayes(lmFit(x,design),trend=TRUE)
  de <- topTable(fit,coef='groupRIF',number=Inf,sort.by='none')
  de$Gene_symbol <- rownames(de)
  write.table(de,file.path(o,paste0(id,'.tsv')),sep='\t',quote=F,row.names=F)
}
if ("--arrays-only" %in% commandArgs(TRUE)) quit(save="no")
library(DESeq2);library(org.Hs.eg.db)
dest=file.path(rev,'external/GSE305811')
meta<-read.delim(file.path(dest,'metadata_1.tsv'),check.names=FALSE)
print(table(meta[['condition:ch1']]))
meta$included<-tolower(meta[['condition:ch1']])%in%c('rif','control')
meta$exclusion_reason<-ifelse(meta$included,'included: RIF versus control','EIN group outside comparison')
meta<-meta[meta$included,,drop=FALSE];rownames(meta)<-meta$geo_accession
rawfiles<-list.files(file.path(dest,'raw'),pattern='htseq_count.*gz$',full.names=TRUE)
tabs<-lapply(meta$geo_accession,function(id){f<-rawfiles[startsWith(basename(rawfiles),paste0(id,'_'))];stopifnot(length(f)==1);read.delim(gzfile(f),check.names=FALSE)})
stopifnot(all(vapply(tabs,function(d)identical(d[[1]],tabs[[1]][[1]]),logical(1))))
cts<-do.call(cbind,lapply(tabs,function(d)d[[2]]));rownames(cts)<-tabs[[1]][[1]];colnames(cts)<-meta$geo_accession
stopifnot(all(is.finite(cts)),all(cts>=0),all(cts==round(cts)),!anyDuplicated(rownames(cts)))
meta$condition<-factor(ifelse(tolower(meta[['condition:ch1']])=='rif','RIF','Control'),levels=c('Control','RIF'))
cts<-cts[rowSums(cts)>=10,,drop=FALSE]
dds<-DESeqDataSetFromMatrix(cts,meta,~condition);dds<-DESeq(dds,quiet=TRUE)
r<-as.data.frame(results(dds,contrast=c('condition','RIF','Control')))
r$Ensembl<-rownames(r)
write.table(r,file.path(o,'P5.tsv'),sep='\t',quote=F,row.names=F)

read_raw_counts <- function(local_file, outdir) {
  if (is.null(local_file)) {
    local_file <- file.path(outdir, "GSE158958_counts_exp2.txt.gz")

  }
  if (!file.exists(local_file)) stop("Count file does not exist: ", local_file)

  con <- if (grepl("\\.gz$", local_file, ignore.case = TRUE)) gzfile(local_file) else local_file
  tab <- read.delim(con, check.names = FALSE, stringsAsFactors = FALSE)
  if (ncol(tab) < 3L) stop("Count table has fewer than two sample columns.")

  gene_id <- as.character(tab[[1]])
  count_df <- tab[-1]
  count_mat <- as.matrix(count_df)
  storage.mode(count_mat) <- "numeric"
  if (anyNA(count_mat) || any(count_mat < 0)) {
    stop("Count matrix contains missing or negative values.")
  }
  if (any(abs(count_mat - round(count_mat)) > 1e-8)) {
    stop("Input is not an integer raw-count matrix; DESeq2 was not run.")
  }
  count_mat <- round(count_mat)
  rownames(count_mat) <- gene_id
  count_mat
}

map_and_collapse_symbols <- function(counts) {
  ids <- rownames(counts)
  numeric_fraction <- mean(grepl("^[0-9]+$", ids))
  ensembl_fraction <- mean(grepl("^ENSG[0-9]+", ids))

  if (numeric_fraction > 0.8) {
    symbols <- mapIds(org.Hs.eg.db, keys = ids, keytype = "ENTREZID",
                      column = "SYMBOL", multiVals = "first")
  } else if (ensembl_fraction > 0.8) {
    clean_ids <- sub("\\.[0-9]+$", "", ids)
    symbols <- mapIds(org.Hs.eg.db, keys = clean_ids, keytype = "ENSEMBL",
                      column = "SYMBOL", multiVals = "first")
  } else {
    symbols <- ids
  }

  symbols <- as.character(symbols)
  keep <- !is.na(symbols) & nzchar(symbols)
  if (sum(keep) == 0L) stop("No gene identifiers could be mapped to HGNC symbols.")
  collapsed <- rowsum(counts[keep, , drop = FALSE], group = symbols[keep], reorder = FALSE)
  storage.mode(collapsed) <- "integer"
  collapsed
}
run_contrast <- function(counts, meta, numerator, denominator, subject_id = NULL) {
  use <- meta$group %in% c(numerator, denominator)
  m <- droplevels(meta[use, , drop = FALSE])
  cts <- counts[, rownames(m), drop = FALSE]
  keep <- rowSums(cts) >= 10L
  cts <- cts[keep, , drop = FALSE]
  if (nrow(cts) == 0L) stop("No genes passed the count filter for contrast ", numerator)
  if (any(table(m$group) < 2L)) stop("Each contrast group must contain at least two samples.")

  paired <- identical(sort(c(numerator, denominator)),
                      sort(c("Fertile_LH2", "Fertile_LH7"))) && !is.null(subject_id)
  if (paired) {
    m$subject <- factor(subject_id[use])
    design_formula <- ~ subject + group
  } else {
    if ("platform_id" %in% names(m) && length(unique(m$platform_id)) > 1L) {
      m$platform_id <- factor(m$platform_id)
      design_formula <- ~ platform_id + group
    } else {
      design_formula <- ~ group
    }
  }

  dds <- DESeqDataSetFromMatrix(countData = cts, colData = m, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("group", numerator, denominator), alpha = 0.05)
  out <- as.data.frame(res)
  out$Symbol <- rownames(out)
  out <- out[, c("Symbol", setdiff(names(out), "Symbol"))]
  out$significant <- !is.na(out$padj) & out$padj < 0.05 &
    abs(out$log2FoldChange) > 1
  out <- out[order(out$padj, na.last = TRUE), ]
  attr(out, "paired") <- paired
  attr(out, "n_numerator") <- sum(m$group == numerator)
  attr(out, "n_denominator") <- sum(m$group == denominator)
  out
}
p='Analysis/results/GSE158958_IBERA'
x=map_and_collapse_symbols(read_raw_counts(NULL,p))
m=read.delim(file.path(p,'selected_samples.tsv'),check.names=F);rownames(m)=m$geo_accession
x=x[,m$title];colnames(x)=rownames(m);m$group=factor(m$group,levels=c('Fertile_LH2','Fertile_LH7','ART_LH7'))
stopifnot(!anyNA(m$group))
for(pair in list(c('Fertile_LH7','Fertile_LH2'),c('ART_LH7','Fertile_LH7'),c('ART_LH7','Fertile_LH2'))){
 r=run_contrast(x,m,pair[1],pair[2],sub('LHplus[27]$','',m$title))
 write.table(r,file.path(o,paste0(paste(pair,collapse='_vs_'),'.tsv')),sep='\t',quote=F,row.names=F)
}
writeLines(capture.output(sessionInfo()),file.path(o,'external_session.txt'))
