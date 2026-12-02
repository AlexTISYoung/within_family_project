#!/usr/bin/env Rscript
# Optional regression check: Rscript tests/test_genomic_sem_reference_equivalence.R
# Creates synthetic statistics in a temporary directory, then removes them.
if (!requireNamespace("GenomicSEM", quietly=TRUE)) {
  cat("SKIP: GenomicSEM is not installed.\n")
  quit(status=0)
}
suppressPackageStartupMessages(library(GenomicSEM))
main <- function() {
  set.seed(20261202)
  out <- tempfile('within_family_genomicsem_pair_', tmpdir=tempdir())
  dir.create(out)
  on.exit(unlink(out, recursive=TRUE), add=TRUE)
  ref <- file.path(out,'reference'); dir.create(ref)
  n <- 2400L
  ld <- data.frame(CHR=1L,SNP=paste0('synthetic_',seq_len(n)),BP=seq_len(n)*1000L,L2=runif(n,1,30))
  con <- gzfile(file.path(ref,'1.l2.ldscore.gz'),'wt');write.table(ld,con,sep='\t',quote=FALSE,row.names=FALSE);close(con)
  writeLines('500000',file.path(ref,'1.l2.M_5_50'))
  z1 <- rnorm(n)*sqrt(1+100000*.2*ld$L2/500000)
  z2 <- .6*z1 + rnorm(n)*sqrt(1+150000*.15*ld$L2/500000)
  z3 <- .2*z1 + .3*z2 + rnorm(n)
  write_trait <- function(name,z,N,keep=seq_len(n)) {
   p <- file.path(out,paste0(name,'.tsv'))
   d <- data.frame(SNP=ld$SNP,N=N,Z=z,A1='A',A2='C')
   write.table(d[keep,],p,sep='\t',quote=FALSE,row.names=FALSE)
   p
  }
  first <- write_trait('direct',z1,100000)
  second <- write_trait('population',z2,150000)
  third_full <- write_trait('reference_full',z3,200000)
  third_missing <- write_trait('reference_missing',z3,200000,which(seq_len(n)%%3L==0L))
  run <- function(files,label) {
   GenomicSEM::ldsc(traits=files,sample.prev=rep(NA,length(files)),population.prev=rep(NA,length(files)),
    ld=ref,wld=ref,trait.names=c('direct','population','reference')[seq_along(files)],chr=1,n.blocks=40,
    ldsc.log=file.path(out,label))
  }
  a <- run(c(first,second),'two_trait')
  b <- run(c(first,second,third_full),'three_trait_full')
  c <- run(c(first,second,third_missing),'three_trait_missing')
  errors <- lapply(list(full=b,missing=c), function(x) {
   c(S=max(abs(unname(a$S)-unname(x$S[1:2,1:2]))),
     V=max(abs(unname(a$V)-unname(x$V[c(1,2,4),c(1,2,4)]))),
     I=max(abs(unname(a$I)-unname(x$I[1:2,1:2]))))
  })
  stopifnot(all(unlist(errors)<=1e-12))
  print(errors)
  cat('GenomicSEM:',as.character(packageVersion('GenomicSEM')),'\n')
  cat('PASS: direct/population S, V and intercepts are unchanged by adding the reference trait.\n')
}
main()
