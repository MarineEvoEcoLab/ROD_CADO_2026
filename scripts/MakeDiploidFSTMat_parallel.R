## Parallel drop-in replacement for OutFLANK::MakeDiploidFSTMat()
## Same inputs, same output data frame (same column names, same locus order).
##
## Loci are independent, so the columns of SNPmat are split into chunks and
## each chunk is run through OutFLANK's own per-locus function
## (getFSTs_diploids) on a separate core.
##
## SNPmat can be an ordinary matrix/data frame, or a file-backed matrix
## (bigstatsr FBM / bigsnpr $genotypes, bigmemory big.matrix). File-backed
## matrices are read one chunk at a time inside each worker, never all at once.
## Missing genotypes may be coded 9 (OutFLANK) or NA (bigsnpr); NA becomes 9.
##
## Usage:
##   source("MakeDiploidFSTMat_parallel.R")
##   FstDataFrame <- MakeDiploidFSTMat_parallel(SNPmat, locusNames, popNames, cores = 8)

MakeDiploidFSTMat_parallel <- function(SNPmat, locusNames, popNames,
                                       cores = max(1L, parallel::detectCores() - 1L),
                                       chunk_size = 5000L,
                                       fst_fun = OutFLANK:::getFSTs_diploids) {
  locusname <- unlist(locusNames)
  popname   <- as.character(unlist(popNames))
  if (is.data.frame(SNPmat)) SNPmat <- as.matrix(SNPmat)

  nloci <- ncol(SNPmat)
  if (nrow(SNPmat) != length(popname)) stop("popNames length does not match rows of SNPmat")
  if (nloci != length(locusname))      stop("locusNames length does not match columns of SNPmat")

  ## Read one block of columns, check codes, recode NA -> 9
  read_cols <- function(idx) {
    g <- SNPmat[, idx, drop = FALSE]
    g[is.na(g)] <- 9
    bad <- setdiff(unique(as.vector(g)), c(0, 1, 2, 9))
    if (length(bad)) stop("SNPmat may contain only 0, 1, 2, 9 or NA; found: ",
                          paste(head(bad), collapse = ", "))
    g
  }

  ## Fail early (before forking) if the data can't be read, e.g. a missing .bk file
  tryCatch(invisible(read_cols(1L)), error = function(e)
    stop("Could not read SNPmat: ", conditionMessage(e),
         "\nIf SNPmat is a file-backed matrix, its backing file (.bk) is missing or has moved; ",
         "re-attach it (e.g. bigsnpr::snp_attach(\"file.rds\")) with the .bk beside the .rds.",
         call. = FALSE))

  cores  <- max(1L, min(as.integer(cores), nloci))
  nchunk <- max(cores, ceiling(nloci / chunk_size))
  chunks <- split(seq_len(nloci), cut(seq_len(nloci), nchunk, labels = FALSE))

  run_chunk <- function(idx) {
    g   <- read_cols(idx)
    out <- matrix(NA_real_, nrow = length(idx), ncol = 8)
    for (j in seq_along(idx)) out[j, ] <- unlist(fst_fun(popname, g[, j]))
    out
  }

  message("Calculating FSTs for ", nloci, " loci on ", cores, " core(s)...")
  if (cores == 1L) {
    res <- lapply(chunks, run_chunk)
  } else if (.Platform$OS.type == "windows") {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(cl, c("SNPmat", "popname", "fst_fun", "read_cols"),
                            envir = environment())
    res <- parallel::parLapply(cl, chunks, run_chunk)
  } else {
    res <- parallel::mclapply(chunks, run_chunk, mc.cores = cores)
  }

  failed <- vapply(res, inherits, logical(1), "try-error")
  if (any(failed)) stop("A worker failed: ", as.character(res[[which(failed)[1]]]))

  outTemp <- cbind(locusname, as.data.frame(do.call(rbind, res)))
  colnames(outTemp) <- c("LocusName", "He", "FST", "T1", "T2",
                         "FSTNoCorr", "T1NoCorr", "T2NoCorr", "meanAlleleFreq")
  outTemp
}

