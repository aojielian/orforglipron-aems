# Independent implementation of the stratified MH odds ratio and RBG interval.
# Run with Rscript --vanilla reporter_numeric.R results/reporter qa/reporter_numeric.tsv
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2, !file.exists(args[2]))
read <- function(filename) read.delim(file.path(args[1], filename), stringsAsFactors=FALSE)
est <- read("xml_sensitivity.tsv")
counts <- read("xml_strata.tsv")
key <- function(tab) paste(tab$population, tab$comparison, tab$estimation_plan, tab$pt, sep="|")
stopifnot(nrow(est) == 48L, nrow(counts) == 384L, !anyDuplicated(key(est)))
stopifnot(all(counts$a + counts$b == counts$n_target_stratum),
          all(counts$c + counts$d == counts$n_comparator_stratum),
          all(counts$n_target_stratum + counts$n_comparator_stratum == counts$n_stratum),
          all(counts$usable == (counts$n_target_stratum > 0 & counts$n_comparator_stratum > 0)),
          all(counts$event_informative == (counts$usable & counts$a + counts$c > 0 & counts$b + counts$d > 0)))
checks <- lapply(seq_len(nrow(est)), function(i) {
  result <- est[i, ]
  strata <- counts[key(counts) == key(result), ]
  stopifnot(nrow(strata) == 8L, !anyDuplicated(paste(strata$reporter_category, strata$first_receipt_quarter)))
  for (scope in c("selected","both_arm","event_informative")) {
    include <- switch(scope, selected=strata$n_stratum>0, both_arm=strata$usable==1,
                      event_informative=strata$event_informative==1)
    s <- strata[include,]
    stopifnot(sum(s$a+s$b) == result[[paste0(scope,"_target_n")]],
              sum(s$c+s$d) == result[[paste0(scope,"_comparator_n")]],
              sum(s$a) == result[[paste0(scope,"_target_events")]],
              sum(s$c) == result[[paste0(scope,"_comparator_events")]],
              nrow(s) == result[[paste0(scope,"_strata")]])
  }
  eligible <- strata[strata$event_informative==1, ]
  x <- array(t(as.matrix(eligible[,c("a","c","b","d")])), dim=c(2,2,nrow(eligible)))
  storage.mode(x) <- "double"
  observed <- c(result$ror_mh,result$ci_low,result$ci_high)
  ad <- sum(eligible$a*eligible$d/eligible$n_stratum)
  bc <- sum(eligible$b*eligible$c/eligible$n_stratum)
  if (ad == 0 || bc == 0) {
    stopifnot(result$status=="NOT_ESTIMABLE",all(is.na(observed)))
    reference <- rep(NA_real_,3)
    delta <- 0
  } else {
    test <- stats::mantelhaen.test(x, correct=FALSE, conf.level=0.95)
    reference <- c(unname(test$estimate), unname(test$conf.int))
    delta <- max(abs(reference-observed))
    stopifnot(result$status=="ESTIMABLE",delta < 1e-9)
  }
  data.frame(population=result$population,comparison=result$comparison,
             estimation_plan=result$estimation_plan,pt=result$pt,reference_mh=reference[1],
             reference_ci_low=reference[2],reference_ci_high=reference[3],
             max_abs_difference=delta,status="PASS")
})
out <- do.call(rbind,checks)
write.table(out,file=args[2],sep="\t",quote=FALSE,row.names=FALSE)
cat(R.version.string,"\n")
cat(nrow(out),"stratified estimates checked. Maximum absolute error", max(out$max_abs_difference),"\n")
