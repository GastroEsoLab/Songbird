# Synthetic data for the tests. No real data is used anywhere in tests/.
#
# Fragment model (ported from the 2026-11 code review, test1_synthetic_counting.R):
# - each copy of a chromosome is cut by Tn5 at a renewal process with lognormal gaps (mean `mu_gap` bp);
# - fragment i spans [cut_i, cut_{i+1} + 9), so neighbouring fragments of the same copy share the 9 bp
#   Tn5 duplication (removed by the 10 bp `tag_overlap` trim);
# - each fragment is sequenced with probability `s`; copies are independent.
# Fragments from different copies overlap at random; fragments from the same copy never do.

sim_copy <- function(from, to, s, mu_gap = 250, sdlog = 0.5) {
  meanlog <- log(mu_gap) - sdlog^2 / 2
  n <- ceiling((to - from) / mu_gap * 1.3) + 100
  cuts <- from + cumsum(pmax(1, round(stats::rlnorm(n, meanlog, sdlog))))
  cuts <- cuts[cuts < to]
  st <- cuts[-length(cuts)]
  en <- cuts[-1] + 9
  keep <- stats::runif(length(st)) < s
  data.table::data.table(Start = as.integer(st[keep]), End = as.integer(en[keep]))
}

# Copy-number profile: one row per segment (chromosome number, from, to, copy number).
cn_profile <- function(cn = 2, n_chr = 1, chr_len = 20e6) {
  data.frame(chr = seq_len(n_chr), from = 0, to = chr_len, cn = cn)
}

# Fragments of one synthetic cell: data.table(Chr, Start, End), sorted.
sim_cell <- function(profile = cn_profile(), s = 0.05, seed = 1, ...) {
  withr::with_seed(seed, {
    fr <- data.table::rbindlist(lapply(seq_len(nrow(profile)), function(i) {
      p <- profile[i, ]
      x <- data.table::rbindlist(lapply(seq_len(p$cn), function(k) sim_copy(p$from, p$to, s, ...)))
      if (nrow(x)) x[, Chr := paste0("chr", p$chr)]
      x
    }))
  })
  data.table::setcolorder(fr, c("Chr", "Start", "End"))
  data.table::setorder(fr, Chr, Start, End)
  fr[]
}

# Write fragments as `bedtools bamtobed -bedpe -mate1` output (the input format of load.preprocess.bed):
# columns Chr1 Start1 End1 Chr2 Start2 End2 Name Score R1_direction R2_direction, no header.
# The read on the + strand is the left end of the fragment, the read on the - strand the right end.
write_bedpe <- function(frags, file, read_len = 150L, seed = 1) {
  n <- nrow(frags)
  r1 <- withr::with_seed(seed, sample(c("+", "-"), n, replace = TRUE))
  plus <- r1 == "+"
  left_s <- frags$Start;                              left_e <- pmin(frags$End, frags$Start + read_len)
  right_s <- pmax(frags$Start, frags$End - read_len); right_e <- frags$End
  dt <- data.table::data.table(
    Chr1 = frags$Chr, Start1 = ifelse(plus, left_s, right_s), End1 = ifelse(plus, left_e, right_e),
    Chr2 = frags$Chr, Start2 = ifelse(plus, right_s, left_s), End2 = ifelse(plus, right_e, left_e),
    Name = paste0("frag", seq_len(n)), Score = 60L,
    R1_direction = r1, R2_direction = ifelse(plus, "-", "+"))
  data.table::fwrite(dt, file, sep = "\t", col.names = FALSE)
  invisible(file)
}

# Bin annotations shaped like QDNAseq's (the columns estimate.ploidy() uses), all bins usable.
sim_bins <- function(n_chr = 1, chr_len = 20e6, bin = 500000) {
  do.call(rbind, lapply(seq_len(n_chr), function(ci) {
    st <- seq(1, chr_len, by = bin)
    data.frame(chromosome = as.character(ci), start = st, end = st + bin - 1,
               bases = 100, gc = 40, mappability = 100, blacklist = 0, residual = 0, use = TRUE,
               reads = 1, stringsAsFactors = FALSE)
  }))
}

# A small fragment table in the shape load.preprocess.bed() returns.
mk_bed <- function(chr, start, end, strand = "+/-") {
  data.table::data.table(Chr = chr, Start = as.integer(start), End = as.integer(end),
                         Name = paste0("f", seq_along(start), ":", strand),
                         Length = as.integer(end - start), Strandedness = strand)
}
