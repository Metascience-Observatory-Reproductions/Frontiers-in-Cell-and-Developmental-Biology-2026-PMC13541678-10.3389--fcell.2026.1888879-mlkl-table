# Regenerate the phospho-MLKL, CD45+ and SOFA columns of Supplementary Table S1 in base R.
#
# The values come from NumPy's legacy generator, np.random.RandomState(101). R's own
# Mersenne Twister is the same MT19937 algorithm, so this script seeds it exactly as NumPy
# does (init_genrand(101)), loads that state into .Random.seed, and then rebuilds NumPy's
# 53-bit doubles, its polar-method normals and its randint() from R's 32-bit runif() output.
# Run: Rscript replay.R

TWO32 <- 4294967296

xor32 <- function(a, b) {   # xor of two unsigned 32-bit values held as doubles
  bitwXor(a %/% 65536, b %/% 65536) * 65536 + bitwXor(a %% 65536, b %% 65536)
}
mul32 <- function(m, x) {   # (m * x) mod 2^32 without losing precision
  mh <- m %/% 65536; ml <- m %% 65536; xh <- x %/% 65536; xl <- x %% 65536
  ((ml * xl) + ((mh * xl + ml * xh) %% 65536) * 65536) %% TWO32
}

# MT19937 init_genrand(seed): what np.random.RandomState(seed) does for an integer seed
mt <- numeric(624)
mt[1] <- 101
for (i in 2:624) {
  prev <- mt[i - 1]
  mt[i] <- (mul32(1812433253, xor32(prev, floor(prev / 2^30))) + (i - 1)) %% TWO32
}
signed <- ifelse(mt >= 2^31, mt - TWO32, mt)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
.Random.seed <- c(10403L, 624L, as.integer(signed))

# runif() in R's Mersenne Twister is genrand_int32() * 2^-32, so the 32-bit words come back exactly
next_word <- function() round(runif(1) * TWO32)
random_sample <- function() {   # NumPy's 53-bit double from two words
  a <- next_word() %/% 32
  b <- next_word() %/% 64
  (a * 67108864 + b) / 9007199254740992
}
saved <- NA
standard_normal <- function() {   # NumPy legacy polar method; second value of a pair is cached
  if (!is.na(saved)) { g <- saved; saved <<- NA; return(g) }
  repeat {
    x1 <- 2 * random_sample() - 1
    x2 <- 2 * random_sample() - 1
    r2 <- x1 * x1 + x2 * x2
    if (r2 < 1 && r2 != 0) break
  }
  f <- sqrt(-2 * log(r2) / r2)
  saved <<- f * x1
  f * x2
}

z <- numeric(58)
for (k in 1:58) z[k] <- standard_normal()   # stream positions 0-57

randint <- function(low, high, n) {   # NumPy legacy randint: masked rejection on 32-bit words
  rng <- high - low - 1
  mask <- 1
  while (mask < rng) mask <- mask * 2 + 1
  out <- numeric(n)
  for (k in 1:n) {
    repeat {
      v <- next_word() %% (mask + 1)    # word & mask
      if (v <= rng) break
    }
    out[k] <- low + v
  }
  out
}
cd45 <- randint(9500, 12500, 30)       # THA-S01 to THA-S30
sofa_mild <- randint(4, 10, 18)        # THA-S02 to THA-S19
sofa_modsev <- randint(7, 14, 11)      # THA-S20 to THA-S30

# column, first patient, last patient, generated values, decimals
blocks <- list(
  list("Phospho-MLKL Positivity (%)", 2, 19, 55.05 + 14.21 * z[1:18], 1),
  list("Phospho-MLKL Positivity (%)", 20, 30, pmin(75.71 + 18.6 * z[19:29], 94.8), 1),
  list("Phospho-MLKL MFI (AU)", 2, 19, 3150 + 560 * z[30:47], 0),
  list("Phospho-MLKL MFI (AU)", 20, 30, 4820 + 740 * z[48:58], 0),
  list("Total CD45+ Cells Gated", 1, 30, cd45, 0),
  list("SOFA (72 h)", 2, 19, sofa_mild, 0),
  list("SOFA (72 h)", 20, 30, sofa_modsev, 0)
)

tab <- read.csv("supplementary_table_s1.csv", check.names = FALSE, stringsAsFactors = FALSE,
                colClasses = "character")
n_ok <- 0; n_claimed <- 0
for (bl in blocks) {
  col <- bl[[1]]; p0 <- bl[[2]]; p1 <- bl[[3]]; g <- bl[[4]]; dec <- bl[[5]]
  for (p in p0:p1) {
    pid <- sprintf("THA-S%02d", p)
    if (col == "Phospho-MLKL Positivity (%)" && pid == "THA-S02") next   # not claimed
    pub <- as.numeric(gsub(",", "", tab[tab[["Patient ID"]] == pid, col]))
    n_claimed <- n_claimed + 1
    n_ok <- n_ok + (abs(round(g[p - p0 + 1], dec) - pub) < 1e-9)
  }
}
cat(sprintf("%d of %d claimed cells reproduced.\n", n_ok, n_claimed))
quit(status = if (n_ok == n_claimed) 0 else 1)
