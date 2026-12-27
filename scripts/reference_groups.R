# Independent numerical reference for group_effects.py (base R only).
d <- read.csv(commandArgs(TRUE)[1])
d$group <- factor(d$group, levels=unique(d$group))
x <- split(d$value, d$group)
k <- length(x)
fit <- aov(value ~ group, data=d)
tab <- TukeyHSD(fit)$group
options(digits=16)
for (pooled in c(FALSE, TRUE)) {
  test <- oneway.test(value ~ group, data=d, var.equal=pooled)
  cat(test$statistic, test$p.value, test$parameter, "\n")
  for (idx in combn(seq_len(k), 2, simplify=FALSE)) {
    if (pooled) {
      cat(tab[paste(rev(names(x)[idx]), collapse="-"), ], "\n")
    } else {
      y <- x[idx]
      n <- lengths(y)
      w <- sapply(y, var)/n
      df <- sum(w)^2 / sum(w^2/(n-1))
      delta <- diff(sapply(y, mean))
      scale <- sqrt(sum(w)/2)
      half <- qtukey(.95, k, df)*scale
      cat(delta, delta-half, delta+half, ptukey(abs(delta)/scale, k, df, lower.tail=FALSE), "\n")
    }
  }
}
