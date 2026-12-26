#!/usr/bin/env Rscript
# 生长曲线拟合：SummarizeGrowth（logistic）或 nlsLM（Gompertz）→ 生长速率 / 代时 / AUC → 曲线图
#
# 输入：CSV，两列 time, od（可选 sample 列做多样本）
# 用法：
#   Rscript growth_curve.R --data growth.csv --out results [--model logistic|gompertz]
# 产物：
#   results/growth_params.csv   每样本 k / n0 / r / t_gen / auc_l / auc_e / sigma / note
#   results/growth_curve.png   原始点 + 拟合曲线
#   results/stats.json         输入哈希、模型、样本数
#
# 真实 API（实测 growthcurver 0.3.1）：
#   SummarizeGrowth(data_t, data_n, t_trim = 0, bg_correct = "min", blank = NA)
#     -> list(vals, model, data)
#   参数从 gc$vals$<name> 取：k n0 r sigma df t_mid t_gen auc_l auc_e（另有 *_se / *_p）

suppressMessages({
  library(growthcurver)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
getarg <- function(name, default = NULL) {
  i <- match(name, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1]
}

if (length(args) %% 2 != 0 || !length(args)) stop("参数需要成对给出")
keys <- args[seq(1, length(args), 2)]
if (anyDuplicated(keys) || !all(keys %in% c("--data", "--out", "--model"))) {
  stop("未知或重复的参数")
}
model <- tolower(getarg("--model", "logistic"))
if (!model %in% c("logistic", "gompertz")) stop("模型必须为 logistic 或 gompertz")
data_path <- getarg("--data")
out_dir <- getarg("--out", "results")
if (is.null(data_path)) stop("缺少 --data")
if (!file.exists(data_path)) stop(sprintf("找不到输入文件：%s", data_path))

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
input_bytes <- readBin(data_path, "raw", n = file.size(data_path))
input_sha256 <- digest::digest(input_bytes, algo = "sha256", serialize = FALSE)
d <- read.csv(text = rawToChar(input_bytes), stringsAsFactors = FALSE)
if (!all(c("time", "od") %in% names(d))) {
  stop("输入必须有 time 与 od 两列（可选 sample 列做多样本）")
}
if (!"sample" %in% names(d)) d$sample <- "all"

if (!nrow(d) || anyNA(d$sample) || !is.numeric(d$time) || !is.numeric(d$od) ||
    any(!is.finite(d$time)) || any(!is.finite(d$od))) stop("样本或数值无效")

fit_one <- function(sub) {
  sub <- sub[order(sub$time), ]
  x <- sub$time
  y <- sub$od
  failed <- function(reason) {
    list(row = data.frame(sample = sub$sample[1], k = NA_real_, n0 = NA_real_,
                          r = NA_real_, t_gen = NA_real_, auc_l = NA_real_,
                          auc_e = NA_real_, sigma = NA_real_, note = reason,
                          model = model, converged = FALSE), fit = NULL)
  }
  if (length(unique(x)) < 4 || max(y) <= 0 || diff(range(y)) == 0) {
    return(failed("需要至少四个不同时间点和有变化的响应"))
  }
  tryCatch({
    if (model == "logistic") {
      g <- SummarizeGrowth(x, y, bg_correct = "none")
      v <- g$vals
      if (is.null(g$model) || !isTRUE(g$model$convInfo$isConv) ||
          !all(is.finite(c(v$k, v$n0, v$r))) || v$r <= 0) stop("logistic 未收敛或参数无效")
    } else {
      # K exp(-exp(-r (t - t_mid))). r is a rate parameter, not log(2)/t_gen.
      k0 <- max(y) * 1.05
      fit <- minpack.lm::nlsLM(
        od ~ k * exp(-exp(-r * (time - t_mid))), data = sub,
        start = list(k = k0, r = 4 / diff(range(x)), t_mid = x[which.min(abs(y - k0/exp(1)))]),
        lower = c(.Machine$double.eps, .Machine$double.eps, -Inf))
      if (!isTRUE(fit$convInfo$isConv)) stop("Gompertz 未收敛")
      par <- coef(fit)
      k <- unname(par["k"])
      r <- unname(par["r"])
      b <- exp(r * par["t_mid"])
      curve <- function(t) k * exp(-b * exp(-r * t))
      n0 <- unname(curve(0))
      if (!is.finite(b) || n0 <= 0) stop("初始量不可估")
      doubling <- if (b > log(2)) -log1p(-log(2)/b) / r else NA_real_
      g <- list(model = fit)
      v <- list(k = k, n0 = n0, r = r, t_gen = unname(doubling),
                auc_l = integrate(curve, min(x), max(x))$value,
                auc_e = sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2),
                sigma = summary(fit)$sigma,
                note = if (is.na(doubling)) "2*n0 reaches or exceeds K" else "")
    }
    list(row = data.frame(sample = sub$sample[1], k = v$k, n0 = v$n0, r = v$r,
                          t_gen = v$t_gen, auc_l = v$auc_l, auc_e = v$auc_e,
                          sigma = v$sigma, note = if (is.null(v$note)) "" else v$note,
                          model = model, converged = TRUE), fit = g)
  }, error = function(e) failed(conditionMessage(e)))
}

samples <- unique(d$sample)
fits <- lapply(samples, function(s) fit_one(d[d$sample == s, ]))
tab <- do.call(rbind, lapply(fits, `[[`, "row"))
write.csv(tab, file.path(out_dir, "growth_params.csv"), row.names = FALSE)

# ---- 出图：原始点 + nls 拟合曲线
if (requireNamespace("ggplot2", quietly = TRUE)) {
  suppressMessages(library(ggplot2))
  pts <- d
  pts$curve <- NA_real_
  for (i in seq_along(samples)) {
    g <- fits[[i]]$fit
    if (is.null(g)) next
    idx <- which(pts$sample == samples[i])
    ord <- idx[order(pts$time[idx])]
    pred <- as.numeric(fitted(g$model))
    if (length(pred) != length(ord) || any(!is.finite(pred))) stop("预测点与观测不匹配")
    pts$curve[ord] <- pred
  }
  p <- ggplot(pts, aes(x = time)) +
    geom_point(aes(y = od, colour = sample), size = 2) +
    geom_line(aes(y = curve, colour = sample), linewidth = 0.9, na.rm = TRUE) +
    labs(x = "Time", y = "OD / Biomass", colour = "Sample",
         caption = "Individual trajectories. No between-sample uncertainty estimated.",
         title = paste("Growth curve /", model)) +
    theme_bw()
  ggsave(file.path(out_dir, "growth_curve.png"), p, width = 6, height = 4.5, dpi = 300)
}

write_json(list(
  input = normalizePath(data_path), input_sha256 = input_sha256,
  requested_model = getarg("--model", "logistic"), model = model,
  engine = if (model == "logistic") "growthcurver::SummarizeGrowth" else "minpack.lm::nlsLM",
  failed_samples = sum(!tab$converged),
  n_samples = length(samples),
  n_points = nrow(d),
  params = tab
), file.path(out_dir, "stats.json"), auto_unbox = TRUE, pretty = TRUE, digits = 8)

print(tab)
if (any(!tab$converged)) stop("部分样本拟合失败，请检查 stats.json")
