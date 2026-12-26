#!/usr/bin/env Rscript
# 剂量-反应曲线：LL.4 拟合 → ED50（含置信区间）→ 曲线图
#
# 输入：CSV，两列 —— conc, resp（resp 建议为相对抑制率/死亡率 %）
# 用法：
#   Rscript dose_response.R --data dr.csv --out results --model LL.4
# 产物：
#   results/ed50.csv        ED 估计与置信区间
#   results/params.csv      模型参数
#   results/dose_response.png / .pdf
#   results/stats.json      输入哈希、模型、AIC

suppressMessages({
  library(drc)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
getarg <- function(name, default = NULL) {
  i <- match(name, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1]
}

data_path <- getarg("--data")
out_dir <- getarg("--out", "results")
model <- getarg("--model", "LL.4")
if (is.null(data_path)) stop("缺少 --data")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
raw_data <- readBin(data_path, "raw", n = file.size(data_path))
d <- read.csv(text = rawToChar(raw_data))
if (!all(c("conc", "resp") %in% names(d))) stop("输入必须有 conc 与 resp 两列")

if (!is.numeric(d$conc) || !is.numeric(d$resp) || any(!is.finite(d$conc)) ||
    any(!is.finite(d$resp)) || any(d$conc < 0)) stop("浓度需非负，输入值均须有限")
unit <- getarg("--unit", "")
x_label <- if (nzchar(unit)) sprintf("Concentration (%s)", unit) else "Concentration"
fct <- switch(model,
  "LL.4" = LL.4(), "LL.3" = LL.3(), "BC.5" = BC.5(), "W1.4" = W1.4(),
  stop(sprintf("未知模型 %s（可用 LL.4 / LL.3 / BC.5 / W1.4）", model)))

m <- drm(resp ~ conc, data = d, fct = fct)
ed <- ED(m, c(10, 50, 90), interval = "delta", type = "relative")

ed_df <- as.data.frame(ed)
ed_df$level <- rownames(ed_df)
params <- as.data.frame(coef(summary(m)))
params$term <- rownames(params)
write.csv(ed_df, file.path(out_dir, "ed50.csv"), row.names = FALSE)
write.csv(params, file.path(out_dir, "params.csv"), row.names = FALSE)

if ("--studio" %in% args) {
  if (model != "LL.4" || length(unique(d$conc)) < 5L ||
      any(d$conc <= 0) || !all(is.finite(coef(m))) ||
      !isTRUE(m$fit$convergence)) stop("Studio needs a converged LL.4 fit at five or more positive doses")
  grid <- exp(seq(log(min(d$conc)), log(max(d$conc)), length.out = 150))
  band <- predict(m, newdata = data.frame(conc = grid), interval = "confidence", level = .95)
  if (!all(is.finite(band)) || ncol(band) != 3L ||
      any(band[,2] > band[,1] | band[,1] > band[,3]) ||
      !all(is.finite(as.matrix(ed_df[,c("Estimate","Lower","Upper")]))))
    stop("Invalid confidence limits")
  write.csv(data.frame(x=grid, mean=band[,1], lower=band[,2], upper=band[,3]),
            file.path(out_dir,"curve.csv"), row.names=FALSE)
  write_json(list(model=model, drc=as.character(packageVersion("drc")),
                  R=R.version.string, n=nrow(d), aic=AIC(m),
                  input_sha256=digest::digest(raw_data,algo="sha256",serialize=FALSE)),
             file.path(out_dir,"fit.json"), auto_unbox=TRUE, digits=15)
  quit(save="no", status=0)
}

ed50 <- ed_df[2, ]
ci_label <- if (all(is.finite(c(ed50$Lower, ed50$Upper)))) {
  sprintf("ED50 %.3g  (95%% CI %.3g to %.3g) %s", ed50$Estimate, ed50$Lower, ed50$Upper, unit)
} else "ED50 CI unavailable"
draw <- function() plot(m, type = "all", xlab = x_label, main = ci_label, cex.main = .72,
                        ylab = getarg("--ylabel", "Response (%)"), broken = FALSE)
png(file.path(out_dir, "dose_response.png"), width = 1200, height = 900, res = 300)
draw()
dev.off()
cairo_pdf(file.path(out_dir, "dose_response.pdf"), width = 4, height = 3)
draw()
dev.off()

write_json(list(
  input = normalizePath(data_path),
  input_sha256 = digest::digest(raw_data, algo = "sha256", serialize = FALSE),
  unit = unit, interval = "delta", type = "relative",
  model = model,
  n_points = nrow(d),
  aic = AIC(m),
  ed = ed_df, parameters = params
), file.path(out_dir, "stats.json"), auto_unbox = TRUE, pretty = TRUE, digits = 8)

print(ed_df)
