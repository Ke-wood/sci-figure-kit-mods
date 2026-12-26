#!/usr/bin/env Rscript
# 物种敏感度分布（SSD）→ HC5 → PNEC
#
# 输入：CSV，两列 —— species, Conc（列名必须是 Conc，ssdtools 强制）
# 用法：
#   Rscript ssd_hc5.R --data toxicity.csv --out results --af 10
# 产物：
#   results/hc5.csv      各分布的 HC5 与模型加权结果
#   results/pnec.csv     PNEC = HC5 / 评估因子
#   results/ssd.png      SSD 曲线（叠加 HC5）
#   results/stats.json   输入哈希、分布集、样本量

suppressMessages({
  library(ssdtools)
  library(ggplot2)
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
af <- as.numeric(getarg("--af", "10"))
dists <- strsplit(getarg("--dists", "lnorm,llogis,gamma,burrIII3"), ",")[[1]]
if (is.null(data_path)) stop("缺少 --data")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
unit <- getarg("--unit", "mg/L")
seed <- as.integer(getarg("--seed", "0"))
if (!is.finite(af) || af <= 0 || is.na(seed) || !nzchar(unit)) stop("无效评估因子、单位或种子")
set.seed(seed)
raw_data <- readBin(data_path, "raw", n = file.size(data_path))
d <- read.csv(text = rawToChar(raw_data))
if (!"Conc" %in% names(d)) stop("输入必须有 Conc 列（大小写敏感）")

if (!is.numeric(d$Conc) || any(!is.finite(d$Conc)) || any(d$Conc <= 0))
  stop("Conc 应为有限正数")
fit <- ssd_fit_dists(d, dists = dists)
hc <- ssd_hc(fit, proportion = 0.05, ci = TRUE, nboot = 1000)

hc_df <- as.data.frame(hc)
hc_df <- hc_df[, !vapply(hc_df, is.list, logical(1)), drop = FALSE]  # dists/samples 是 list 列
write.csv(hc_df, file.path(out_dir, "hc5.csv"), row.names = FALSE)

idx <- which(hc$dist == "average")
if (!length(idx) && nrow(hc) == 1) idx <- 1L
if (length(idx) != 1 || !is.finite(hc$est[idx])) stop("未得到唯一有效的 HC5")
hc5 <- hc$est[idx]
pnec <- hc5 / af
write.csv(data.frame(hc5 = hc5, af = af, pnec = pnec),
          file.path(out_dir, "pnec.csv"), row.names = FALSE)

p <- autoplot(fit) +
  labs(title = NULL,
       caption = if (all(is.finite(c(hc$lcl[idx], hc$ucl[idx]))))
         sprintf("HC5 %.3g (95%% bootstrap CI %.3g to %.3g) %s", hc5, hc$lcl[idx], hc$ucl[idx], unit)
       else "HC5 CI unavailable", x = sprintf("Concentration (%s)",unit), y = "Fraction affected") +
  theme_classic(base_size = 8) +
  theme(legend.position = "right")
ggsave(file.path(out_dir, "ssd.png"), p, width = 120, height = 80,
       units = "mm", dpi = 300, device = ragg::agg_png)

write_json(list(
  input = normalizePath(data_path),
  input_sha256 = digest::digest(raw_data, algo = "sha256", serialize = FALSE),
  seed = seed, nboot = 1000, unit = unit, estimate_source = hc$dist[idx],
  n_species = if ("species" %in% names(d)) length(unique(d$species)) else nrow(d),
  n_rows = nrow(d),
  dists = dists,
  hc5 = hc5,
  pnec = pnec,
  assessment_factor = af,
  ci = list(lcl = hc$lcl[idx],
            ucl = hc$ucl[idx])
), file.path(out_dir, "stats.json"), auto_unbox = TRUE, pretty = TRUE, digits = 12)

cat(sprintf("HC5 = %.4f %s (95%% CI %.4f - %.4f)\nPNEC = %.4f %s (AF=%g)\n",
            hc5, unit, hc$lcl[idx], hc$ucl[idx], pnec, unit, af))
