#!/usr/bin/env Rscript
# 18_cmap_bidirectional.R
# 任务 #67：CMap 双向签名反向匹配（重做版）—— 回应审稿对 CMap 章节的四点质疑。
#
# 与旧版（仅 up 23 靶点、down 为空）的区别：
#   - up 基因集：23 个紫苏靶基因（人源 Entrez），同旧版。
#   - down 基因集：42 个细胞层面与 23 靶基因负相关、且映射到蛋白编码人源同源的基因
#     （髓鞘/少突胶质相关基因）。两侧均为真实方向签名，tau 依赖双侧。
#   - 判读规则（预注册）：
#       正 tau  = 模拟（与抗炎预期相反）
#       负 tau  = 抑制（与抗炎预期一致）
#       近 50 百分位 = 无连接
#
# 异步作业：POST /api/jobs -> GET /api/jobs/findByJobId -> 下载 results.tar.gz。
#
# 用法：
#   Rscript 18_cmap_bidirectional.R --key=<KEY> --stage=submit
#   Rscript 18_cmap_bidirectional.R --key=<KEY> --stage=run
#   默认 --stage=run。

suppressPackageStartupMessages({
  library(httr)
  library(jsonlite)
})
`%||%` <- function(a, b) if (is.null(a)) b else a

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  m_eq <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(m_eq) > 0) return(substr(m_eq[1], nchar(paste0("--", name, "=")) + 1, nchar(m_eq[1])))
  idx <- grep(paste0("^--", name, "[[:space:]]"), args)
  if (length(idx) > 0 && idx[1] < length(args)) return(args[[idx[1] + 1]])
  default
}
key <- get_arg("key")
if (is.null(key) || key == "") key <- Sys.getenv("CMAP_USER_KEY", "")
if (key == "") stop("未提供 CMap user_key")
stage <- get_arg("stage", "run")
timeout_poll <- as.integer(get_arg("timeout", "1500"))
poll_interval <- as.integer(get_arg("interval", "60"))
tool <- get_arg("tool", "sig_gutc_tool")

base <- "E:/ich_rehab_sc"
res_dir <- file.path(base, "results")
gmt_dir <- file.path(base, "tmp_cmap")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(gmt_dir, showWarnings = FALSE, recursive = TRUE)
API <- "https://api.clue.io/api"

# ---------- 1. 构建双向签名 GMT ----------
# up：23 个紫苏靶基因（人源 Entrez，同旧版 mouse_to_entrez）
up_entrez <- c(
  "4790", "7157", "581", "596", "836", "841", "5594", "5599", "1432",
  "5468", "5743", "6647", "6648", "847", "2876", "1728", "3162", "3091",
  "7422", "207", "2475", "1026", "4318"
)
up_names <- c("NFKB1","TP53","BAX","BCL2","CASP3","CASP8","MAPK1","MAPK8","MAPK14",
              "PPARG","PTGS2","SOD1","SOD2","CAT","GPX1","NQO1","HMOX1","HIF1A",
              "VEGFA","AKT1","MTOR","CDKN1A","MMP9")

# down：42 个细胞层面负相关、蛋白编码人源同源基因
down_csv <- file.path(base, "tmp_down_final_human.csv")
down_tab <- read.csv(down_csv, stringsAsFactors = FALSE)
down_entrez <- down_tab$human_entrez
down_entrez <- down_entrez[!is.na(down_entrez) & down_entrez != ""]
# 剔除 CMap 非 BING 基因（不在连接性基因集内，会被 API 过滤并导致提交不返回 job_id）
non_bing <- c("93377","387755","57471","643965","349149","348938","57475","129807","133121")
down_entrez <- setdiff(down_entrez, non_bing)
cat(sprintf("up 基因数=%d, down 基因数=%d (剔除非 BING 后)\n", length(up_entrez), length(down_entrez)))
if (length(up_entrez) < 10) stop("up 基因集 <10")
if (length(down_entrez) < 10) stop("down 基因集 <10")

write_gmt_lf <- function(path, line) {
  con <- file(path, "wb")
  writeLines(line, con)
  close(con)
}
up_gmt <- file.path(gmt_dir, "bidir_up_23targets.gmt")
down_gmt <- file.path(gmt_dir, "bidir_down_42genes.gmt")
write_gmt_lf(up_gmt, paste(c("perilla_bidirectional",
                             "Perilla 23-target up signature", up_entrez), collapse = "\t"))
write_gmt_lf(down_gmt, paste(c("perilla_bidirectional",
                              "Perilla 42-gene negative-correlation down signature", down_entrez), collapse = "\t"))

cat("== up 签名 ==\n"); cat(paste(up_entrez, collapse = ", "), "\n")
cat("== down 签名 ==\n"); cat(paste(down_entrez, collapse = ", "), "\n")

# ---------- 2. 提交作业（up + down 双侧）----------
submit_job <- function(tool_id) {
  url <- paste0(API, "/jobs")
  up_content <- readChar(up_gmt, file.size(up_gmt))
  down_content <- readChar(down_gmt, file.size(down_gmt))
  body <- list(
    name = "perilla_bidirectional_cmap",
    `up-cmapfile` = up_content,
    `down-cmapfile` = down_content,
    data_type = "L1000",
    dataset = "Touchstone",
    tool_id = tool_id
  )
  if (tool_id == "sig_queryl1k_tool") body$ts_version <- "1.0"
  resp <- httr::POST(url, httr::add_headers(user_key = key), body = body, encode = "json")
  txt <- paste(httr::content(resp, "text"), collapse = "")
  js <- tryCatch(fromJSON(txt), error = function(e) NULL)
  if (!is.null(js) && !is.null(js$result$job_id)) return(js$result$job_id)
  st <- suppressWarnings(as.integer(httr::http_status(resp)[length(httr::http_status(resp))]))
  if (is.na(st)) st <- 0
  stop(sprintf("作业提交失败，HTTP %d：%s", st, txt))
}
poll_job <- function(job_id) {
  url <- paste0(API, "/jobs/findByJobId/", job_id)
  resp <- httr::GET(url, httr::add_headers(user_key = key, Accept = "application/json"))
  txt <- paste(httr::content(resp, "text"), collapse = "")
  js <- tryCatch(fromJSON(txt), error = function(e) NULL)
  if (is.null(js) || is.null(js$status)) stop("轮询失败：", txt)
  js
}

job_id_file <- file.path(res_dir, "cmap_bidir_job_id.rds")
if (stage == "submit") {
  cat("== 仅提交作业 ==\n")
  job_id <- submit_job(tool)
  saveRDS(job_id, job_id_file)
  cat(sprintf("作业已提交，job_id = %s\n", job_id)); quit(save = "no", status = 0)
}

if (file.exists(job_id_file)) {
  job_id <- readRDS(job_id_file); cat(sprintf("复用已有 job_id = %s\n", job_id))
} else {
  cat("== 提交作业 ==\n")
  job_id <- submit_job(tool); saveRDS(job_id, job_id_file)
  cat(sprintf("作业已提交，job_id = %s\n", job_id))
}

# ---------- 3. 轮询 + 下载 ----------
cat(sprintf("== 轮询（间隔 %ds，超时 %ds）==\n", poll_interval, timeout_poll))
t_start <- as.integer(Sys.time()); job_status <- NULL; done <- FALSE
while (TRUE) {
  job_status <- poll_job(job_id)
  st_status <- job_status$status %||% "false"
  dl_status <- job_status$download_status %||% "false"
  cat(sprintf("[%s] status=%s download_status=%s\n", format(Sys.time(), "%H:%M:%S"), st_status, dl_status))
  if (st_status == "completed" && dl_status == "completed") { done <- TRUE; break }
  if (st_status == "failed" || !is.null(job_status$errorMessage) && job_status$errorMessage != "")
    stop("作业失败：", toJSON(job_status, pretty = TRUE))
  if (as.integer(Sys.time()) - t_start > timeout_poll) {
    cat(sprintf("轮询超时。job_id=%s 已保存。\n", job_id))
    saveRDS(job_status, file.path(res_dir, "cmap_bidir_job_status_timeout.rds"))
    quit(save = "no", status = 0)
  }
  Sys.sleep(poll_interval)
}
dl_url <- job_status$download_url
if (is.null(dl_url) || dl_url == "") stop("作业完成但无 download_url")
if (grepl("^//", dl_url)) dl_url <- paste0("https:", dl_url)
tar_dest <- file.path(gmt_dir, paste0("cmap_bidir_results_", job_id, ".tar.gz"))
download.file(dl_url, tar_dest, quiet = TRUE, mode = "wb")
cat(sprintf("已下载 %s\n", tar_dest))
untar(tar_dest, exdir = file.path(gmt_dir, "unpack"))
saveRDS(job_status, file.path(res_dir, "cmap_bidir_job_status_completed.rds"))
cat("\n下载与解压完成。\n")
print(list.files(file.path(gmt_dir, "unpack"), recursive = TRUE))
