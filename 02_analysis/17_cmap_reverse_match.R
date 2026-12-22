#!/usr/bin/env Rscript
# 17_cmap_reverse_match.R
# 任务 #66：CMap 反向匹配 —— 回应审稿断点 3（化合物特异性）
#
# 背景：CMap 旧同步端点 POST /api/query 已废弃（返回 500）。当前连通性查询走
#       异步作业系统：
#         1) POST /api/jobs 提交 GMT 签名文件（up/down 基因集），返回 job_id；
#         2) GET  /api/jobs/findByJobId/<job_id> 轮询，直到 status/download_status
#            均为 completed；
#         3) 从 download_url 下载 results.tar.gz，解压后解析连通性结果（含 tau）。
#
# 设计：
#   - 查询签名：23 个紫苏靶基因（小鼠名 -> 人源 HGNC 符号），整体作为 up 基因集；
#     down 基因集为空（pseudobulk limma 中多数基因 logFC≈0、方向不可靠，不按
#     logFC 切分方向）。
#   - 紫苏成分（luteolin/apigenin/rosmarinic acid/perilla aldehyde/perilla ketone）
#     在返回结果中按 pert_iname 忽略大小写匹配，报告 tau 与全局排名/分位。
#
# 用法：
#   Rscript 17_cmap_reverse_match.R --key=<KEY> --stage=submit   # 仅提交作业
#   Rscript 17_cmap_reverse_match.R --key=<KEY> --stage=run      # 提交+轮询+下载+解析
#   默认 --stage=run。轮询超时 1500s，间隔 60s。

suppressPackageStartupMessages({
  library(httr)
  library(jsonlite)
})

# NULL 合并运算符（R 基础包未提供）
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---------- 0. 参数解析 ----------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  m_eq <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(m_eq) > 0) {
    return(substr(m_eq[1], nchar(paste0("--", name, "=")) + 1, nchar(m_eq[1])))
  }
  idx <- grep(paste0("^--", name, "[[:space:]]"), args)
  if (length(idx) > 0 && idx[1] < length(args)) {
    return(args[[idx[1] + 1]])
  }
  default
}
key <- get_arg("key")
if (is.null(key) || key == "") key <- Sys.getenv("CMAP_USER_KEY", "")
if (key == "") {
  stop("未提供 CMap user_key。请用 --key=<KEY> 传入，或设置环境变量 CMAP_USER_KEY。\n",
       "免费注册获取：https://clue.io/register")
}
stage <- get_arg("stage", "run")
timeout_poll <- as.integer(get_arg("timeout", "1500"))
poll_interval <- as.integer(get_arg("interval", "60"))
tool <- get_arg("tool", "sig_gutc_tool")
landmark_only <- get_arg("landmark-only", "false")
id_type <- get_arg("id-type", "symbol")

base <- "E:/ich_rehab_sc"
res_dir <- file.path(base, "results")
gmt_dir <- file.path(base, "tmp_cmap")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(gmt_dir, showWarnings = FALSE, recursive = TRUE)

API <- "https://api.clue.io/api"

# ---------- 1. 构建查询签名 GMT ----------
triple <- read.csv(file.path(res_dir, "perilla_triple_mapping.csv"),
                   stringsAsFactors = FALSE)
mouse_genes <- unique(triple$target_gene)
if (length(mouse_genes) != 23) {
  stop(sprintf("三重映射中靶基因数为 %d，预期 23", length(mouse_genes)))
}
mouse_to_human <- c(
  Nfkb1 = "NFKB1",  Trp53 = "TP53",  Bax = "BAX",     Bcl2 = "BCL2",
  Casp3 = "CASP3",  Casp8 = "CASP8", Mapk1 = "MAPK1", Mapk8 = "MAPK8",
  Mapk14 = "MAPK14", Pparg = "PPARG", Ptgs2 = "PTGS2", Sod1 = "SOD1",
  Sod2 = "SOD2",    Cat = "CAT",     Gpx1 = "GPX1",   Nqo1 = "NQO1",
  Hmox1 = "HMOX1",  Hif1a = "HIF1A", Vegfa = "VEGFA", Akt1 = "AKT1",
  Mtor = "MTOR",    Cdkn1a = "CDKN1A", Mmp9 = "MMP9"
)
# 小鼠基因名 -> Entrez Gene ID（CMap build a2geneid 可能要求用 Entrez ID 提交，
# 仅用 gene_symbol 会触发 checkGenesets: No valid features found）
mouse_to_entrez <- c(
  Nfkb1 = "4790",  Trp53 = "7157",  Bax = "581",     Bcl2 = "596",
  Casp3 = "836",   Casp8 = "841",   Mapk1 = "5594",  Mapk8 = "5599",
  Mapk14 = "1432", Pparg = "5468",  Ptgs2 = "5743",  Sod1 = "6647",
  Sod2 = "6648",   Cat = "847",     Gpx1 = "2876",   Nqo1 = "1728",
  Hmox1 = "3162",  Hif1a = "3091",  Vegfa = "7422",  Akt1 = "207",
  Mtor = "2475",   Cdkn1a = "1026", Mmp9 = "4318"
)
if (id_type == "entrez") {
  human_genes <- unname(mouse_to_entrez[mouse_genes])
  if (any(is.na(human_genes))) stop("存在无法映射为 Entrez ID 的小鼠基因")
} else {
  human_genes <- unname(mouse_to_human[mouse_genes])
  if (any(is.na(human_genes))) stop("存在无法映射为人源符号的小鼠基因")
}
if (landmark_only == "true") {
  if (id_type == "entrez") {
    landmark_ids <- c("1026", "7157", "207", "581", "596", "836", "847",
                      "5468", "3091", "5743", "3162")
  } else {
    landmark_ids <- c("CDKN1A", "TP53", "AKT1", "BAX", "BCL2", "CASP3", "CAT",
                      "PPARG", "HIF1A", "PTGS2", "HMOX1")
  }
  human_genes <- intersect(human_genes, landmark_ids)
  cat(sprintf("landmark-only：仅使用 %d 个 CMap landmark 基因/ID\n",
              length(human_genes)))
}

up_gmt <- file.path(gmt_dir, "up_23targets.gmt")
down_gmt <- file.path(gmt_dir, "down_empty.gmt")
up_line <- paste(c("perilla_23_targets", "Perilla 23-target signature", human_genes),
                 collapse = "\t")
# GMT 必须使用 LF 换行：Windows 下 writeLines 默认写 CRLF，会导致 CMap
# checkGenesets 解析失败（No valid features found）。用 file(newline="\n") 强制 LF。
write_gmt_lf <- function(path, line) {
  con <- file(path, "wb")  # 二进制模式，避免 Windows CRLF 换行转换
  writeLines(line, con)
  close(con)
}
write_gmt_lf(up_gmt, up_line)
write_gmt_lf(down_gmt, "perilla_23_targets_down\tempty down set")

cat("== 查询签名（23 靶基因，人源符号）==\n")
cat(paste(human_genes, collapse = ", "), "\n")

# ---------- 2. 提交作业 ----------
# 采用 labsyspharm/cluequery（CMap 官方团队）当前有效的提交方式：
#   字段名 up-cmapfile / down-cmapfile，文件内容直接作为 JSON 字符串值，
#   encode="json"，tool_id=sig_gutc_tool（查询 Touchstone/L1000 数据集）。
# 旧的 multipart + uptag-cmapfile/dntag-cmapfile 字段名已不被接受（返回 400）。
submit_job <- function(tool_id) {
  url <- paste0(API, "/jobs")
  up_content <- readChar(up_gmt, file.size(up_gmt))
  # down 基因集为空，CMap 要求每个基因集 >=10 个基因且 up/down 名称需配对；
  # 无 down 时仅提交 up 基因集（不传 down-cmapfile 字段）。
  body <- list(
    name = "perilla_23_targets_cmap",
    `up-cmapfile` = up_content,
    data_type = "L1000",
    dataset = "Touchstone",
    tool_id = tool_id
  )
  if (tool_id == "sig_queryl1k_tool") body$ts_version <- "1.0"
  resp <- httr::POST(url,
                     httr::add_headers(user_key = key),
                     body = body,
                     encode = "json")
  txt <- paste(httr::content(resp, "text"), collapse = "")
  # 优先按响应内容判定：含 result.job_id 即视为提交成功（http_status 在个别
  # 响应上可能取不到，以内容为准更稳健）
  js <- tryCatch(fromJSON(txt), error = function(e) NULL)
  if (!is.null(js) && !is.null(js$result$job_id)) {
    return(js$result$job_id)
  }
  st <- httr::http_status(resp)
  st <- suppressWarnings(as.integer(st[length(st)]))
  if (is.na(st)) st <- 0
  stop(sprintf("作业提交失败，HTTP %d：%s", st, txt))
}

poll_job <- function(job_id) {
  url <- paste0(API, "/jobs/findByJobId/", job_id)
  resp <- httr::GET(url, httr::add_headers(user_key = key, Accept = "application/json"))
  txt <- paste(httr::content(resp, "text"), collapse = "")
  # 优先按内容判定：响应为含 status 字段的有效 JSON 即视为成功（http_status
  # 在个别响应上可能取不到 NA，以内容为准更稳健）
  js <- tryCatch(fromJSON(txt), error = function(e) NULL)
  if (is.null(js) || is.null(js$status)) {
    st <- httr::http_status(resp)
    st <- suppressWarnings(as.integer(st[length(st)]))
    if (is.na(st)) st <- 0
    stop(sprintf("轮询失败，HTTP %d：%s", st, txt))
  }
  js
}

# ---------- 3. 执行 ----------
job_id_file <- file.path(res_dir, "cmap_job_id.rds")

if (stage == "submit") {
  cat("== 仅提交作业 ==\n")
  job_id <- submit_job(tool)
  saveRDS(job_id, job_id_file)
  cat(sprintf("作业已提交，job_id = %s\n", job_id))
  cat("用 --stage=run 继续轮询下载。\n")
  quit(save = "no", status = 0)
}

# stage == "run"
if (file.exists(job_id_file)) {
  job_id <- readRDS(job_id_file)
  cat(sprintf("复用已有 job_id = %s\n", job_id))
} else {
  cat("== 提交作业 ==\n")
  job_id <- submit_job(tool)
  saveRDS(job_id, job_id_file)
  cat(sprintf("作业已提交，job_id = %s\n", job_id))
}

# 轮询
cat(sprintf("== 轮询作业（间隔 %ds，超时 %ds）==\n", poll_interval, timeout_poll))
t_start <- as.integer(Sys.time())
job_status <- NULL
done <- FALSE
while (TRUE) {
  job_status <- poll_job(job_id)
  st_status <- job_status$status %||% "false"
  dl_status <- job_status$download_status %||% "false"
  cat(sprintf("[%s] status=%s download_status=%s\n",
              format(Sys.time(), "%H:%M:%S"), st_status, dl_status))
  if (st_status == "completed" && dl_status == "completed") {
    done <- TRUE
    break
  }
  if (st_status == "failed" || !is.null(job_status$errorMessage) &&
      job_status$errorMessage != "") {
    stop("作业失败：" , toJSON(job_status, pretty = TRUE))
  }
  if (as.integer(Sys.time()) - t_start > timeout_poll) {
    cat(sprintf("轮询超时（%ds）。job_id=%s 已保存，可稍后用 --stage=run 继续。\n",
                timeout_poll, job_id))
    saveRDS(job_status, file.path(res_dir, "cmap_job_status_timeout.rds"))
    quit(save = "no", status = 0)
  }
  Sys.sleep(poll_interval)
}

# 下载
dl_url <- job_status$download_url
if (is.null(dl_url) || dl_url == "") stop("作业完成但无 download_url")
if (grepl("^//", dl_url)) dl_url <- paste0("https:", dl_url)
cat(sprintf("== 下载结果：%s ==\n", dl_url))
tar_dest <- file.path(gmt_dir, paste0("cmap_results_", job_id, ".tar.gz"))
download.file(dl_url, tar_dest, quiet = TRUE, mode = "wb")
cat(sprintf("已下载 %s\n", tar_dest))

# 解压
untar_dest <- file.path(gmt_dir, paste0("cmap_results_", job_id))
untar(tar_dest, exdir = file.path(gmt_dir, "unpack"))
cat("== 解压内容 ==\n")
unpack_dir <- file.path(gmt_dir, "unpack", paste0("cmap_results_", job_id))
list_files <- list.files(unpack_dir, recursive = TRUE, full.names = TRUE)
print(list_files)

# 保存作业状态
saveRDS(job_status, file.path(res_dir, "cmap_job_status_completed.rds"))
cat("\n下载与解压完成，待解析结果文件。\n")
