#!/bin/bash
#============================================================
# clean_intermediates.sh  —  DRMutaScan v1.2 安全清理脚本
#
# 作用：删除每个基因“运行结束后不再需要”的重型中间文件，显著降低磁盘占用。
#
# 安全原则：
#   1. 只删除逐基因目录下的中间文件，绝不触碰 IDoc/、results/、sample_infor.txt。
#   2. 仅当该基因的最终结果文件已存在于 IDoc/ 时才清理，
#      防止误删尚未跑完的基因（最终结果未生成则跳过并提示）。
#   3. 两级清理：
#        safe（默认）：只删最重的 database/（基因组副本 + BLAST/LAST 索引）。
#        deep（--deep）：额外删除 getMutGen/、blast/、blast2/、Fit_fasta、
#                        Mpileup_count 等工作目录。
#   4. --dry-run 只打印将要删除的内容与体积，不真正删除。
#
# 用法：
#   bash clean_intermediates.sh <OUT_DIR> [--safe|--deep] [--dry-run] [--yes]
#
# 同时本脚本可被 DRMutaScan 主程序 source，调用 clean_gene_dir 做单基因清理。
#============================================================

# ---------------- 全局参数（source 时也可被外部覆盖）----------------
CLEAN_LEVEL="${CLEAN_LEVEL:-safe}"
CLEAN_DRY_RUN="${CLEAN_DRY_RUN:-0}"
CLEAN_FREED_KB=0   # 累计删除（或预计删除）的 KB 数

# 打印一条带时间戳的日志
log() {
    echo "[$(date '+%H:%M:%S')] $*"
}

# 删除单个路径；dry-run 时仅打印。仅处理“存在的路径”。
remove_path() {
    local target="$1"
    if [ ! -e "$target" ]; then
        return 0
    fi
    local size size_kb
    size=$(du -sh "$target" 2>/dev/null | awk '{print $1}')
    size_kb=$(du -sk "$target" 2>/dev/null | awk '{print $1}')
    CLEAN_FREED_KB=$((CLEAN_FREED_KB + size_kb))
    if [ "$CLEAN_DRY_RUN" = "1" ]; then
        log "  [dry-run] 将删除 ($size) $target"
    else
        log "  删除 ($size) $target"
        rm -rf "$target"
    fi
}

# 清理单个基因目录
# 用法：clean_gene_dir <OUT_DIR> <gene>
clean_gene_dir() {
    local out_dir="$1"
    local gene="$2"
    local idoc_file="$out_dir/IDoc/${gene}_results_SNP_indel.txt"
    local gene_dir="$out_dir/$gene"

    # 安全校验：最终结果必须已经写入 IDoc，否则跳过
    if [ ! -f "$idoc_file" ]; then
        log "跳过 $gene：未在 IDoc/ 找到最终结果文件，可能尚未跑完，不清理。"
        return 1
    fi

    log "处理基因 $gene（级别：$CLEAN_LEVEL）"

    # safe 级：最重的数据库目录（基因组副本 + 全部索引）
    remove_path "$gene_dir/database"

    # deep 级：其余工作目录
    if [ "$CLEAN_LEVEL" = "deep" ]; then
        remove_path "$gene_dir/results/getMutGen"
        remove_path "$gene_dir/results/blast"
        remove_path "$gene_dir/results/blast2"
        remove_path "$gene_dir/results/001_SNP/Fit_fasta"
        remove_path "$gene_dir/results/002_indel/Fit_fasta"
        remove_path "$gene_dir/results/002_indel/Mpileup_count"
    fi
}

# 遍历 OUT_DIR 下全部基因目录（排除 IDoc、results）
clean_all() {
    local out_dir="$1"
    CLEAN_FREED_KB=0

    local path gene
    for path in "$out_dir"/*/; do
        gene=$(basename "$path")
        if [ "$gene" = "IDoc" ] || [ "$gene" = "results" ]; then
            continue
        fi
        clean_gene_dir "$out_dir" "$gene"
    done

    if [ "$CLEAN_DRY_RUN" = "1" ]; then
        log "预演完成：预计可释放约 $((CLEAN_FREED_KB / 1024)) MB，未实际删除。"
    else
        log "清理完成：实际释放约 $((CLEAN_FREED_KB / 1024)) MB。"
    fi
}

# ---------------- 命令行入口 ----------------
main() {
    local out_dir=""
    local assume_yes=0

    while [ $# -gt 0 ]; do
        case "$1" in
            --safe) CLEAN_LEVEL="safe" ;;
            --deep) CLEAN_LEVEL="deep" ;;
            --dry-run) CLEAN_DRY_RUN="1" ;;
            --yes|-y) assume_yes=1 ;;
            -h|--help)
                grep '^#' "$0" | sed 's/^# \{0,1\}//'
                exit 0 ;;
            *)
                if [ -z "$out_dir" ]; then
                    out_dir="$1"
                else
                    echo "未知参数：$1" >&2
                    exit 2
                fi ;;
        esac
        shift
    done

    if [ -z "$out_dir" ]; then
        echo "用法：bash clean_intermediates.sh <OUT_DIR> [--safe|--deep] [--dry-run] [--yes]" >&2
        exit 2
    fi
    if [ ! -d "$out_dir" ]; then
        echo "错误：输出目录不存在：$out_dir" >&2
        exit 2
    fi

    # 去掉末尾斜杠，保持路径规范
    out_dir="${out_dir%/}"

    log "目标 OUT_DIR = $out_dir"
    log "清理级别 = $CLEAN_LEVEL，dry-run = $CLEAN_DRY_RUN"

    if [ "$CLEAN_DRY_RUN" != "1" ] && [ "$assume_yes" != "1" ]; then
        printf '确认删除上述安全中间文件？输入 y 继续，其它键取消：'
        read -r answer
        if [ "$answer" != "y" ] && [ "$answer" != "Y" ]; then
            echo "已取消。"
            exit 0
        fi
    fi

    clean_all "$out_dir"
}

# 仅在被直接执行时进入 CLI；被 source 时只暴露函数
if [ "${BASH_SOURCE[0]}" = "${0}" ]; then
    main "$@"
fi
