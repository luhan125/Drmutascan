#!/bin/bash
#============================================================
# fasta_find_mutation.sh — DRMutaScan v1.2.1 单基因核心编排
#
# v1.2.1 性能优化（不改变任何比对参数、阈值、判定逻辑与结果）：
#   1. 删除从未被下游读取的第二次 blastn（原 o7.out）；
#   2. 删除从未被下游读取的第二次 lastal（原 NanoFilt.BlastTab+）；
#   3. makeblastdb 日志改为按样本独立文件，消除共享 log；
#   4. 支持样本级并行：JOBS=N（默认 1，等同原串行行为）；
#      配套 BLAST_THREADS（默认 12）、LAST_THREADS（默认 4）。
#============================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ -z "$DRMUTASCAN_HOME" ]; then
    DRMUTASCAN_HOME="$(dirname "$SCRIPT_DIR")"
fi
script="$SCRIPT_DIR"

# ---------------- 性能参数（仅资源调度，不影响判定）----------------
JOBS="${JOBS:-1}"
BLAST_THREADS="${BLAST_THREADS:-12}"
LAST_THREADS="${LAST_THREADS:-4}"

GENOME_DIR="$1"
GENE_FASTA="$2"
WORK="$3"

# 目录结构与原版完全一致
mkdir -p "$WORK/results/results" \
         "$WORK/results/blast" \
         "$WORK/results/blast2" \
         "$WORK/results/getMutGen/fasta" \
         "$WORK/results/getMutGen/fastq" \
         "$WORK/database/mutstrain" \
         "$WORK/database/ref_genome" \
         "$WORK/database/blastIndex" \
         "$WORK/database/lastIndex" \
         "$WORK/results/001_SNP/Fit_fasta" \
         "$WORK/results/001_SNP/Mpileup_SNP" \
         "$WORK/results/002_indel/Fit_fasta" \
         "$WORK/results/002_indel/Mpileup_count" \
         "$WORK/results/003_indel"

query=$(basename "$GENE_FASTA")
wildstrain="${query%%.*}"

cp "$GENOME_DIR"/* "$WORK/database/mutstrain/" 2>/dev/null

# ========== 阶段 A：每样本 BLAST 定位 + 提取目标基因 ==========
stage_a() {
    local i="$1"
    local mutstrain="${i%%.*}"

    makeblastdb -in "$WORK/database/mutstrain/$i" -dbtype nucl -title "$i" -parse_seqids \
        -out "$WORK/database/blastIndex/$i" \
        -logfile "$WORK/database/blastIndex/$i.makeblastdb.log"

    blastn -num_threads "$BLAST_THREADS" -query "$GENE_FASTA" -db "$WORK/database/blastIndex/$i" \
        -out "$WORK/results/blast/$query.$i.o6.out" \
        -outfmt '7 qseqid sseqid mismatch gaps qlen slen qstart qend sstart send bitscore'

    grep -v '#' "$WORK/results/blast/$query.$i.o6.out" > "$WORK/results/blast/$query.$i.o6.out.withoutAnnotation"

    local count
    count=$(wc -l < "$WORK/results/blast/$query.$i.o6.out")
    if [ "$count" -ge 7 ]; then
        python "$script/getSeqLocFromblast2.3.py" \
            -i "$WORK/results/blast/$query.$i.o6.out.withoutAnnotation" \
            -f "$GENE_FASTA" -o "$WORK/results/getMutGen/fasta"
        samtools faidx "$WORK/database/mutstrain/$i"
        bedtools getfasta -fi "$WORK/database/mutstrain/$i" \
            -bed "$WORK/results/getMutGen/fasta/${wildstrain}.${mutstrain}.bed" -s \
            -fo "$WORK/results/getMutGen/fasta/${wildstrain}.${mutstrain}.fasta" -name
        sed -i 's/(+)$//; s/(-)$//' "$WORK/results/getMutGen/fasta/${wildstrain}.${mutstrain}.fasta"
    else
        touch "$WORK/results/getMutGen/fasta/${wildstrain}.${mutstrain}.fasta"
        echo "can not find $wildstrain in $mutstrain"
    fi
}
export -f stage_a
export WORK GENE_FASTA BLAST_THREADS script wildstrain query

mapfile -t GENOME_FILES < <(ls "$GENOME_DIR" | grep -E '\.(fasta|fa|fna)$')
printf '%s\n' "${GENOME_FILES[@]}" | xargs -P "$JOBS" -I{} bash -c 'stage_a "$@"' _ {}

# ========== 阶段 B：合并 + 参考 LAST 库 + 转 FASTQ ==========
cat "$WORK/results/getMutGen/fasta/"*.fasta > "$WORK/results/getMutGen/fasta/${wildstrain}.mutation.fasta"

cp "$GENE_FASTA" "$WORK/database/ref_genome/"
for i in $(ls "$WORK/database/ref_genome" | grep -E '\.(fasta|fa|fna)$'); do
    lastdb -uYASS -R01 "$WORK/database/lastIndex/$i" "$WORK/database/ref_genome/$i"
    samtools dict "$WORK/database/ref_genome/$i" > "$WORK/database/lastIndex/$i.dict"
done

python "$script/Fasta2Fastq2Split.py" \
    -i "$WORK/results/getMutGen/fasta/${wildstrain}.mutation.fasta" \
    -o "$WORK/results/getMutGen/fastq"

# ========== 阶段 C+D：每样本 LAST 比对/mpileup + 大 indel BLAST ==========
stage_cd() {
    local i="$1"          # 样本 fastq 文件名
    local mutantStrain="${i%%.*}.fasta"   # 该样本对应的 .fasta 混合文件

    # --- C：LAST 比对 + mpileup + SNP/小 indel ---
    for ref in $(ls "$WORK/database/ref_genome" | grep -E '\.(fasta|fa|fna)$'); do
        lastal -Q1 -P "$LAST_THREADS" -q 1 -b 1 -Q 0 -a 1 -e 45 \
            "$WORK/database/lastIndex/$ref" "$WORK/results/getMutGen/fastq/$i" | \
            maf-convert -f "$WORK/database/lastIndex/$ref.dict" sam \
            -r 'ID:[id] PL:[nanopore] SM:[sample]' > "$WORK/results/getMutGen/fastq/$i.sam"

        samtools view -bS "$WORK/results/getMutGen/fastq/$i.sam" | \
            samtools sort - > "$WORK/results/getMutGen/fastq/$i.sam.sorted.bam"
        samtools index "$WORK/results/getMutGen/fastq/$i.sam.sorted.bam"
        samtools mpileup -a -s -f "$WORK/database/ref_genome/$ref" \
            "$WORK/results/getMutGen/fastq/$i.sam.sorted.bam" > "$WORK/results/getMutGen/fastq/$i.mpileup.txt"

        rm -f "$WORK/results/getMutGen/fastq/$i.sam" \
              "$WORK/results/getMutGen/fastq/$i.sam.sorted.bam" \
              "$WORK/results/getMutGen/fastq/$i.sam.sorted.bam.bai"

        python "$script/getSNPinlast1.1.py" -f "$WORK/database/ref_genome/$ref" \
            -m "$WORK/results/getMutGen/fastq/$i.mpileup.txt" -o "$WORK/results" \
            -s "$WORK/results/001_SNP/Mpileup_SNP/${i}.${ref}.mpileup_SNP.txt"
        python "$script/getSmallIndelinlast1.2.py" -f "$WORK/database/ref_genome/$ref" \
            -m "$WORK/results/getMutGen/fastq/$i.mpileup.txt" -o "$WORK/results"
    done

    # --- D：大 indel 二次 BLAST ---
    if [ -f "$WORK/results/getMutGen/fastq/$mutantStrain" ]; then
        for ref in $(ls "$WORK/database/ref_genome" | grep -E '\.(fasta|fa|fna)$'); do
            makeblastdb -in "$WORK/results/getMutGen/fastq/$mutantStrain" -dbtype nucl \
                -title "$mutantStrain" -parse_seqids \
                -out "$WORK/database/blastIndex/$mutantStrain" \
                -logfile "$WORK/database/blastIndex/$mutantStrain.makeblastdb.log"
            blastn -num_threads "$BLAST_THREADS" -query "$WORK/database/ref_genome/$ref" \
                -db "$WORK/database/blastIndex/$mutantStrain" \
                -out "$WORK/results/blast2/$mutantStrain.$ref.o6.out" \
                -outfmt '7 qseqid sseqid mismatch gaps qlen slen qstart qend sstart send bitscore'
            python "$script/getLongIndelinblast.py" \
                -i "$WORK/results/blast2/$mutantStrain.$ref.o6.out" \
                -w "$WORK/database/ref_genome/$ref" \
                -m "$WORK/results/getMutGen/fastq/$mutantStrain" -o "$WORK/results"
        done
    fi
}
export -f stage_cd
export LAST_THREADS

mapfile -t FASTQ_FILES < <(ls "$WORK/results/getMutGen/fastq" | grep -E '\.(fastq|fq)$')
printf '%s\n' "${FASTQ_FILES[@]}" | xargs -P "$JOBS" -I{} bash -c 'stage_cd "$@"' _ {}

# ========== 阶段 E：归并（与原逻辑完全一致）==========
cd "$WORK/results/001_SNP" || exit 1
awk 'BEGIN{printf "%s\t%s\t%s\t%s\n","mutation_gene","SNP_DNA_mut","SNP_codon_mut","SNP_AA_mut"}' > "${wildstrain}_results_SNP.txt"
cat *_SNP_results.txt >> "${wildstrain}_results_SNP.txt"
cp "$WORK/results/001_SNP/${wildstrain}_results_SNP.txt" "$WORK/results/results/"

cd "$WORK/results/002_indel" || exit 1
awk 'BEGIN{printf "%s\t%s\t%s\t%s\t%s\n","mutation_gene","short_tandem_repeat_insert","002_insert_infor","short_tandem_repeat_del","002_del_infor"}' > "${wildstrain}_results_002_Indel.txt"
cat *_Indel_results.txt >> "${wildstrain}_results_002_Indel.txt"
cp "$WORK/results/002_indel/${wildstrain}_results_002_Indel.txt" "$WORK/results/results/"

cd "$WORK/results/003_indel" || exit 1
awk 'BEGIN{printf "%s\t%s\n","mutation_gene","003_insert_info"}' > "${wildstrain}_results_003_insert.txt"
awk 'BEGIN{printf "%s\t%s\n","mutation_gene","003_del_info"}' > "${wildstrain}_results_003_del.txt"
cat *_insert_results.txt >> "${wildstrain}_results_003_insert.txt"
cat *_del_results.txt >> "${wildstrain}_results_003_del.txt"
cp "$WORK/results/003_indel/${wildstrain}_results_003_insert.txt" "$WORK/results/results/"
cp "$WORK/results/003_indel/${wildstrain}_results_003_del.txt" "$WORK/results/results/"

cd "$WORK/results/results" || exit 1
cut -f 2 "${wildstrain}_results_002_Indel.txt" > 002_short_tandem_repeat_insert.txt
cut -f 3 "${wildstrain}_results_002_Indel.txt" > 002_insert.txt
cut -f 4 "${wildstrain}_results_002_Indel.txt" > 002_short_tandem_repeat_del.txt
cut -f 5 "${wildstrain}_results_002_Indel.txt" > 002_del.txt
cut -f 2 "${wildstrain}_results_003_insert.txt" > 003_insert.txt
cut -f 2 "${wildstrain}_results_003_del.txt" > 003_del.txt
paste "${wildstrain}_results_SNP.txt" 002_short_tandem_repeat_insert.txt 002_insert.txt 002_short_tandem_repeat_del.txt 002_del.txt 003_insert.txt 003_del.txt > "${wildstrain}_results_SNP_indel.txt"

cp "$WORK/results/001_SNP/Mpileup_SNP/"* "$WORK/results/results/" 2>/dev/null || true
echo "Finished for $wildstrain"
