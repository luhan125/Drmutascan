#!/bin/bash

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ -z "$DRMUTASCAN_HOME" ]; then
    DRMUTASCAN_HOME="$(dirname "$SCRIPT_DIR")"
fi
script="$SCRIPT_DIR"

mkdir -p "$3/results/results" \
         "$3/results/blast" \
         "$3/results/blast2" \
         "$3/results/getMutGen/fasta" \
         "$3/results/getMutGen/fastq" \
         "$3/database/mutstrain" \
         "$3/database/ref_genome" \
         "$3/database/blastIndex" \
         "$3/database/lastIndex" \
         "$3/results/001_SNP/Fit_fasta" \
         "$3/results/001_SNP/Mpileup_SNP" \
         "$3/results/002_indel/Fit_fasta" \
         "$3/results/002_indel/Mpileup_count" \
         "$3/results/003_indel"

query=$(echo "$2" | sed 's/.*\///')
wildstrain="${query%%.*}"

cp "$1"/* "$3/database/mutstrain/" 2>/dev/null
cd "$3/database/mutstrain" || exit 1

for i in $(ls "$1" | grep -E '\.(fasta|fa|fna)$'); do
    mutstrain="${i%%.*}"
    makeblastdb -in "$3/database/mutstrain/$i" -dbtype nucl -title "$i" -parse_seqids -out "$3/database/blastIndex/$i" -logfile log
    blastn -num_threads 12 -query "$2" -db "$3/database/blastIndex/$i" -out "$3/results/blast/$query.$i.o7.out" -outfmt 7
    blastn -num_threads 12 -query "$2" -db "$3/database/blastIndex/$i" -out "$3/results/blast/$query.$i.o6.out" -outfmt '7 qseqid sseqid mismatch gaps qlen slen qstart qend sstart send bitscore'
    grep -v '#' "$3/results/blast/$query.$i.o6.out" > "$3/results/blast/$query.$i.o6.out.withoutAnnotation"

    count=$(wc -l < "$3/results/blast/$query.$i.o6.out")
    if [ "$count" -ge 7 ]; then
        python "$script/getSeqLocFromblast2.3.py" -i "$3/results/blast/$query.$i.o6.out.withoutAnnotation" -f "$2" -o "$3/results/getMutGen/fasta"
        samtools faidx "$3/database/mutstrain/$i"
        bedtools getfasta -fi "$3/database/mutstrain/$i" -bed "$3/results/getMutGen/fasta/${wildstrain}.${mutstrain}.bed" -s -fo "$3/results/getMutGen/fasta/${wildstrain}.${mutstrain}.fasta" -name
	sed -i 's/(+)$//; s/(-)$//' "$3/results/getMutGen/fasta/${wildstrain}.${mutstrain}.fasta"
    else
        touch "$3/results/getMutGen/fasta/${wildstrain}.${mutstrain}.fasta"
        echo "can not find $wildstrain in $mutstrain"
    fi
done

cat "$3/results/getMutGen/fasta/"*.fasta > "$3/results/getMutGen/fasta/${wildstrain}.mutation.fasta"

cp "$2" "$3/database/ref_genome/"
cd "$3/database/ref_genome" || exit 1
for i in $(ls "$3/database/ref_genome" | grep -E '\.(fasta|fa|fna)$'); do
    lastdb -uYASS -R01 "$3/database/lastIndex/$i" "$i"
    java -jar "${SCRIPT_DIR}/picard.jar" CreateSequenceDictionary R="$i" O="$3/database/lastIndex/$i.dict"
done

python "$script/Fasta2Fastq2Split.py" -i "$3/results/getMutGen/fasta/${wildstrain}.mutation.fasta" -o "$3/results/getMutGen/fastq"

cd "$3/results/getMutGen/fastq" || exit 1
for ref in $(ls "$3/database/ref_genome" | grep -E '\.(fasta|fa|fna)$'); do
    for i in $(ls "$3/results/getMutGen/fastq" | grep -E '\.(fastq|fq)$'); do
        lastal -Q1 -P 4 -q 1 -b 1 -Q 0 -a 1 -e 45 "$3/database/lastIndex/$ref" "$i" | \
            maf-convert -f "$3/database/lastIndex/$ref.dict" sam -r 'ID:[id] PL:[nanopore] SM:[sample]' > "$i.sam"
        lastal -Q1 -P 4 -q 1 -b 1 -Q 0 -a 1 -e 45 -f BlastTab+ "$3/database/lastIndex/$ref" "$i" | \
            grep -v '^#' > "$i.NanoFilt.BlastTab+"

        samtools view -bS "$i.sam" | samtools sort - > "$i.sam.sorted.bam"
        samtools index "$i.sam.sorted.bam"
        samtools mpileup -a -s -f "$3/database/ref_genome/$ref" "$i.sam.sorted.bam" > "$i.mpileup.txt"

        rm -f "$i.sam" "$i.sam.sorted.bam" "$i.sam.sorted.bam.bai"

        python "$script/getSNPinlast1.1.py" -f "$3/database/ref_genome/$ref" -m "$i.mpileup.txt" -o "$3/results" -s "$3/results/001_SNP/Mpileup_SNP/${i}.${ref}.mpileup_SNP.txt"
        python "$script/getSmallIndelinlast1.2.py" -f "$3/database/ref_genome/$ref" -m "$i.mpileup.txt" -o "$3/results"
    done
done

for mutantStrain in $(ls "$3/results/getMutGen/fastq" | grep -E '\.(fasta|fa|fna)$'); do
    for i in $(ls "$3/database/ref_genome" | grep -E '\.(fasta|fa|fna)$'); do
        makeblastdb -in "$3/results/getMutGen/fastq/$mutantStrain" -dbtype nucl -title "$mutantStrain" -parse_seqids -out "$3/database/blastIndex/$mutantStrain" -logfile log
        blastn -num_threads 12 -query "$3/database/ref_genome/$i" -db "$3/database/blastIndex/$mutantStrain" -out "$3/results/blast2/$mutantStrain.$i.o6.out" -outfmt '7 qseqid sseqid mismatch gaps qlen slen qstart qend sstart send bitscore'
        python "$script/getLongIndelinblast.py" -i "$3/results/blast2/$mutantStrain.$i.o6.out" -w "$3/database/ref_genome/$i" -m "$3/results/getMutGen/fastq/$mutantStrain" -o "$3/results"
    done
done

cd "$3/results/001_SNP" || exit 1
awk 'BEGIN{printf "%s\t%s\t%s\t%s\n","mutation_gene","SNP_DNA_mut","SNP_codon_mut","SNP_AA_mut"}' > "${wildstrain}_results_SNP.txt"
cat *_SNP_results.txt >> "${wildstrain}_results_SNP.txt"
cp "$3/results/001_SNP/${wildstrain}_results_SNP.txt" "$3/results/results/"

cd "$3/results/002_indel" || exit 1
awk 'BEGIN{printf "%s\t%s\t%s\t%s\t%s\n","mutation_gene","short_tandem_repeat_insert","002_insert_infor","short_tandem_repeat_del","002_del_infor"}' > "${wildstrain}_results_002_Indel.txt"
cat *_Indel_results.txt >> "${wildstrain}_results_002_Indel.txt"
cp "$3/results/002_indel/${wildstrain}_results_002_Indel.txt" "$3/results/results/"

cd "$3/results/003_indel" || exit 1
awk 'BEGIN{printf "%s\t%s\n","mutation_gene","003_insert_info"}' > "${wildstrain}_results_003_insert.txt"
awk 'BEGIN{printf "%s\t%s\n","mutation_gene","003_del_info"}' > "${wildstrain}_results_003_del.txt"
cat *_insert_results.txt >> "${wildstrain}_results_003_insert.txt"
cat *_del_results.txt >> "${wildstrain}_results_003_del.txt"
cp "$3/results/003_indel/${wildstrain}_results_003_insert.txt" "$3/results/results/"
cp "$3/results/003_indel/${wildstrain}_results_003_del.txt" "$3/results/results/"

cd "$3/results/results" || exit 1
cut -f 2 "${wildstrain}_results_002_Indel.txt" > 002_short_tandem_repeat_insert.txt
cut -f 3 "${wildstrain}_results_002_Indel.txt" > 002_insert.txt
cut -f 4 "${wildstrain}_results_002_Indel.txt" > 002_short_tandem_repeat_del.txt
cut -f 5 "${wildstrain}_results_002_Indel.txt" > 002_del.txt
cut -f 2 "${wildstrain}_results_003_insert.txt" > 003_insert.txt
cut -f 2 "${wildstrain}_results_003_del.txt" > 003_del.txt
paste "${wildstrain}_results_SNP.txt" 002_short_tandem_repeat_insert.txt 002_insert.txt 002_short_tandem_repeat_del.txt 002_del.txt 003_insert.txt 003_del.txt > "${wildstrain}_results_SNP_indel.txt"

cp "$3/results/001_SNP/Mpileup_SNP/"* "$3/results/results/" 2>/dev/null || true
echo "Finished for $wildstrain"
