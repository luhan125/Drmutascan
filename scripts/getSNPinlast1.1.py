#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
@author = 'LuHan'
@date = '2022/08/15'
功能：KPC-2基因突变体基因组找SNP和INDEL，该脚本为找SNP
description：通过mpileup文件查找SNP，并在结果文件中体现氨基酸突变信息
"""

import argparse
import re
from re import match
import pandas as pd
import os

def myParser():
    parser = argparse.ArgumentParser(description='InDel module')
    parser.add_argument('-m', '--input_mpileup', help='输入mpileup文件')
    parser.add_argument('-f', '--input_fasta', help='输入参考菌株基因的基因组fasta文件')
    parser.add_argument('-s', '--output_mpileup_SNP', help='输出SNP位点文件')
    parser.add_argument('-o', '--output_sample_path', help="输出文件路径")
    args = parser.parse_args()
    return args


class ReferenceFasta(object):
    def __init__(self, input_fasta):
        with open(input_fasta, "r") as ref_fa:
            self.ref_fa_dict = {}
            for line in ref_fa:
                if line.startswith('>'):
                    read_name = line.lstrip('>').split()[0]
                    self.ref_fa_dict[read_name] = ''
                else:
                    self.ref_fa_dict[read_name] += line[:-1]

        self.protein_dict = {}
        for k, v in self.ref_fa_dict.items():
            self.protein_dict[k] = translate_DNA(v)


def extractname(input_mpileup):
    dirname, filename = os.path.split(input_mpileup)
    mutant_strain = filename.split('.')[0]
    return mutant_strain


def extractCigarSeq(position, sequence, ref, phred, mapq):
    letters = dict([('A', list()), ('C', list()), ('G', list()), ('T', list()), ('N', list()),
                    ('Insert_seq', list()), ('Del_seq', list()), ('Insert_num', list()), ('Del_num', list())])
    lettersKeys = letters.keys()
    sequence = sequence.upper()
    asciiOffset = 33
    positionSeq = 0
    positionPhred = 0
    positionMapq = 0
    i = 0
    cigarSeq = 1
    while positionSeq < cigarSeq:
        currentData = sequence[positionSeq]
        if currentData == "^":
            if sequence[positionSeq + 2] == "," or sequence[positionSeq + 2] == ".":
                phredVal = ord(phred[positionPhred]) - asciiOffset
                mapqVal = ord(mapq[positionMapq]) - asciiOffset
                letters[ref].append((phredVal, mapqVal))
                letters['Del_seq'].append('0')
                letters['Insert_seq'].append('0')
                positionPhred += 1
                positionMapq += 1
            if sequence[positionSeq + 2] in lettersKeys:
                phredVal = ord(phred[positionPhred]) - asciiOffset
                mapqVal = ord(mapq[positionMapq]) - asciiOffset
                letters[sequence[positionSeq + 2]].append((phredVal, mapqVal))
                letters['Del_seq'].append('0')
                letters['Insert_seq'].append('0')
                positionPhred += 1
                positionMapq += 1
            positionSeq += 1
        elif currentData == "," or currentData == ".":
            phredVal = ord(phred[positionPhred]) - asciiOffset
            mapqVal = ord(mapq[positionMapq]) - asciiOffset
            letters[ref].append((phredVal, mapqVal))
            letters['Del_seq'].append('0')
            letters['Insert_seq'].append('0')
            positionSeq += 1
            positionPhred += 1
            positionMapq += 1
        elif currentData in lettersKeys:
            phredVal = ord(phred[positionPhred]) - asciiOffset
            mapqVal = ord(mapq[positionMapq]) - asciiOffset
            letters[currentData].append((phredVal, mapqVal))
            letters['Del_seq'].append('0')
            letters['Insert_seq'].append('0')
            positionSeq += 1
            positionPhred += 1
            positionMapq += 1
        elif currentData == "+":
            res = match(r"[+](\d+)([ATGCN]+)", sequence[positionSeq:len(sequence)])
            insertLength = res.groups()[0]
            insertSeq = res.groups()[1]
            letters['Insert_seq'][-1] = '+' + insertLength + insertSeq
            letters['Insert_num'].append((-1, -1))
            positionSeq = positionSeq + 1 + len(insertLength) + int(insertLength)
        elif currentData == "-":
            res = match(r"[-](\d+)([ATGCN]+)", sequence[positionSeq:len(sequence)])
            delLength = res.groups()[0]
            delSeq = res.groups()[1]
            letters['Del_seq'][-1] = delSeq
            letters['Del_num'].append((-1, -1))
            positionSeq = positionSeq + 1 + len(delLength) + int(delLength)
        elif currentData == "*":
            i += 1
            letters['Del_seq'].append('*')
            letters['Insert_seq'].append('0')
            positionSeq += 1
        elif currentData == ">" or currentData == "<":
            positionSeq += 1
            positionPhred += 1
            positionMapq += 1
        elif currentData == "$":
            positionSeq += 1
        else:
            print("Problem with letter: " + currentData)
            print("in this cigar string: " + sequence)
            positionSeq += 1
    return letters


class MpileupHit(object):
    def __init__(self, line):
        self.line = line.rstrip()
        fields = line.rstrip().split("\t")
        self.gene_name = fields[0]
        self.pos = int(fields[1])
        self.ref = fields[2]
        self.depth = int(fields[3])
        self.map_info = fields[4]
        self.phred = fields[5]
        self.mapq = fields[6]

        self.letters = extractCigarSeq(self.pos, self.map_info, self.ref, self.phred, self.mapq)
        self.lettersA = len(self.letters['A'])
        self.lettersC = len(self.letters['C'])
        self.lettersG = len(self.letters['G'])
        self.lettersT = len(self.letters['T'])
        self.lettersN = len(self.letters['N'])
        self.lettersInsert = len(self.letters['Insert_num'])
        self.lettersDel = len(self.letters['Del_num'])
        self.lettersInsertSeq = self.letters['Insert_seq']
        self.lettersDelSeq = self.letters['Del_seq']


class MpileupHits(object):
    def __init__(self, mpileup_hits_list):
        self.mpileup_hits_pd_list = []
        self.mpileup_lettersA = []
        self.mpileup_lettersC = []
        self.mpileup_lettersG = []
        self.mpileup_lettersT = []
        self.mpileup_lettersN = []
        self.mpileup_lettersInsert = []
        self.mpileup_lettersDel = []
        self.mpileup_lettersInsertSeq = []
        self.mpileup_lettersDelSeq = []
        for i in mpileup_hits_list:
            self.mpileup_lettersA.append(MpileupHit(i).lettersA)
            self.mpileup_lettersC.append(MpileupHit(i).lettersC)
            self.mpileup_lettersG.append(MpileupHit(i).lettersG)
            self.mpileup_lettersT.append(MpileupHit(i).lettersT)
            self.mpileup_lettersN.append(MpileupHit(i).lettersN)
            self.mpileup_lettersInsert.append(MpileupHit(i).lettersInsert)
            self.mpileup_lettersDel.append(MpileupHit(i).lettersDel)
            self.mpileup_lettersInsertSeq.append(MpileupHit(i).lettersInsertSeq)
            self.mpileup_lettersDelSeq.append(MpileupHit(i).lettersDelSeq)
            self.mpileup_hits_pd_list.append(i.split("\t"))

        self.mpileup_hits_pd = pd.DataFrame(self.mpileup_hits_pd_list)

        self.mpileup_hits_pd['A'] = self.mpileup_lettersA
        self.mpileup_hits_pd['C'] = self.mpileup_lettersC
        self.mpileup_hits_pd['G'] = self.mpileup_lettersG
        self.mpileup_hits_pd['T'] = self.mpileup_lettersT
        self.mpileup_hits_pd['N'] = self.mpileup_lettersN
        self.mpileup_hits_pd['Insert_num'] = self.mpileup_lettersInsert
        self.mpileup_hits_pd['Del_num'] = self.mpileup_lettersDel
        self.mpileup_hits_pd['Insert_seq'] = self.mpileup_lettersInsertSeq
        self.mpileup_hits_pd['Del_seq'] = self.mpileup_lettersDelSeq
        columns_names = ['Gene_name', 'Pos', 'Ref', 'Depth', 'map_info', 'phred', 'mapq', 'A', 'C', 'G', 'T', 'N',
                         'Insert_num', 'Del_num', 'Insert_seq', 'Del_seq']
        self.mpileup_hits_pd.columns = columns_names
        del self.mpileup_hits_pd['map_info']
        del self.mpileup_hits_pd['phred']
        del self.mpileup_hits_pd['mapq']
        self.pd_arrange = self.mpileup_hits_pd.copy(deep=True)
        data_types_dict = {'Depth': int, 'A': int, 'C': int, 'G': int, 'N': int, 'Insert_num': int, 'Del_num': int}
        self.pd_arrange['Depth'] = self.pd_arrange['A'] + self.pd_arrange['C'] + self.pd_arrange['G'] + \
                                   self.pd_arrange['T']
        self.pd_arrange = self.pd_arrange.astype(data_types_dict)
        self.pd_arrange['Ref_num'] = [self.pd_arrange.loc[i, self.pd_arrange.loc[i, 'Ref']] for i in
                                      range(self.pd_arrange.shape[0])]
        self.pd_arrange['Ref_fre'] = round(self.pd_arrange['Ref_num'] / self.pd_arrange['Depth'] * 100,
                                           2).astype(str) + '%'
        self.pd_arrange['Alt'] = self.pd_arrange[['A', 'C', 'G', 'T']].idxmax(1)
        del self.pd_arrange['Ref_num']
        self.pd_arrange['Genotype'] = self.pd_arrange['Ref'] + '>' + self.pd_arrange['Alt']
        self.pd_arrange.loc[self.pd_arrange['Depth'] == 0, 'Alt'] = 'N'
        self.pd_arrange.loc[self.pd_arrange['Depth'] == 0, 'Genotype'] = 'N'

        self.pd_arrange_SNP = self.pd_arrange.copy(deep=True)
        self.pd_arrange_SNP['SNP'] = ''
        i = 0
        SNP_index_list = []
        for row in self.pd_arrange_SNP.itertuples():
            i += 1
            if row[3] != row[15]:  # Ref != Alt
                if row[4] != 0:    # Depth != 0
                    SNP_index_list.append(i - 1)
                    self.pd_arrange_SNP.loc[i - 1, 'SNP'] = row[3] + str(row[2]) + row[15]

        self.pd_arrange_SNP = self.pd_arrange_SNP.loc[SNP_index_list]
        self.pd_arrange_SNP = self.pd_arrange_SNP.drop(
            ['Depth', 'Pos', 'Ref', 'Alt', 'Genotype', 'A', 'C', 'G', 'T', 'N', 'Insert_num', 'Del_num', 'Insert_seq',
             'Del_seq', 'Ref_fre'], axis=1)

        # 输出SNP位点文件（-s参数）
        self.pd_arrange_SNP.to_csv(output_mpileup_SNP, index=False, sep='\t')

    def write_mpileup(self, sample_output_path, output_path, input_mpileup):
        mutant_strain = extractname(input_mpileup)
        df = self.pd_arrange.copy(deep=True)
        Gene_name_list = list(set(df['Gene_name']))
        grouped = df.groupby('Gene_name')
        for i in Gene_name_list:
            output_mpileup_file_name = sample_output_path + '/' + output_path + '/' + mutant_strain + '_' + i + ".mpileup.xlsx"
            grouped.get_group(i).to_excel(output_mpileup_file_name, index=False)

    def write_fasta_fit(self, sample_output_path, output_path, input_mpileup):
        mutant_strain = extractname(input_mpileup)
        df2 = self.pd_arrange.copy(deep=True)
        Gene_name_list = list(set(df2['Gene_name']))
        grouped2 = df2.groupby('Gene_name')
        fit_dict = {}
        for i in Gene_name_list:
            fit_sequence = ''.join(grouped2.get_group(i)['Alt'].tolist())
            protein = translate_DNA(fit_sequence)
            fit_dict[i] = protein
            output_fitfasta_file_name = sample_output_path + '/' + output_path + '/' + mutant_strain + '_' + i + ".fit.fasta"
            with open(output_fitfasta_file_name, 'w') as out_fasta_fit:
                out_fasta_fit.write('>' + i + '\n')
                out_fasta_fit.write(fit_sequence + '\n')
            out_fasta_fit.close()
        seq_tuple = (fit_dict, fit_sequence)
        return seq_tuple


def translate_DNA(dna):
    gencode = {
        'ATA': 'I', 'ATC': 'I', 'ATT': 'I', 'ATG': 'M',
        'ACA': 'T', 'ACC': 'T', 'ACG': 'T', 'ACT': 'T',
        'AAC': 'N', 'AAT': 'N', 'AAA': 'K', 'AAG': 'K',
        'AGC': 'S', 'AGT': 'S', 'AGA': 'R', 'AGG': 'R',
        'CTA': 'L', 'CTC': 'L', 'CTG': 'L', 'CTT': 'L',
        'CCA': 'P', 'CCC': 'P', 'CCG': 'P', 'CCT': 'P',
        'CAC': 'H', 'CAT': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'CGA': 'R', 'CGC': 'R', 'CGG': 'R', 'CGT': 'R',
        'GTA': 'V', 'GTC': 'V', 'GTG': 'V', 'GTT': 'V',
        'GCA': 'A', 'GCC': 'A', 'GCG': 'A', 'GCT': 'A',
        'GAC': 'D', 'GAT': 'D', 'GAA': 'E', 'GAG': 'E',
        'GGA': 'G', 'GGC': 'G', 'GGG': 'G', 'GGT': 'G',
        'TCA': 'S', 'TCC': 'S', 'TCG': 'S', 'TCT': 'S',
        'TTC': 'F', 'TTT': 'F', 'TTA': 'L', 'TTG': 'L',
        'TAC': 'Y', 'TAT': 'Y', 'TAA': '_', 'TAG': '_',
        'TGC': 'C', 'TGT': 'C', 'TGA': '_', 'TGG': 'W'
    }

    amino_acid_sequence = ""
    for start in range(0, len(dna) - 2, 3):
        stop = start + 3
        codon = dna[start:stop]
        aa = gencode.get(codon.upper(), 'X')
        amino_acid_sequence = amino_acid_sequence + aa
    return amino_acid_sequence


def protein_mut(protein1, protein2):
    mut = []
    for i in range(len(protein1)):
        if protein2[i] != "X":
            if protein1[i] != protein2[i]:
                mut.append(protein1[i] + str(i + 1) + protein2[i])
    return mut


def protein_mut_dict(protein_dict1, protein_dict2):
    mut_dict = {}
    for gene_name, protein in protein_dict2.items():
        if gene_name in protein_dict1.keys():
            mut_dict['SNP_AA_mut'] = protein_mut(protein_dict1[gene_name], protein)
    return mut_dict


def getMutatedSNPCode(ref_fa_dict, fit_fa_seq):
    gencode = {
        'ATA': 'I', 'ATC': 'I', 'ATT': 'I', 'ATG': 'M',
        'ACA': 'T', 'ACC': 'T', 'ACG': 'T', 'ACT': 'T',
        'AAC': 'N', 'AAT': 'N', 'AAA': 'K', 'AAG': 'K',
        'AGC': 'S', 'AGT': 'S', 'AGA': 'R', 'AGG': 'R',
        'CTA': 'L', 'CTC': 'L', 'CTG': 'L', 'CTT': 'L',
        'CCA': 'P', 'CCC': 'P', 'CCG': 'P', 'CCT': 'P',
        'CAC': 'H', 'CAT': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'CGA': 'R', 'CGC': 'R', 'CGG': 'R', 'CGT': 'R',
        'GTA': 'V', 'GTC': 'V', 'GTG': 'V', 'GTT': 'V',
        'GCA': 'A', 'GCC': 'A', 'GCG': 'A', 'GCT': 'A',
        'GAC': 'D', 'GAT': 'D', 'GAA': 'E', 'GAG': 'E',
        'GGA': 'G', 'GGC': 'G', 'GGG': 'G', 'GGT': 'G',
        'TCA': 'S', 'TCC': 'S', 'TCG': 'S', 'TCT': 'S',
        'TTC': 'F', 'TTT': 'F', 'TTA': 'L', 'TTG': 'L',
        'TAC': 'Y', 'TAT': 'Y', 'TAA': '_', 'TAG': '_',
        'TGC': 'C', 'TGT': 'C', 'TGA': '_', 'TGG': 'W'
    }
    mut_code_dict = {}
    mut_code_list = []
    fit_codon = []
    ref_codon = []
    for gene_name in ref_fa_dict:
        for start in range(0, len(ref_fa_dict[gene_name]) - 2, 3):
            stop = start + 3
            ref_codon.append(ref_fa_dict[gene_name][start:stop])
        for start in range(0, len(fit_fa_seq) - 2, 3):
            stop = start + 3
            fit_codon.append(fit_fa_seq[start:stop])
    for i in range(len(ref_codon)):
        if fit_codon[i] in gencode:
            if fit_codon[i] != ref_codon[i]:
                mut_code_list.append(ref_codon[i] + str(i + 1) + fit_codon[i])
    mut_code_dict['SNP_DNA_mut'] = mut_code_list
    return mut_code_dict


def write_protein_mut_results(DNA_mut_info, protein_mut_info, nucleotide_mut_list_by_codon,
                              input_mpileup, sample_output_path, output_path):
    """
    输出突变结果，四列：样本名、核苷酸突变、DNA密码子突变、氨基酸突变
    氨基酸突变只包含导致氨基酸变化的突变（同义突变不占位），三列长度可能不一致。
    """
    mutant_strain = extractname(input_mpileup)

    dna_mut_list = DNA_mut_info.get('SNP_DNA_mut', [])
    aa_mut_list = protein_mut_info.get('SNP_AA_mut', [])

    # 如果没有任何DNA突变，直接输出空行（四列）
    if not dna_mut_list:
        out_file_txt = os.path.join(sample_output_path, output_path, f'{mutant_strain}_SNP_results.txt')
        with open(out_file_txt, 'w') as f:
            f.write(f"{mutant_strain}\t\t\t\n")
        return

    # 构建密码子序号到氨基酸突变的映射
    aa_by_codon = {}
    for aa_mut in aa_mut_list:
        match = re.search(r'(\d+)', aa_mut)
        if match:
            idx = int(match.group(1))
            aa_by_codon[idx] = aa_mut

    # 构建每个DNA突变对应的信息列表： (密码子序号, dna_mut, aa_mut, nuc_mut_str)
    entries = []
    for dna_mut in dna_mut_list:
        match = re.search(r'(\d+)', dna_mut)
        if match:
            idx = int(match.group(1))
        else:
            idx = None
        aa_mut = aa_by_codon.get(idx, '')
        nuc_muts = nucleotide_mut_list_by_codon.get(idx, [])
        # 按碱基位置排序（位置从字符串中提取）
        nuc_muts_sorted = sorted(nuc_muts, key=lambda x: int(re.search(r'\d+', x).group()))
        nuc_mut_str = ','.join(nuc_muts_sorted)
        entries.append((idx, dna_mut, aa_mut, nuc_mut_str))

    # 按密码子序号排序
    entries.sort(key=lambda x: x[0] if x[0] is not None else float('inf'))

    # 提取排序后的列表
    sorted_dna_mut = [e[1] for e in entries]
    # 只收集非空的氨基酸突变（同义突变不保留）
    sorted_aa_mut = [e[2] for e in entries if e[2] != '']
    nuc_mut_strings = [e[3] for e in entries]

    # 写入输出文件（四列）
    out_file_txt = os.path.join(sample_output_path, output_path, f'{mutant_strain}_SNP_results.txt')
    with open(out_file_txt, 'w') as f:
        nuc_str = ','.join(nuc_mut_strings)
        dna_str = ','.join(sorted_dna_mut)
        aa_str = ','.join(sorted_aa_mut)
        f.write(f"{mutant_strain}\t{nuc_str}\t{dna_str}\t{aa_str}\n")


def run_InDel_module(input_mpileup, input_fasta, output_mpileup_SNP, sample_output_path):
    # 读取mpileup文件
    with open(input_mpileup, 'r') as f:
        mpileup_hits_list = f.read().rstrip().split("\n")
    mpileup_hits = MpileupHits(mpileup_hits_list)

    # 读取参考fasta
    ref_fa = ReferenceFasta(input_fasta)

    # 生成拟合序列
    seq_tuple = mpileup_hits.write_fasta_fit(sample_output_path, '/001_SNP/Fit_fasta', input_mpileup)
    protein_dict1 = ref_fa.protein_dict
    protein_dict2 = seq_tuple[0]
    ref_fa_dict = ref_fa.ref_fa_dict
    fit_fa_seq = seq_tuple[1]

    # 获取DNA和氨基酸突变列表
    protein_mut_info = protein_mut_dict(protein_dict1, protein_dict2)
    DNA_mut_info = getMutatedSNPCode(ref_fa_dict, fit_fa_seq)

    # 构建每个密码子序号到其内所有核苷酸突变的映射
    # 获取所有 SNP 位点的信息（使用 pd_arrange 和 SNP 索引）
    snp_indices = mpileup_hits.pd_arrange_SNP.index  # pd_arrange_SNP 的索引是原始 pd_arrange 中 SNP 行的索引
    if len(snp_indices) > 0:
        snp_df = mpileup_hits.pd_arrange.loc[snp_indices].copy()
        # 添加 SNP 列，从 pd_arrange_SNP 中获取
        snp_df['SNP'] = mpileup_hits.pd_arrange_SNP['SNP'].values
    else:
        snp_df = pd.DataFrame(columns=['Gene_name', 'Pos', 'Ref', 'Alt', 'SNP'])

    if not snp_df.empty:
        # 确保 Pos 列为整数
        snp_df['Pos'] = snp_df['Pos'].astype(int)
        # 计算每个 SNP 位点所属的密码子序号（假设序列从1开始，密码子从1开始）
        snp_df['CodonIndex'] = (snp_df['Pos'] - 1) // 3 + 1
        # 分组，将每个密码子内的所有 SNP 突变收集起来
        nucleotide_mut_by_codon = {}
        for _, row in snp_df.iterrows():
            codon = row['CodonIndex']
            snp_str = row['SNP']  # 格式如 G123A
            if codon not in nucleotide_mut_by_codon:
                nucleotide_mut_by_codon[codon] = []
            nucleotide_mut_by_codon[codon].append(snp_str)
        nucleotide_mut_list_by_codon = nucleotide_mut_by_codon
    else:
        nucleotide_mut_list_by_codon = {}

    # 写入结果（四列）
    write_protein_mut_results(DNA_mut_info, protein_mut_info, nucleotide_mut_list_by_codon,
                              input_mpileup, sample_output_path, '001_SNP')


if __name__ == '__main__':
    args = myParser()
    input_mpileup = args.input_mpileup
    input_fasta = args.input_fasta
    output_mpileup_SNP = args.output_mpileup_SNP
    sample_output_path = args.output_sample_path
    run_InDel_module(input_mpileup, input_fasta, output_mpileup_SNP, sample_output_path)
