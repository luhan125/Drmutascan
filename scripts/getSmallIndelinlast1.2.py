"""
@author = 'Lu Han'
@date = '2022/09/21'
功能：三代靶向耐药流程--SGA_001模块
description：PA-4基因衍生，生成点突变和indel结果，并分类
            强突变（strong mutation，SM）：提前终止密码子+Indel
            弱突变（weak mutation，WM）：除了提前终止密码子其它点突变
            野生型（wild， W）：无点突变或者提前终止密码子
            低深度（low depth，LD）：深度<10
"""

import argparse
import re
from re import split
from re import match
import os
import sys
import numpy as np
import pandas as pd
import subprocess as sp
from collections import Counter

from Bio import SeqIO

def myParser():
    parser = argparse.ArgumentParser(description = 'SNP module')
    parser.add_argument('-f', '--input_fasta', help = '输入参考菌株基因的基因组fasta文件')
    parser.add_argument('-m', '--input_mpileup', help = '输入mpileup文件')
    parser.add_argument('-o', '--output_sample_path', help = "输出文件路径")
    args = parser.parse_args()
    return args

class ReferenceFasta(object):
    def __init__(self,reference_fasta_file):
    
        with open(reference_fasta_file,"r") as ref_fa:
            self.ref_fa_dict = {}
            for line in ref_fa:
                line= line.strip() #strip()方法移除字符串头尾指定的字符（默认为空格或换行符）,不会删除中间部分字符
                if line == '':
                    continue
                if line.startswith('>'):
                    read_name = line.lstrip('>')
                    read_name_dict = re.sub('\..*', '', read_name)
                    '''把>标签行整理成bed文件中read标签的格式(比如fasta文件中>标签行：'gi|41406098|ref|NC_002944.2| Mycobacterium avium subsp. paratuberculosis K-10, complete sequence'（ncbi标准格式）；bed文件中第一列read标签：如NC_002944.2（只需其中一部分）)，运用自己构建的正则表达提取。例句只提取第一个空格前的'''
                    self.ref_fa_dict[read_name] = ''
                else:
                    self.ref_fa_dict[read_name] += line
                    
        self.ref_fa_names = pd.DataFrame(list(self.ref_fa_dict.keys()), columns=["Gene_names"], dtype=object)
        
        ref_fa_names = self.ref_fa_names.copy(deep = True)
        ref_fa_names.loc[ref_fa_names.shape[0]] = 'Total'
        ref_fa_names.loc[ref_fa_names.shape[0]] = 'Total-phage'
        ref_fa_names['Depth'] = int(0)
        ref_fa_names['Ave_Length'] = ''
        ref_fa_names['Ave_Score'] = ''
        ref_fa_names['Ave_Identity'] = ''
        self.ref_fa_count_initialization = ref_fa_names
        
        ref_fa_names_SNP = self.ref_fa_names.copy(deep = True)
        ref_fa_names_SNP['Depth'] = int(0)
        self.ref_fa_count_initialization_SNP = ref_fa_names_SNP
        
        self.protein_dict = {}
        for k,v in self.ref_fa_dict.items():
            self.protein_dict[k] = translate_DNA(v)
            
    def count_result_depth_SNP(self,filter_result_count_pd):
        result_depth_count_SNP = self.ref_fa_count_initialization_SNP.copy(deep=True)
        for i in filter_result_count_pd['Gene_names'].to_list():
            result_depth_count_SNP.loc[result_depth_count_SNP['Gene_names'] == i, 'Depth'] = filter_result_count_pd.loc[i, 'Depth']
        return result_depth_count_SNP

def extractname(input_mpileup):
    dirname, filename = os.path.split(input_mpileup)
    mutant_strain = filename.split('.')[0]
    return(mutant_strain)

def extractCigarSeq(sequence, ref, phred, mapq):
    letters = dict([('A', list()), ('C', list()), ('G', list()), ('T', list()), ('N', list()), ('Insert_seq', list()), ('Del_seq', list()),('Insert_num', list()),('Del_num', list())])
    lettersKeys = letters.keys()
    sequence = sequence.upper() #转换成大写，比对到正向链上大写，比对到互补链上用小写
    
    asciiOffset = 33 #质量都是Phred3的值
    positionSeq = 0
    positionPhred = 0
    positionMapq = 0
    while(positionSeq < len(sequence)):
        currentData = sequence[positionSeq]
        if currentData == "," or currentData == ".": #比对匹配的情况
            positionSeq += 1
            if positionSeq == 1:
                phredVal = ord(phred[positionPhred]) - asciiOffset
                mapqVal  = ord(mapq[positionMapq]) - asciiOffset
                letters[ref].append((phredVal, mapqVal))
                letters['Del_seq'].append('0')
                letters['Insert_seq'].append('0')

        elif currentData in lettersKeys: #单位点不匹配的情况
            positionSeq += 1
            if positionSeq == 1:
                phredVal = ord(phred[positionPhred]) - asciiOffset
                mapqVal  = ord(mapq[positionMapq]) - asciiOffset
                letters[currentData].append((phredVal, mapqVal))
                letters['Del_seq'].append('0')
                letters['Insert_seq'].append('0')

        elif currentData == "+": #存在插入缺失的情况
            res = match(r"[+](\d+)([ATGCN]+)",sequence[positionSeq:len(sequence)])
            insertLength = res.groups()[0]
            insertSeq = res.groups()[1][0: int(insertLength)]
            positionSeq = positionSeq + 1 + len(insertLength) + int(insertLength)
            if positionSeq == 1 + 1 + len(insertLength) + int(insertLength):
                letters['Insert_seq'][-1] = insertSeq
                letters['Insert_num'].append((-1, -1))

        elif currentData == "-":
            res = match(r"[-](\d+)([ATGCN]+)",sequence[positionSeq:len(sequence)])
            delLength = res.groups()[0]
            delSeq = res.groups()[1][0 : int(delLength)]
            positionSeq = positionSeq + 1 + len(delLength) + int(delLength)
            if positionSeq == 1 + 1 + len(delLength) + int(delLength):
                letters['Del_seq'][-1] = delSeq
                letters['Del_num'].append((-1, -1))

        elif currentData == ">" or currentData == "<":
            positionSeq += 1
#            positionPhred += 1
#            positionMapq += 1

        elif currentData == "$": #$代表一个read的结束，该符号修饰的是其前面的碱基。
            positionSeq += 1

        elif currentData == "*":
            positionSeq += 1
            if positionSeq == 1:
                letters['Del_seq'].append('*')
                letters['Insert_seq'].append('0')

#       elif currentData == "^": # "^"代表匹配的碱基是一个read的开始；’^'后面紧跟的ascii码减去33代表比对质量；这两个符号修饰的是后面的碱基，其后紧跟的碱基(.,ATCGatcgNn)代表该read的第一个碱基。
#            positionSeq += 2
        elif currentData == "^":
            positionSeq += 2
            if sequence[positionSeq] == "," or sequence[positionSeq] == ".":
                if positionSeq == 2:
                    phredVal = ord(phred[positionPhred]) - asciiOffset
                    mapqVal  = ord(mapq[positionMapq]) - asciiOffset
                    letters[ref].append((phredVal, mapqVal))
                    letters['Del_seq'].append('0')
                    letters['Insert_seq'].append('0')
            if sequence[positionSeq] in lettersKeys:
                if positionSeq == 2:
                    phredVal = ord(phred[positionPhred]) - asciiOffset
                    mapqVal  = ord(mapq[positionMapq]) - asciiOffset
                    letters[sequence[positionSeq]].append((phredVal, mapqVal))
                    letters['Del_seq'].append('0')
                    letters['Insert_seq'].append('0')
                    positionPhred += 1
                    positionMapq += 1

        else:
            print("Problem with letter: " + currentData)
            print("in this cigar string: " + sequence)
            sys.exit(2)

    return(letters)

class MpileupHit(object):
    def __init__(self,line):
        self.line = line.rstrip()
        fields = line.rstrip().split("\t")
        self.gene_name = fields[0]
        self.pos = int(fields[1])
        self.ref = fields[2]
        self.depth = int(fields[3])
        self.map_info = fields[4]
        self.phred = fields[5]
        self.mapq = fields[6]

        self.letters = extractCigarSeq(self.map_info, self.ref, self.phred, self.mapq)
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
        self.mpileup_hits = []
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
            self.mpileup_hits.append(MpileupHit(i))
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

        columns_names = ['Gene_name', 'Pos', 'Ref', 'Depth', 'map_info', 'phred', 'mapq', 'A', 'C', 'G', 'T', 'N', 'Insert_num','Del_num','Insert_seq', 'Del_seq']
        self.mpileup_hits_pd.columns = columns_names
        del self.mpileup_hits_pd['map_info']
        del self.mpileup_hits_pd['phred']
        del self.mpileup_hits_pd['mapq']

        self.pd_arrange = self.mpileup_hits_pd.copy(deep = True)
        data_types_dict = {'Pos': int,'Depth': int, 'A': int, 'C': int, 'G': int, 'G': int, 'N': int, 'Insert_num': int, 'Del_num': int} #转换数据格式
        self.pd_arrange = self.pd_arrange.astype(data_types_dict)
        self.pd_arrange['Ref_num'] = [self.pd_arrange.loc[i,self.pd_arrange.loc[i,'Ref']] for i in range(self.pd_arrange.shape[0])]
        self.pd_arrange['Ref_fre'] = round(self.pd_arrange['Ref_num'] / self.pd_arrange['Depth']*100,2).astype(str)+'%'
        self.pd_arrange['Alt'] = self.pd_arrange[['A','C','G','T']].idxmax(1) #ACGT中数值最大的索引
        del self.pd_arrange['Ref_num']
        self.pd_arrange['Genotype'] = self.pd_arrange['Ref'] + '>' + self.pd_arrange['Alt']
        self.pd_arrange.loc[self.pd_arrange['Depth'] == 0, 'Alt'] = 'N'
        self.pd_arrange.loc[self.pd_arrange['Depth'] == 0, 'Genotype'] = 'N'
        self.insert_dict = {}
        self.del_dict = {}
        flag = True
        i = 0
        for row in self.pd_arrange.itertuples(index=False):
            i += 1
            inset_depth = len(row[11])
            inset_seq = Counter(row[11]).most_common(1)[0][0]
            inset_num = Counter(row[11]).most_common(1)[0][1]
            del_depth = len(row[12])
            del_seq = Counter(row[12]).most_common(1)[0][0]
            del_num = Counter(row[12]).most_common(1)[0][1]
            if row[1] == 1:
                insert_list = []
                del_list = []
            else:
                if inset_num/inset_depth > 0.5:
                    if inset_seq != '0':
                        self.pd_arrange.loc[i-1,'Alt'] = self.pd_arrange.loc[i-1,'Alt'] + inset_seq
                        insert_list.append(str(row[1]+1)+inset_seq)
                if del_num/del_depth > 0.5:
                    if del_seq != '0':
                        if del_seq == '*':
                            if flag == False:
                                if j < del_size:
                                    self.pd_arrange.loc[i-1,'Alt'] = 'N'
                                    j += 1
                                    if j == del_size:
                                        flag = True
                        else:
                            del_list.append(str(row[1]+1)+del_seq)
                            del_size = len(del_seq)
                            flag = False
                            j = 0
            self.insert_dict[row[0]] = insert_list
            self.del_dict[row[0]] = del_list

    def write_mpileup(self, sample_output_path, output_path, input_mpileup):
        mutant_strain = extractname(input_mpileup)
        df = self.pd_arrange.copy(deep = True)
        Gene_name_list = list(set(df['Gene_name']))
        grouped = df.groupby('Gene_name')
        for i in Gene_name_list:
            output_mpileup_file_name = sample_output_path + '/' + output_path + '/' + mutant_strain + "." + i + ".mpileup.xlsx"
            grouped.get_group(i).to_excel(output_mpileup_file_name, index=False)
    def write_fasta_fit(self, sample_output_path, output_path, input_mpileup):
        mutant_strain = extractname(input_mpileup)
        df2 = self.pd_arrange.copy(deep = True)
        Gene_name_list = list(set(df2['Gene_name']))
        grouped2 = df2.groupby('Gene_name')
        protein_dict = {}
        head_tail_del_dict = {}
        STR_seq_dict = {} #为了输出insert序列左右一段序列，目的是区分短串联重复序列 short tandem repeat
        for i in Gene_name_list:
            fit_sequence = ''.join(grouped2.get_group(i)['Alt'].tolist())

            protein = translate_DNA(fit_sequence)
            protein_dict[i] = protein

            head_tail_del_list = []
            head = re.search(r'^[N]+', fit_sequence)
            tail = re.search(r'[N]+$', fit_sequence)
            if head is not None:
                head_len = len(head.group())
                head_tail_del_list.append('head'+'|'+str(head_len))
            else:
                head_tail_del_list.append('head'+'|'+'0')
            if tail is not None:
                tail_len = len(tail.group())
                head_tail_del_list.append('tail'+'|'+str(tail_len))
            else:
                head_tail_del_list.append('tail'+'|'+'0')
            head_tail_del_dict[i] = head_tail_del_list
            STR_seq_list = [] #输出插入序列fit序列的前后一段序列
            if i in self.insert_dict.keys():
                insert_seq = ''
                for l in range(len(self.insert_dict[i])):
                    insert = self.insert_dict[i][l]
                    res = re.match(r'(\d+)([ATGCN]+)', insert)
                    loc = res.groups()[0]
                    seq = res.groups()[1]
                    insert_length = len(insert_seq)
                    loc_on_fitseq = int(loc) + insert_length
                    if int(loc_on_fitseq) > 10:
                        STR_seq = fit_sequence[int(loc_on_fitseq)-10: int(loc_on_fitseq)] + loc + fit_sequence[int(loc_on_fitseq)-1: int(loc_on_fitseq)+20]
                        STR_seq_list.append(STR_seq)
                    else:
                        STR_seq = loc + fit_sequence[int(loc_on_fitseq)-1: int(loc_on_fitseq)+20]
                        STR_seq_list.append(STR_seq)
                    insert_seq = insert_seq + seq
            STR_seq_dict[i] = STR_seq_list

        return((protein_dict, head_tail_del_dict, STR_seq_dict))

def translate_DNA(dna):
    gencode = {
    'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M',
    'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
    'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K',
    'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R',
    'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L',
    'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
    'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q',
    'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
    'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V',
    'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A',
    'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E',
    'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
    'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S',
    'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L',
    'TAC':'Y', 'TAT':'Y', 'TAA':'_', 'TAG':'_',
    'TGC':'C', 'TGT':'C', 'TGA':'_', 'TGG':'W'}
    
    amino_acid_sequence = ""
    for start in range(0,len(dna) - 2, 3):
        stop = start + 3
        codon = dna[start:stop]
        aa = gencode.get(codon.upper(),'X') #当指定键的值不存在时，返回X
        amino_acid_sequence = amino_acid_sequence + aa
    return(amino_acid_sequence)

def protein_mut(protein1, protein2):
    mut = []
    for i in range(len(protein1)):
        if protein2[i] != "X":
            if protein1[i] != protein2[i]:
                mut.append(protein1[i] + str(i+1) + protein2[i])
    return(mut)

def protein_mut_dict(protein_dict1, protein_dict2):
    mut_dict = {}
    for gene_name,protein in protein_dict2.items():
        if gene_name in protein_dict1.keys():
            mut_dict[gene_name] = protein_mut(protein_dict1[gene_name], protein)
    return mut_dict

def indel_infor_results(insert_dict, del_dict, ref_fa_names_pd, head_tail_del_dict, STR_seq_dict, ref_fa_dict, mutant_strain, sample_output_path, output_path):
    indel_infor_pd = ref_fa_names_pd
    indel_infor_pd.index = indel_infor_pd["Gene_names"]
    indel_infor_pd[mutant_strain] = mutant_strain
    indel_infor_pd['short_tandem_repeat_insert'] = ''
    indel_infor_pd['insert_infor'] = ''
    indel_infor_pd['short_tandem_repeat_del'] = ''
    indel_infor_pd['del_infor'] = ''
    for k,v in STR_seq_dict.items():
        indel_infor_pd.loc[k, 'short_tandem_repeat_insert'] = ','.join(v)
    for k,v in insert_dict.items():
        indel_infor_pd.loc[k, 'insert_infor'] = ','.join(v)
    for k,v in del_dict.items():
        indel_infor_pd.loc[k, 'del_infor'] = ','.join(v)

    head_tail_del_infor_dict = {}
    for k,v in head_tail_del_dict.items():
        head_tail_del_infor_list = []
        if v:
            head_tail = ','.join(v)
            head = head_tail.split(',')[0]
            tail = head_tail.split(',')[1]
            head_del_len = head.split('|')[1]
            tail_del_len = tail.split('|')[1]
            if head_del_len != '0':
                if k in ref_fa_dict.keys():
                    head_del_seq = ref_fa_dict[k][0: int(head_del_len)]
                    head_tail_del_infor_list.append('head'+head_del_seq)
                    head_tail_del_infor_dict[k] = head_tail_del_infor_list
            if tail_del_len != '0':
                if k in ref_fa_dict.keys():
                    tail_del_seq = ref_fa_dict[k][-int(tail_del_len):]
                    head_tail_del_infor_list.append('tail'+tail_del_seq)
                    head_tail_del_infor_dict[k] = head_tail_del_infor_list
    for k,v in head_tail_del_infor_dict.items():
        indel_infor_pd.loc[k, 'del_infor'] = indel_infor_pd.loc[k, 'del_infor'] + ',' + ','.join(v)

    STR_del_seq_dict = {} #输出缺失序列对应的ref序列的前后一段序列
    for i in ref_fa_dict.keys():
        STR_del_seq_list = []
        if i in del_dict.keys():
            for l in range(len(del_dict[i])):
                delet = del_dict[i][l]
                res = re.match(r'(\d+)([ATGCN]+)', delet)
                loc_on_refseq = res.groups()[0]
                if int(loc_on_refseq) > 10:
                    STR_del_seq = ref_fa_dict[i][int(loc_on_refseq)-10: int(loc_on_refseq)-1] + loc_on_refseq + ref_fa_dict[i][int(loc_on_refseq)-1: int(loc_on_refseq)+20]
                    STR_del_seq_list.append(STR_del_seq)
                else:
                    STR_del_seq = loc_on_refseq + ref_fa_dict[i][int(loc_on_refseq)-1: int(loc_on_refseq)+20]
                    STR_del_seq_list.append(STR_del_seq)
        STR_del_seq_dict[i] = STR_del_seq_list
    for k,v in STR_del_seq_dict.items():
        indel_infor_pd.loc[k, 'short_tandem_repeat_del'] = ','.join(v)
    del indel_infor_pd["Gene_names"]

    out_file_txt = sample_output_path + '/' + output_path + '/' + mutant_strain + '_Indel_results' + '.txt'
    indel_infor_pd.to_csv(out_file_txt, index= False, header=False, sep='\t')

def SNP_result_pd(protein_mut_info, ref_fa):
    count_df = ref_fa.copy(deep = True)
    count_df.index = count_df['Gene_names']
    count_df['mut_info'] = ''
    for gene_name,protein in protein_mut_info.items():
        count_df.loc[gene_name,'mut_info'] = ','.join(protein_mut_info[gene_name])
    del count_df['Gene_names']
    del count_df['Depth']
    return count_df

def run_SGA_001_module(input_mpileup, input_fasta, sample_output_path):
    mutant_strain = extractname(input_mpileup)
    ref_fa = ReferenceFasta(input_fasta) #ReferenceFasta对象，SNP模块需要ref_fa_names属性
    with open(input_mpileup, 'r') as f:
        mpileup_hits_list = f.read().rstrip().split("\n") #列表，一行为一元素
    mpileup_hits = MpileupHits(mpileup_hits_list) #把mpileup结果解析成MpileupHits对象
#    mpileup_hits.write_mpileup(sample_output_path, '002_indel/Mpileup_count' ,input_mpileup)
    
    protein_dict2 = mpileup_hits.write_fasta_fit(sample_output_path, '002_indel/Fit_fasta',input_mpileup) #返回拟合的核苷酸序列
    protein_dict1 = ref_fa.protein_dict
#    protein_mut_info = protein_mut_dict(protein_dict1, protein_dict2[0]) #氨基酸突变列表
    ref_fa_count_initialization_SNP = ref_fa.ref_fa_count_initialization_SNP
#    SNP_result = SNP_result_pd(protein_mut_info, ref_fa_count_initialization_SNP) #参数protein_mut_info（字典）；ref_fa（ReferenceFasta对象的pd）,结果是pd
#    SNP_result.rename(columns = {'mut_info' : barcode_name}, inplace=True) #把列名Depth改成barcode名字
#    output_result_file = sample_output_path + '/' + barcode_name + '.SGA_001_result.txt'
#    SNP_result.to_csv(output_result_file, index=True, sep='\t')
 
    ref_fa_names_pd = ref_fa.ref_fa_names
    insert_dict = mpileup_hits.insert_dict
    del_dict = mpileup_hits.del_dict
    head_tail_del_dict = protein_dict2[1]
    STR_seq_dict = protein_dict2[2]
    ref_fa_dict = ref_fa.ref_fa_dict
    indel_infor_results(insert_dict, del_dict, ref_fa_names_pd, head_tail_del_dict, STR_seq_dict, ref_fa_dict, mutant_strain, sample_output_path, '002_indel')

#    return SNP_result

if __name__ == '__main__':
    args = myParser()
    input_mpileup = args.input_mpileup
    input_fasta = args.input_fasta
    sample_output_path = args.output_sample_path
    SGA_001_result = run_SGA_001_module(input_mpileup, input_fasta, sample_output_path)
    
