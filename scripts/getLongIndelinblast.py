##getMutantInforInblast
import numpy as np
import pandas as pd
import os
import argparse
from re import match
def myParser():
    parser = argparse.ArgumentParser(description='\n 从blast -outfmt 7 结果中提取基因组突变信息长的Indel。参考基因序列为blastn -query，突变菌株为blastn -db')
    parser.add_argument('-i', '--input_blast_results', help = '输入blast结果文件')
    parser.add_argument('-w', '--input_wilt_fasta', help = '输入野生型菌株基因序列fasta文件')
    parser.add_argument('-m', '--input_mutation_fasta', help = '输入突变型型菌株基因序列fasta文件')
    parser.add_argument('-o', '--output_result_path', help = '结果输出路径')
    args = parser.parse_args()
    return args

def fastaToDict(input_wilt_fasta,input_mutation_fasta):
    wilt_dict = {}
    mutation_dict = {}
    wilt_file = open(input_wilt_fasta, 'r')
    for line in wilt_file:
        if line.startswith('>'):
            wilt_name1 = line[:-1].lstrip('>')
            wilt_name = wilt_name1.split()[0]
            seq = ''
            wilt_dict[wilt_name] = seq
        else:
            seq = seq + line[:-1]
            wilt_dict[wilt_name] = seq
    mutation_file = open(input_mutation_fasta,'r')
    for line in mutation_file:
        if line.startswith('>'):
            mutation_name = line[:-1].lstrip('>')
            seq = ''
            mutation_dict[mutation_name] = seq
        else:
            seq = seq + line[:-1]
            mutation_dict[mutation_name] = seq
    return((wilt_dict,mutation_dict))
    wilt_file.close()
    mutation_file.close()

def getlongIndel(input_blast_results,input_wilt_fasta,input_mutation_fasta,output_result_path):
    fasta_dict = fastaToDict(input_wilt_fasta,input_mutation_fasta)
    input_blast = open(input_blast_results,'r')
    loc_pos = {}
    loc_neg = {}
    insert_list = []
    del_list = []
    insert_dict = {}
    del_dict = {} 
    i = 0
    for line in input_blast:
        if line[0] != '#':
            line = line.rstrip('\n').split('\t')
            qseqid = line[0]
            sseqid = line[1]
            mutant_strain = line[1].split('|')[1]
            qstart = int(line[6])
            qend = int(line[7])
            sstart = int(line[8])
            send = int(line[9])
            if sstart < send:
                loc_pos[qstart] = (qend,sstart,send)
            else:
                print('输入突变菌株序列为全基因组，应从全基因组中提取所研究的基因序列，并且比对到反义链上的应进行反向逆转')
    loc_pos_sorted = sorted(loc_pos.items(),key=lambda x:x[0])
    if bool(loc_pos) == True and bool(loc_neg) == False:
        for i in range(0,len(loc_pos_sorted)):
            if loc_pos_sorted[1][0] <= loc_pos_sorted[0][1][0] + 1: #大片段插入
                if i < len(loc_pos_sorted) - 1: #为了防止取序列时，因其是i+1，导致索引超出
                    loc = loc_pos_sorted[i][1][0]
                    seq_start = loc_pos_sorted[i][1][2]
                    repet_region_length = loc_pos_sorted[i][1][0] - loc_pos_sorted[i+1][0] + 1#参考基因组缺失的两端刚好有两个序列相同区域，而在突变序列缺失的后面（或者前面）也有一个同样的区域，所以突变序列该区域会比对两次，因此位置出现交叉。
                    seq_end = loc_pos_sorted[i+1][1][1] + repet_region_length
                    insert_list.append(str(loc)+fasta_dict[1][sseqid][seq_start:seq_end-1])
            if loc_pos_sorted[1][0] > loc_pos_sorted[0][1][0] + 1:  #大片段缺失
                if i < len(loc_pos_sorted) - 1:
                    loc = loc_pos_sorted[i][1][0]
                    seq_start = loc_pos_sorted[i][1][0]
                    seq_end = loc_pos_sorted[i+1][0]
                    repet_region = fasta_dict[1][sseqid][(loc_pos_sorted[i+1][1][1]-1):(loc_pos_sorted[i][1][2])]#参考基因组缺失的两端刚好有两个序列相同区域，而在突变序列缺失的后面（或者前面）也有一个同样的区域，所以突变序列该区域会比对两次，因此位置出现交叉。
                    del_list.append(str(loc)+fasta_dict[0][qseqid][seq_start:seq_end-1]+repet_region)

    insert_dict[mutant_strain] = ','.join(insert_list)
    del_dict[mutant_strain] = ','.join(del_list)

    write_indel_results(mutant_strain,insert_dict,del_dict,output_result_path,'003_indel')
def getlongIndel_2(input_blast_results,input_wilt_fasta,input_mutation_fasta,output_result_path):
    fasta_dict = fastaToDict(input_wilt_fasta,input_mutation_fasta)
    input_blast = open(input_blast_results,'r')
    loc_pos = {}
    loc_neg = {}
    insert_list = []
    del_list = []
    insert_dict = {}
    del_dict = {}
    i = 0
    for line in input_blast:
        if line[0] != '#':
            line = line.rstrip('\n').split('\t')
            qseqid = line[0]
            sseqid = line[1]
            mutant_strain = line[1].split('|')[1]
            qlen = int(line[4])
            slen = int(line[5])
            qstart = int(line[6])
            qend = int(line[7])
            sstart = int(line[8])
            send = int(line[9])
            if qend < qlen:
                del_list.append(str(qend)+fasta_dict[0][qseqid][qend:])
    insert_dict[mutant_strain] = ','.join(insert_list)
    del_dict[mutant_strain] = ','.join(del_list)

    write_indel_results(mutant_strain,insert_dict,del_dict,output_result_path,'003_indel')

def write_indel_results(mutant_strain,insert_dict,del_dict,output_result_path,output_path):
    insert_dict_pd = pd.DataFrame(insert_dict,index= [mutant_strain])
    del_dict_pd = pd.DataFrame(del_dict,index= [mutant_strain])
    out_file_insert_txt = output_result_path +'/'+output_path  +'/'+ mutant_strain +'_insert_results' + '.txt'
    out_file_del_txt = output_result_path +'/'+output_path  +'/'+ mutant_strain +'_del_results' + '.txt'
    insert_dict_pd.to_csv(out_file_insert_txt, index=True,header=None, sep='\t')
    del_dict_pd.to_csv(out_file_del_txt, index=True,header=None, sep='\t')


if __name__ == '__main__':
    args = myParser()
    input_blast_results = args.input_blast_results
    input_wilt_fasta = args.input_wilt_fasta
    input_mutation_fasta = args.input_mutation_fasta
    output_result_path = args.output_result_path
    count = len(open(input_blast_results,'r').readlines())
    if count > 7:
        getlongIndel(input_blast_results,input_wilt_fasta,input_mutation_fasta,output_result_path)
    if count == 7 :
        getlongIndel_2(input_blast_results,input_wilt_fasta,input_mutation_fasta,output_result_path)

