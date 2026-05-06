'''
##从blastn -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send qseq sseq evalue bitscore"中提取基因组序列，
##参数blastn结果一定是由-outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send qseq sseq evalue bitscore"出来的
#Fasta2Fastq2Split
@v2.3 换成pandas读入blast结果；hits_num > 1 时，如果blast出的长度近似等于ref的长度直接提取
'''
import numpy as np
import pandas as pd
import os
import argparse

def myParser():
    parser = argparse.ArgumentParser(description='\n 从blastn -outfmt 7 结果文件中根据sstart和send提取基因组序列')
    parser.add_argument('-i', '--input_blast_results', help = '输入blast结果文件')
    parser.add_argument('-f', '--input_fasta_file', help = '输入fasta文件')
    parser.add_argument('-o', '--output_result_path', help = '结果输出路径')
    args = parser.parse_args()
    return args

def GetSeq(input_blast_results,input_fasta_file,output_result_path):
    dirname,filename = os.path.split(input_blast_results)
    name_split = filename.split('.')
    gene_name = name_split[0]
    mutStrain_name = name_split[2]
    output_file_name = output_result_path+'/'+gene_name+'.'+mutStrain_name+'.bed'
    output_file = open(output_file_name, 'w')
    genome_dict = {}
    suject_loc_pos = {}
    suject_loc_neg = {}
    input_blast_pd = pd.read_csv(input_blast_results, sep = '\t', header = None)
    chromosome_len = input_blast_pd[5].max()
    if len(input_blast_pd) == 1:
        sseqid = str(input_blast_pd.iloc[0, 1])
        sstart = int(input_blast_pd.iloc[0, 8])
        send = int(input_blast_pd.iloc[0, 9])
        if sstart < send:
            print(sseqid+'\t'+str(sstart-1)+'\t'+str(send)+'\t'+gene_name+'|'+mutStrain_name+'\t'+'.'+'\t'+'+')
            print(sseqid+'\t'+str(sstart-1)+'\t'+str(send)+'\t'+gene_name+'|'+mutStrain_name+'\t'+'.'+'\t'+'+', file=output_file)
        else:
            print(sseqid+'\t'+str(send-1)+'\t'+str(sstart)+'\t'+gene_name+'|'+mutStrain_name+'\t'+'.'+'\t'+'-')
            print(sseqid+'\t'+str(send-1)+'\t'+str(sstart)+'\t'+gene_name+'|'+mutStrain_name+'\t'+'.'+'\t'+'-', file=output_file) 
    else:
        gene_len = int(input_blast_pd.iloc[0, 4])
        end_start = abs(int(input_blast_pd.iloc[0, 9]) - int(input_blast_pd.iloc[0, 8])) 
        if abs(end_start - gene_len) < 50:
            sseqid = str(input_blast_pd.iloc[0, 1])
            sstart = int(input_blast_pd.iloc[0, 8])
            send = int(input_blast_pd.iloc[0, 9])
            if sstart < send:
                print(sseqid+'\t'+str(sstart-1)+'\t'+str(send)+'\t'+gene_name+'|'+mutStrain_name+'\t'+'.'+'\t'+'+')
                print(sseqid+'\t'+str(sstart-1)+'\t'+str(send)+'\t'+gene_name+'|'+mutStrain_name+'\t'+'.'+'\t'+'+', file=output_file)
            else:
                print(sseqid+'\t'+str(send-1)+'\t'+str(sstart)+'\t'+gene_name+'|'+mutStrain_name+'\t'+'.'+'\t'+'-')
                print(sseqid+'\t'+str(send-1)+'\t'+str(sstart)+'\t'+gene_name+'|'+mutStrain_name+'\t'+'.'+'\t'+'-', file=output_file)
        else:
            Gene_name_list = list(set(input_blast_pd[1]))
            grouped2 = input_blast_pd.groupby(1)
            for i in Gene_name_list:
                single_tig_pd = grouped2.get_group(i)
                single_tig_pd = single_tig_pd.reset_index(drop=True)
                if int(single_tig_pd.iloc[0, 5]) == chromosome_len:
                    for row in single_tig_pd.itertuples(index=False):
                        qseqid = row[0]
                        sseqid = row[1]
                        qstart = int(row[6])
                        qend = int(row[7])
                        sstart = int(row[8])
                        send = int(row[9])
                        if sstart < send:
                            suject_loc_pos[sstart] = send
                        else:
                            suject_loc_neg[sstart] = send
    if bool(suject_loc_pos) == True and bool(suject_loc_neg) == False:
        sstart = min(suject_loc_pos.keys())
        send = max(suject_loc_pos.values())
        print(sseqid+'\t'+str(sstart-1)+'\t'+str(send)+'\t'+gene_name+'|'+mutStrain_name+'\t'+'.'+'\t'+'+')
        print(sseqid+'\t'+str(sstart-1)+'\t'+str(send)+'\t'+gene_name+'|'+mutStrain_name+'\t'+'.'+'\t'+'+', file = output_file)

    if bool(suject_loc_neg) == True and bool(suject_loc_pos) == False:
        sstart = max(suject_loc_neg.keys())
        send = min(suject_loc_neg.values())
        print(sseqid+'\t'+str(send-1)+'\t'+str(sstart)+'\t'+gene_name+'|'+mutStrain_name+'\t'+'.'+'\t'+'-')
        print(sseqid+'\t'+str(send-1)+'\t'+str(sstart)+'\t'+gene_name+'|'+mutStrain_name+'\t'+'.'+'\t'+'-',file = output_file)

    if bool(suject_loc_neg) == True and bool(suject_loc_pos) == True:
        print('正义链和反义链均有匹配')

    output_file.close()

if __name__ == '__main__':
    args = myParser()
    input_blast_results = args.input_blast_results
    input_fasta_file = args.input_fasta_file
    output_result_path = args.output_result_path
    GetSeq(input_blast_results,input_fasta_file,output_result_path)


