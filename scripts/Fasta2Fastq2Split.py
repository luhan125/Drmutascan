#Fasta2Fastq2Split
import numpy as np
import pandas as pd
import argparse
import os
def myParser():
    parser = argparse.ArgumentParser(description='\n 将输入的多个基因组的fasta文件转化为fastq文件，并拆分成一个基因组一个fastq文件')
    parser.add_argument('-i', '--input_fasta', help = '输入fasta文件')
    parser.add_argument('-o', '--output_result_path', help = '结果输出路径')
    args = parser.parse_args()
    return args

def Fasta2Fastq(input_fasta_name, fastq_output_name):
    input_fasta = open(input_fasta_name, 'r')
    fastq_output = open(fastq_output_name, 'w')
    asc = [chr(i) for i in range(33,74)]
    i = 0
    for line in input_fasta:
        i += 1
        if i%2 == 1:
            name = line[:-1].split('::')[0]
            name1 = name[1:].split('|')[1]
            outf_name = name1+'.fasta'
            fasta_output = open(output_result_path + '/' + outf_name , 'w')
            print(name, file = fasta_output)
            print('@'+name[1:], file = fastq_output)
        else:
            print(line[:-1], file = fasta_output)
            print(line+'+', file = fastq_output)
            num = len(line[:-1])
            fastq_line4 = ''.join(str(i) for i in np.random.choice(asc,num))
            print(fastq_line4 , file = fastq_output)
            fasta_output.close()
    input_fasta.close()
    fastq_output.close()

def SplitFastq(fastq_input, output_result_path):
    i = 0
    for line in fastq_input:
        i += 1
        if i%4 == 1:
            fastq_line1 = line.rstrip('\n')
            name = line[:-1].split('|')[1]
            outf_name = name+'.fastq'
            outf = open(output_result_path + '/' + outf_name , 'w')
            print(fastq_line1, file = outf)
        if i%4 == 2:
            print(line+'+', file = outf)
        if i%4 == 0:
            print(line[:-1], file = outf)

            outf.close()


    
if __name__ == '__main__':
    args = myParser()
    input_fasta_name = args.input_fasta
    output_result_path = args.output_result_path
    fastq_output_name = output_result_path + '/' + 'PA_22_mutation.fastq'
    Fasta2Fastq(input_fasta_name, fastq_output_name)
    fastq_input = open(fastq_output_name, 'r')
    SplitFastq(fastq_input, output_result_path)
    fastq_input.close()
    os.remove(fastq_output_name)





