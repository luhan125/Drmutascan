import os
import argparse
from Bio import SeqIO
import tempfile
import shutil

def myParser():
    parser = argparse.ArgumentParser(description='将fasta文件中的小写碱基转为大写，保持原文件名和多序列结构')
    parser.add_argument('-i', '--input_file_path', help='输入目录路径')
    return parser.parse_args()

def convert_to_uppercase(input_path):
    # 获取目录下所有fasta文件
    file_list = [f for f in os.listdir(input_path) if f.endswith(('.fasta', '.fa', '.fna'))]
    
    for filename in file_list:
        filepath = os.path.join(input_path, filename)
        
        # 读取所有序列记录，转换为大写
        records = []
        with open(filepath, 'r') as handle:
            for record in SeqIO.parse(handle, 'fasta'):
                record.seq = record.seq.upper()   # 直接修改序列为大写
                records.append(record)
        
        if not records:
            print(f"警告：{filename} 中没有有效序列，跳过")
            continue
        
        # 使用临时文件写入，避免写入过程中出错导致数据丢失
        with tempfile.NamedTemporaryFile(mode='w', dir=input_path, delete=False) as tmp_file:
            SeqIO.write(records, tmp_file, 'fasta')
            tmp_path = tmp_file.name
        
        # 用临时文件替换原文件
        shutil.move(tmp_path, filepath)
        print(f"已处理并覆盖：{filename} (共 {len(records)} 条序列，已转为大写)")

if __name__ == '__main__':
    args = myParser()
    convert_to_uppercase(args.input_file_path)
