# DRMutaScan v1.2.1 container image
# Build:  docker build -t drmutascan:1.2.1 .
# Run:    docker run --rm -v /path/genomes:/data/genomes -v /path/genes:/data/genes -v /path/out:/data/out \
#                 drmutascan:1.2.1 /data/genomes /data/genes /data/out
FROM continuumio/miniconda3:latest

LABEL maintainer="Han Lu <lwjsky1314@126.com>"
LABEL version="1.2.1"
LABEL description="DRMutaScan: drug resistance mutation scanner for assembled pathogen genomes"

# 直接安装运行依赖，不依赖 bioconda 上的 drmutascan 包（源码构建，仓库为唯一事实来源）
RUN conda install -y -c bioconda -c conda-forge -c defaults \
        blast samtools>=1.13 bedtools last openjdk biopython pandas numpy \
    && conda clean -afy

# 将源码脚本复制到 bin（与 conda recipe 的安装布局一致）
COPY scripts/ /opt/conda/bin/
RUN chmod +x /opt/conda/bin/*.sh /opt/conda/bin/DRMutaScan \
    && DRMutaScan -h > /dev/null

ENTRYPOINT ["DRMutaScan"]
CMD ["-h"]
