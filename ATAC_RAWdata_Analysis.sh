#!/bin/bash

# ============================================================================
# ATAC-seq分析流程 
# 包含FastQC质控、接头去除、比对、过滤和去重复
# ============================================================================

# ==================== 配置部分 ====================
REFERENCE_DIR="/mnt/d/ATAC/reference"
RAW_DATA_DIR="/mnt/d/ATAC/RAW_Data"
WORK_DIR="/mnt/d/ATAC/analysis_publication"
OUTPUT_DIR="${WORK_DIR}/results"
LOG_DIR="${WORK_DIR}/logs"
QC_DIR="${WORK_DIR}/qc"
BAM_DIR="${WORK_DIR}/bam_files"
TRIMMED_DIR="${WORK_DIR}/trimmed_fastq"

# 创建目录
mkdir -p ${WORK_DIR} ${OUTPUT_DIR} ${LOG_DIR} ${QC_DIR} ${BAM_DIR} ${TRIMMED_DIR}

# 参考基因组
REF_GENOME="${REFERENCE_DIR}/dm6.fa"
REF_INDEX="${REFERENCE_DIR}/dm6"
CHR_SIZE="${REFERENCE_DIR}/dm6.chrom.sizes"

# 接头序列（ATAC-seq常用）
ADAPTER_R1="CTGTCTCTTATACACATCT"
ADAPTER_R2="CTGTCTCTTATACACATCT"

# 参数
THREADS=8
MIN_INSERT_SIZE=30
MAX_INSERT_SIZE=2000
MIN_MAPQ=30  # 最低比对质量

# 检查必要工具
command -v fastqc >/dev/null 2>&1 || { echo "错误: fastqc未安装"; exit 1; }
command -v bwa >/dev/null 2>&1 || { echo "错误: bwa未安装"; exit 1; }
command -v samtools >/dev/null 2>&1 || { echo "错误: samtools未安装"; exit 1; }
command -v cutadapt >/dev/null 2>&1 || { echo "错误: cutadapt未安装"; exit 1; }
command -v multiqc >/dev/null 2>&1 || echo "警告: multiqc未安装，将无法生成综合报告"

# Picard设置
PICARD_JAR="${REFERENCE_DIR}/picard.jar"
if [ -f "${PICARD_JAR}" ]; then
    USE_PICARD=true
    echo "✓ 使用Picard进行去重复"
else
    USE_PICARD=false
    echo "⚠ Picard未找到，使用samtools markdup"
fi

# ==================== 查找样品 ====================
echo "查找样品..."
SAMPLES=()
declare -A R1_FILES
declare -A R2_FILES

for SAMPLE_DIR in ${RAW_DATA_DIR}/*/; do
    if [ -d "${SAMPLE_DIR}" ]; then
        SAMPLE_NAME=$(basename ${SAMPLE_DIR})
        R1=$(find ${SAMPLE_DIR} -name "*_R1*.fastq.gz" -o -name "*_1.fastq.gz" -o -name "*.R1.fastq.gz" | head -1)
        R2=$(find ${SAMPLE_DIR} -name "*_R2*.fastq.gz" -o -name "*_2.fastq.gz" -o -name "*.R2.fastq.gz" | head -1)
        
        if [ -f "${R1}" ] && [ -f "${R2}" ]; then
            SAMPLES+=("${SAMPLE_NAME}")
            R1_FILES["${SAMPLE_NAME}"]="${R1}"
            R2_FILES["${SAMPLE_NAME}"]="${R2}"
            echo "✓ ${SAMPLE_NAME}"
        fi
    fi
done

echo "找到 ${#SAMPLES[@]} 个样品"

# 创建样品列表文件用于MultiQC
SAMPLE_LIST="${QC_DIR}/sample_list.txt"
> ${SAMPLE_LIST}

# ==================== 主分析流程 ====================
for SAMPLE in "${SAMPLES[@]}"; do
    echo ""
    echo "======================================================================"
    echo "分析样品: ${SAMPLE}"
    echo "开始时间: $(date)"
    echo "======================================================================"
    
    R1=${R1_FILES[$SAMPLE]}
    R2=${R2_FILES[$SAMPLE]}
    SAMPLE_OUTPUT="${OUTPUT_DIR}/${SAMPLE}"
    mkdir -p ${SAMPLE_OUTPUT}
    
    # ===== 1. 原始数据FastQC =====
    echo "[1/7] 原始数据FastQC质控..."
    fastqc ${R1} ${R2} -o ${QC_DIR} -t ${THREADS} --noextract
    
    # 记录原始reads数（正确写法）
    RAW_READS_R1=$(zcat ${R1} | wc -l | awk '{print $1/4}')
    RAW_READS_R2=$(zcat ${R2} | wc -l | awk '{print $1/4}')
    echo "原始reads数 (R1): ${RAW_READS_R1}"
    echo "原始reads数 (R2): ${RAW_READS_R2}"
    
    # ===== 2. 去除接头和低质量序列 =====
    echo "[2/7] 去除接头和过滤低质量reads (cutadapt)..."
    
    cutadapt \
        -a ${ADAPTER_R1} \
        -A ${ADAPTER_R2} \
        -q 20 \
        --minimum-length 30 \
        --max-n 0.1 \
        -o ${TRIMMED_DIR}/${SAMPLE}_R1.trimmed.fastq.gz \
        -p ${TRIMMED_DIR}/${SAMPLE}_R2.trimmed.fastq.gz \
        ${R1} ${R2} \
        2> ${LOG_DIR}/cutadapt_${SAMPLE}.log
    
    # 统计去接头后reads数
    TRIMMED_READS_R1=$(zcat ${TRIMMED_DIR}/${SAMPLE}_R1.trimmed.fastq.gz | wc -l | awk '{print $1/4}')
    echo "去接头后reads数: ${TRIMMED_READS_R1}"
    
    # ===== 3. 质控后数据FastQC =====
    echo "[3/7] 质控后数据FastQC..."
    fastqc ${TRIMMED_DIR}/${SAMPLE}_R1.trimmed.fastq.gz ${TRIMMED_DIR}/${SAMPLE}_R2.trimmed.fastq.gz \
        -o ${QC_DIR} -t ${THREADS} --noextract
    
    # ===== 4. BWA比对 =====
    echo "[4/7] BWA-MEM比对..."
    bwa mem -t ${THREADS} -M ${REF_INDEX} \
        ${TRIMMED_DIR}/${SAMPLE}_R1.trimmed.fastq.gz \
        ${TRIMMED_DIR}/${SAMPLE}_R2.trimmed.fastq.gz \
        2> ${LOG_DIR}/bwa_${SAMPLE}.log | \
        samtools view -bS - > ${SAMPLE_OUTPUT}/${SAMPLE}.raw.bam
    
    # 统计比对率
    TOTAL_READS=$(samtools view -c ${SAMPLE_OUTPUT}/${SAMPLE}.raw.bam)
    echo "比对上的reads数: ${TOTAL_READS}"
    
    # ===== 5. 按名称排序（为fixmate准备）=====
    echo "[5/7] 按名称排序..."
    samtools sort -n -@ ${THREADS} -o ${SAMPLE_OUTPUT}/${SAMPLE}_namesorted.bam \
        ${SAMPLE_OUTPUT}/${SAMPLE}.raw.bam
    
    # ===== 6. 修复配对信息和去重复 =====
    if [ "$USE_PICARD" = true ]; then
        echo "[6/7] 使用Picard去重复..."
        
        # 坐标排序
        samtools sort -@ ${THREADS} -o ${SAMPLE_OUTPUT}/${SAMPLE}_sorted.bam \
            ${SAMPLE_OUTPUT}/${SAMPLE}.raw.bam
        
        # 添加read group
        java -jar ${PICARD_JAR} AddOrReplaceReadGroups \
            I=${SAMPLE_OUTPUT}/${SAMPLE}_sorted.bam \
            O=${SAMPLE_OUTPUT}/${SAMPLE}_rg.bam \
            RGID=${SAMPLE} \
            RGLB=${SAMPLE} \
            RGPL=ILLUMINA \
            RGPU=unit1 \
            RGSM=${SAMPLE} \
            VALIDATION_STRINGENCY=LENIENT \
            2> ${LOG_DIR}/picard_rg_${SAMPLE}.log
        
        # 标记并移除重复
        java -jar ${PICARD_JAR} MarkDuplicates \
            I=${SAMPLE_OUTPUT}/${SAMPLE}_rg.bam \
            O=${SAMPLE_OUTPUT}/${SAMPLE}_dedup.bam \
            M=${SAMPLE_OUTPUT}/${SAMPLE}_duplicate_metrics.txt \
            REMOVE_DUPLICATES=true \
            ASSUME_SORTED=true \
            VALIDATION_STRINGENCY=LENIENT \
            2> ${LOG_DIR}/picard_markdup_${SAMPLE}.log
        
        # 读取重复统计
        if [ -f "${SAMPLE_OUTPUT}/${SAMPLE}_duplicate_metrics.txt" ]; then
            DUPLICATE_RATE=$(grep -A 2 "METRICS CLASS" ${SAMPLE_OUTPUT}/${SAMPLE}_duplicate_metrics.txt | tail -1 | awk '{printf "%.2f", $8*100}')
            echo "重复率: ${DUPLICATE_RATE}%"
        fi
        
    else
        echo "[6/7] 使用samtools去重复..."
        
        # fixmate修复配对信息
        samtools fixmate -m ${SAMPLE_OUTPUT}/${SAMPLE}_namesorted.bam \
            ${SAMPLE_OUTPUT}/${SAMPLE}_fixmate.bam
        
        # 坐标排序
        samtools sort -@ ${THREADS} -o ${SAMPLE_OUTPUT}/${SAMPLE}_sorted.bam \
            ${SAMPLE_OUTPUT}/${SAMPLE}_fixmate.bam
        
        # 标记重复
        samtools markdup ${SAMPLE_OUTPUT}/${SAMPLE}_sorted.bam \
            ${SAMPLE_OUTPUT}/${SAMPLE}_marked.bam
        
        # 移除重复
        samtools view -F 1024 -b -o ${SAMPLE_OUTPUT}/${SAMPLE}_dedup.bam \
            ${SAMPLE_OUTPUT}/${SAMPLE}_marked.bam
    fi
    
    # ===== 7. 过滤高质量reads =====
    echo "[7/7] 过滤高质量比对reads..."
    
    # 过滤条件：
    # -f 2: 正确配对
    # -F 1804: 排除未配对、匹配到多个位置、未通过QC等
    # -q ${MIN_MAPQ}: 最低比对质量
    samtools view -b -f 2 -F 1804 -q ${MIN_MAPQ} \
        ${SAMPLE_OUTPUT}/${SAMPLE}_dedup.bam > ${BAM_DIR}/${SAMPLE}.bam
    
    # 创建索引
    samtools index ${BAM_DIR}/${SAMPLE}.bam
    
    # ===== 最终统计 =====
    FINAL_READS=$(samtools view -c ${BAM_DIR}/${SAMPLE}.bam)
    
    # 计算比对率
    MAPPED_READS=$(samtools view -c ${SAMPLE_OUTPUT}/${SAMPLE}.raw.bam)
    MAPPING_RATE=$(echo "scale=2; ${MAPPED_READS} * 100 / ${TRIMMED_READS_R1}" | bc)
    
    echo ""
    echo "样品 ${SAMPLE} 分析完成:"
    echo "  原始reads: ${RAW_READS_R1}"
    echo "  去接头后: ${TRIMMED_READS_R1}"
    echo "  比对率: ${MAPPING_RATE}%"
    echo "  最终高质量reads: ${FINAL_READS}"
    echo "  最终BAM: ${BAM_DIR}/${SAMPLE}.bam"
    
    # 生成flagstat报告
    samtools flagstat ${BAM_DIR}/${SAMPLE}.bam > ${SAMPLE_OUTPUT}/${SAMPLE}_flagstat.txt
    
    # 记录到样品列表
    echo "${SAMPLE}" >> ${SAMPLE_LIST}
    
    # 清理中间文件（保留原始BAM用于可能的重分析）
    rm -f ${SAMPLE_OUTPUT}/${SAMPLE}.raw.bam \
          ${SAMPLE_OUTPUT}/${SAMPLE}_namesorted.bam \
          ${SAMPLE_OUTPUT}/${SAMPLE}_sorted.bam \
          ${SAMPLE_OUTPUT}/${SAMPLE}_dedup.bam
    
    if [ "$USE_PICARD" = false ]; then
        rm -f ${SAMPLE_OUTPUT}/${SAMPLE}_fixmate.bam \
              ${SAMPLE_OUTPUT}/${SAMPLE}_marked.bam
    else
        rm -f ${SAMPLE_OUTPUT}/${SAMPLE}_rg.bam
    fi
    
    echo "======================================================================"
done

# ==================== 生成综合报告 ====================
echo ""
echo "生成综合质控报告..."

# 生成汇总CSV
QC_SUMMARY="${OUTPUT_DIR}/qc_summary.csv"
echo "Sample,Raw_Reads,Trimmed_Reads,Trimmed_Retention,Final_Reads,Final_Retention,Mapping_Rate" > ${QC_SUMMARY}

for SAMPLE in "${SAMPLES[@]}"; do
    SAMPLE_OUTPUT="${OUTPUT_DIR}/${SAMPLE}"
    
    # 原始reads数
    RAW_READS=$(zcat ${R1_FILES[$SAMPLE]} | wc -l | awk '{print $1/4}')
    
    # 去接头后reads数
    TRIMMED_READS=$(zcat ${TRIMMED_DIR}/${SAMPLE}_R1.trimmed.fastq.gz | wc -l | awk '{print $1/4}' 2>/dev/null || echo "0")
    TRIMMED_RETENTION=$(echo "scale=2; ${TRIMMED_READS} * 100 / ${RAW_READS}" | bc)
    
    # 最终reads数
    FINAL_READS=$(samtools view -c ${BAM_DIR}/${SAMPLE}.bam 2>/dev/null || echo "0")
    FINAL_RETENTION=$(echo "scale=2; ${FINAL_READS} * 100 / ${RAW_READS}" | bc)
    
    # 比对率
    if [ -f "${SAMPLE_OUTPUT}/${SAMPLE}_flagstat.txt" ]; then
        MAPPED=$(grep "mapped (" ${SAMPLE_OUTPUT}/${SAMPLE}_flagstat.txt | head -1 | cut -d ' ' -f 1)
        TOTAL=$(grep "in total" ${SAMPLE_OUTPUT}/${SAMPLE}_flagstat.txt | cut -d ' ' -f 1)
        if [ ${TOTAL} -gt 0 ]; then
            MAPPING_RATE=$(echo "scale=2; ${MAPPED} * 100 / ${TOTAL}" | bc)
        else
            MAPPING_RATE=0
        fi
    else
        MAPPING_RATE=0
    fi
    
    echo "${SAMPLE},${RAW_READS},${TRIMMED_READS},${TRIMMED_RETENTION}%,${FINAL_READS},${FINAL_RETENTION}%,${MAPPING_RATE}%" >> ${QC_SUMMARY}
done

# 生成MultiQC报告
if command -v multiqc >/dev/null 2>&1; then
    echo "生成MultiQC综合报告..."
    multiqc ${QC_DIR} ${LOG_DIR} -o ${QC_DIR} --title "ATAC-seq_QC_Report"
fi

# ==================== 完成 ====================
echo ""
echo "========================================================================="
echo "ATAC-seq分析完成！"
echo "完成时间: $(date)"
echo "========================================================================="
echo ""
echo "📊 输出文件:"
echo "  BAM文件: ${BAM_DIR}/"
echo "  质控报告: ${QC_SUMMARY}"
echo "  FastQC结果: ${QC_DIR}/"
echo "  日志文件: ${LOG_DIR}/"
echo ""
echo "📋 重要统计:"
cat ${QC_SUMMARY}
echo ""
echo "🔧 软件版本:"
echo "  FastQC: $(fastqc --version 2>&1 | head -1)"
echo "  BWA: $(bwa 2>&1 | head -1)"
echo "  samtools: $(samtools --version | head -1)"
echo "  cutadapt: $(cutadapt --version)"
echo "  MultiQC: $(multiqc --version 2>&1 | cut -d' ' -f2)"
echo ""
echo "========================================================================="