#!/bin/sh
#这是我写的第一个Linux脚本，书本上实际学的内容根本达不到独立写出这个脚本的要求，所以写得磕磕碰碰的，语句也不一定是最佳的但肯定是我现有知识体系的
#文件是contaminated.fastq,做了一个简单的质控
#total=$(awk 'NR%4==2' contaminated.fastq | wc -l)
#countsjianji=$(awk 'NR%4==2 {length($0)}' contaminated.fastq)
#countsGC=$(awk 'NR%4==2' contaminated.fastq | grep -o "[GCgc]" | wc -l)
#awk -v gc="$countsGC" -v t="$total" 'BEGIN "printf "GC = %.2f%%\n", gc/t*100'
#awk -v jj="$countsjianji" -v t="$total" 'BEGIN "printf "Mean = %.2f%\n", jj/t'
#awk 'NR%4==2' contaminated.fastq | sort | uniq -c
#!/bin/sh
#把文件重定向了，减少后面敲字
f=contaminated.fastq

# 三个数
# "$f"才等效最开始的文件名
reads=$(awk 'NR%4==2' "$f" | wc -l | tr -d ' ')
# 单独length($0)只是告诉它要计算，没有指定计算后的输出
bases=$(awk 'NR%4==2 {s += length($0)} END {print s+0}' "$f")
gc=$(awk 'NR%4==2' "$f" | grep -o '[GCgc]' | wc -l | tr -d ' ')

# 除零保护 + 三个指标
# BEGIN本质是一个条件，跟“模式-执行”中模式一样的作用，后面跟的执行应该用大括号
awk -v r="$reads" -v b="$bases" -v g="$gc" '
    BEGIN {
        printf "reads      = %d\n", r
        printf "total_bases= %d\n", b
        printf "avg_length = %.2f\n", (r ? b/r : 0)
        printf "GC         = %.2f%%\n", (b ? g/b*100 : 0)
    }'

# 碱基频率表（整行去重是另一回事）
echo "--- base composition ---"
awk 'NR%4==2' "$f" | grep -o . | sort | uniq -c
