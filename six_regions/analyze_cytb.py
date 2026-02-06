import re
import json

# 解析 MAS 文件
def parse_mas_file(file_path):
    sequences = []
    with open(file_path, 'r', errors='ignore') as f:
        content = f.read()
    
    # 分割内容为行
    lines = content.split('\n')
    
    for line in lines[1:]:  # 跳过第一行文件头
        if line.strip():
            # 直接搜索序列ID和序列数据
            # 序列ID通常是类似 "MK201339.1" 的格式
            # 序列数据是由 ATCGN- 组成的长字符串
            
            # 尝试找到序列ID
            seq_id_match = re.search(r'\b\w+\.\d+\b', line)
            if seq_id_match:
                seq_id = seq_id_match.group()
                
                # 找到序列ID之后的部分作为序列数据
                seq_data_part = line[seq_id_match.end():]
                # 提取序列数据（只保留 ATCGN-）
                seq_data = re.sub('[^ATCGN-]', '', seq_data_part)
                
                if seq_data:  # 确保序列数据不为空
                    sequences.append((seq_id, seq_data))
    
    return sequences

# 计算共识序列和频率
def calculate_consensus_and_frequencies(sequences):
    if not sequences:
        return '', [], []
    
    # 找到最长序列长度
    max_length = max(len(seq[1]) for seq in sequences)
    
    # 填充所有序列到相同长度
    padded_sequences = []
    for seq_id, seq in sequences:
        padded_seq = seq.ljust(max_length, '-')
        padded_sequences.append((seq_id, padded_seq))
    
    consensus = []
    frequencies = []
    coverage = []  # 存储每个位置的有效序列数
    
    for i in range(max_length):
        # 收集所有序列在当前位置的碱基
        bases = [seq[1][i] for seq in padded_sequences]
        # 过滤掉缺口
        valid_bases = [base for base in bases if base != '-']
        
        # 计算有效序列数（覆盖度）
        coverage.append(len(valid_bases))
        
        if valid_bases:
            # 计算每个碱基的频率
            base_counts = {}
            for base in valid_bases:
                base_counts[base] = base_counts.get(base, 0) + 1
            
            # 找到出现频率最高的碱基作为共识碱基
            max_count = max(base_counts.values())
            consensus_base = [base for base, count in base_counts.items() if count == max_count][0]
            consensus.append(consensus_base)
            
            # 计算频率（相对于有效碱基总数）
            total = len(valid_bases)
            freq = {}
            for base in ['A', 'T', 'C', 'G', 'N']:
                freq[base] = base_counts.get(base, 0) / total if total > 0 else 0
            frequencies.append(freq)
        else:
            # 所有序列在当前位置都是缺口
            consensus.append('-')
            frequencies.append({'A': 0, 'T': 0, 'C': 0, 'G': 0, 'N': 0})
    
    return ''.join(consensus), frequencies, coverage

# 生成 HTML 文件
def generate_html(consensus, frequencies, coverage, sequences):
    # 准备频率数据用于热图
    heatmap_data = []
    for i, freq in enumerate(frequencies):
        heatmap_data.append({
            'position': i + 1,
            'A': freq['A'],
            'T': freq['T'],
            'C': freq['C'],
            'G': freq['G'],
            'N': freq['N'],
            'coverage': coverage[i] if i < len(coverage) else 0
        })
    
    # 为共识序列添加换行符，每80个碱基换行
    def add_newlines(seq, line_length=80):
        return '\n'.join([seq[i:i+line_length] for i in range(0, len(seq), line_length)])
    
    formatted_consensus = add_newlines(consensus)
    heatmap_data_json = json.dumps(heatmap_data)
    seq_count = len(sequences)
    seq_length = len(consensus)
    
    # 生成 HTML 内容
    html_content = '''
<!DOCTYPE html>
<html lang="zh-CN">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>cytb 序列分析结果</title>
    <script src="https://cdn.plot.ly/plotly-latest.min.js"></script>
    <style>
        body {
            font-family: Arial, sans-serif;
            margin: 20px;
            background-color: #f5f5f5;
        }
        .container {
            max-width: 1200px;
            margin: 0 auto;
            background-color: white;
            padding: 20px;
            border-radius: 8px;
            box-shadow: 0 0 10px rgba(0,0,0,0.1);
        }
        h1, h2 {
            color: #333;
        }
        .consensus-sequence {
            font-family: monospace;
            white-space: pre-wrap;
            background-color: #f0f0f0;
            padding: 10px;
            border-radius: 4px;
            margin: 10px 0;
            line-height: 1.2;
        }
        .heatmap-container {
            margin: 20px 0;
            overflow-x: auto;
            height: 600px; /* 增加容器高度 */
        }
        #frequencyChart {
            width: 100%;
            height: 100%;
        }
        .sequence-info {
            margin-top: 20px;
            font-size: 14px;
            color: #666;
        }
    </style>
</head>
<body>
    <div class="container">
        <h1>cytb 序列分析结果</h1>
        
        <h2>共识序列</h2>
        <div class="consensus-sequence">{consensus}</div>
        
        <h2>频率热图</h2>
        <div class="heatmap-container">
            <div id="frequencyChart"></div>
        </div>
        
        <div class="sequence-info">
            <p>总序列数: {seq_count}</p>
            <p>序列长度: {seq_length}</p>
        </div>
    </div>
    
    <script>
        // 频率数据
        const heatmapData = {heatmap_data_json};
        
        // 准备图表数据
        const positions = heatmapData.map(item => item.position);
        
        // 计算每个位置的最大频率
        const maxFrequencies = heatmapData.map(item => {
            return Math.max(item.A, item.T, item.C, item.G, item.N);
        });
        
        // 提取覆盖度数据
        const coverageData = heatmapData.map(item => item.coverage);
        
        // 创建 Plotly 图表数据
        const data = [
            {
                x: positions,
                y: heatmapData.map(item => item.A),
                name: 'A',
                type: 'bar',
                marker: {
                    color: 'rgba(255, 99, 132, 0.6)'
                }
            },
            {
                x: positions,
                y: heatmapData.map(item => item.T),
                name: 'T',
                type: 'bar',
                marker: {
                    color: 'rgba(54, 162, 235, 0.6)'
                }
            },
            {
                x: positions,
                y: heatmapData.map(item => item.C),
                name: 'C',
                type: 'bar',
                marker: {
                    color: 'rgba(255, 206, 86, 0.6)'
                }
            },
            {
                x: positions,
                y: heatmapData.map(item => item.G),
                name: 'G',
                type: 'bar',
                marker: {
                    color: 'rgba(75, 192, 192, 0.6)'
                }
            },
            {
                x: positions,
                y: heatmapData.map(item => item.N),
                name: 'N',
                type: 'bar',
                marker: {
                    color: 'rgba(153, 102, 255, 0.6)'
                }
            },
            {
                x: positions,
                y: maxFrequencies,
                name: '最大频率',
                type: 'scatter',
                mode: 'lines',
                line: {
                    color: 'rgba(0, 0, 0, 0.8)',
                    width: 2,
                    dash: 'dash'
                },
                yaxis: 'y'
            },
            {
                x: positions,
                y: coverageData,
                name: '覆盖度',
                type: 'scatter',
                mode: 'lines',
                line: {
                    color: 'rgba(255, 159, 64, 1)',
                    width: 2
                },
                yaxis: 'y2'
            }
        ];
        
        // 图表布局
        const layout = {
            title: '碱基频率分布',
            barmode: 'stack',
            height: 600,
            xaxis: {
                title: '位置',
                rangeslider: {
                    visible: true
                }
            },
            yaxis: {
                title: '频率',
                range: [0, 1],
                side: 'left'
            },
            yaxis2: {
                title: '覆盖度 (有效序列数)',
                overlaying: 'y',
                side: 'right',
                showgrid: false
            },
            legend: {
                orientation: 'h',
                x: 0,
                y: 1.1
            },
            margin: {
                l: 50,
                r: 100,  // 增加右侧边距以容纳第二个 Y 轴
                b: 100,
                t: 100,
                pad: 4
            }
        };
        
        // 图表配置
        const config = {
            responsive: true,
            displayModeBar: true,
            scrollZoom: true,
            modeBarButtonsToAdd: [
                'pan2d',
                'zoomIn2d',
                'zoomOut2d',
                'autoScale2d',
                'resetScale2d'
            ]
        };
        
        // 创建图表
        Plotly.newPlot('frequencyChart', data, layout, config);
    </script>
</body>
</html>
'''
    
    # 替换占位符
    html_content = html_content.replace('{consensus}', formatted_consensus)
    html_content = html_content.replace('{seq_count}', str(seq_count))
    html_content = html_content.replace('{seq_length}', str(seq_length))
    html_content = html_content.replace('{heatmap_data_json}', heatmap_data_json)
    
    # 写入 HTML 文件
    with open('cytb_analysis.html', 'w', encoding='utf-8') as f:
        f.write(html_content)

# 主函数
def main():
    # 解析 MAS 文件
    sequences = parse_mas_file('cytb.mas')
    
    # 计算共识序列和频率
    consensus, frequencies, coverage = calculate_consensus_and_frequencies(sequences)
    
    # 生成 HTML 文件
    generate_html(consensus, frequencies, coverage, sequences)
    
    print("分析完成！结果已保存到 cytb_analysis.html")

if __name__ == "__main__":
    main()
