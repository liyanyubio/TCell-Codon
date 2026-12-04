import vega
import scanpy as sc
import pandas as pd
import numpy as np
import os

def preprocess_for_vega_tutorial(file_path):
    """
    将你的数据预处理成VEGA官方教程要求的格式
    根据输入CSV文件名自动生成输出文件名
    """
    # 从文件路径中提取基本文件名（不带扩展名）
    base_name = os.path.splitext(os.path.basename(file_path))[0]
    print(f"=== 为VEGA官方教程准备数据: {base_name} ===")
    
    # 1. 手动读取和修复数据格式
    print("1. 读取和修复数据格式...")
    
    with open(file_path, 'r') as f:
        lines = f.readlines()
    
    # 解析第一行（标题行）
    header_line = lines[0].strip()
    header_parts = header_line.split(',')
    
    # 提取细胞ID（去掉第一个"V1"）
    cell_ids = header_parts[1:]
    print(f"发现 {len(cell_ids)} 个细胞")
    
    # 解析数据行
    gene_names = []
    expression_data = []
    
    for line_num, line in enumerate(lines[1:], 2):  # 从第2行开始，行号从2计数
        parts = line.strip().split(',')
        if len(parts) < 2:
            print(f"警告: 第{line_num}行数据不足，跳过")
            continue
            
        gene_name = parts[0]
        
        # 安全地转换表达值，处理空字符串和无效值
        expression_values = []
        for i, x in enumerate(parts[1:1+len(cell_ids)]):
            try:
                # 去除空白字符并检查是否为空
                x_clean = x.strip()
                if x_clean == '':
                    expression_values.append(0.0)
                    print(f"警告: 第{line_num}行第{i+2}列为空字符串，设为0.0")
                else:
                    expression_values.append(float(x_clean))
            except ValueError as e:
                print(f"警告: 第{line_num}行第{i+2}列无法转换为浮点数: '{x}'，设为0.0")
                expression_values.append(0.0)
        
        gene_names.append(gene_name)
        expression_data.append(expression_values)
    
    print(f"解析了 {len(gene_names)} 个基因 × {len(cell_ids)} 个细胞")
    
    # 2. 创建DataFrame并转置
    print("2. 创建数据框...")
    df = pd.DataFrame(expression_data, index=gene_names, columns=cell_ids)
    df_transposed = df.T  # 转置为细胞×基因
    print(f"转置后: {df_transposed.shape[0]} 细胞 × {df_transposed.shape[1]} 基因")
    
    # 3. 创建AnnData对象
    print("3. 创建AnnData对象...")
    adata = sc.AnnData(X=df_transposed.values.astype(np.float32))
    adata.var_names = df_transposed.columns.tolist()  # 基因名
    adata.obs_names = df_transposed.index.tolist()    # 细胞ID
    
    print(f"原始数据: {adata}")
    
    # 4. 基础过滤（与官方教程一致）
    print("4. 基础过滤...")
    sc.pp.filter_cells(adata, min_genes=10)
    sc.pp.filter_genes(adata, min_cells=3)
    print(f"过滤后: {adata.n_obs} 细胞, {adata.n_vars} 基因")
    
    # 5. 标准化（与官方教程一致）
    print("5. 标准化...")
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    
    # 6. 高可变基因选择（与官方教程一致）
    print("6. 选择高可变基因...")
    sc.pp.highly_variable_genes(adata, n_top_genes=min(2000, adata.n_vars))
    adata = adata[:, adata.var.highly_variable]
    print(f"高可变基因: {adata.n_vars} 个")
    
    # 7. 添加metadata - 正确识别五种CD8T类型
    print("7. 添加metadata...")
    
    # 基本统计
    adata.obs['n_counts'] = np.array(adata.X.sum(axis=1)).flatten()
    adata.obs['n_genes'] = np.array((adata.X > 0).sum(axis=1)).flatten()
    adata.var['n_cells'] = np.array((adata.X > 0).sum(axis=0)).flatten()
    adata.var['gene_symbol'] = adata.var_names
    
    # 根据细胞名称识别五种CD8T类型
    cell_types = []
    conditions = []
    
    for cell_name in adata.obs_names:
        cell_name_str = str(cell_name)  # 确保是字符串类型
        if 'CD8T1' in cell_name_str:
            cell_types.append('CD8T1')
            conditions.append('condition_2')
        elif 'CD8T2' in cell_name_str:
            cell_types.append('CD8T2')
            conditions.append('condition_2')
        elif 'CD8T3' in cell_name_str:
            cell_types.append('CD8T3')
            conditions.append('condition_2')
        elif 'CD8T4' in cell_name_str:
            cell_types.append('CD8T4')
            conditions.append('condition_2')
        elif 'CD8T5' in cell_name_str:
            cell_types.append('CD8T5')
            conditions.append('condition_2')
        elif 'CD8T6' in cell_name_str:
            cell_types.append('CD8T6')
            conditions.append('condition_2')
        elif 'CD8T7' in cell_name_str:
            cell_types.append('CD8T7')
            conditions.append('condition_2')
        elif 'CD8T8' in cell_name_str:
            cell_types.append('CD8T8')
            conditions.append('condition_2')
        elif 'CD8T9' in cell_name_str:
            cell_types.append('CD8T9')
            conditions.append('condition_2')
        elif 'CD4T1' in cell_name_str:
            cell_types.append('CD4T1')
            conditions.append('condition_1')
        elif 'CD4T2' in cell_name_str:
            cell_types.append('CD4T2')
            conditions.append('condition_1')
        elif 'CD4T3' in cell_name_str:
            cell_types.append('CD4T3')
            conditions.append('condition_1')
        elif 'CD4T4' in cell_name_str:
            cell_types.append('CD4T4')
            conditions.append('condition_1')
        elif 'CD4T5' in cell_name_str:
            cell_types.append('CD4T5')
            conditions.append('condition_1')
        elif 'CD4T6' in cell_name_str:
            cell_types.append('CD4T6')
            conditions.append('condition_1')
        elif 'CD4T7' in cell_name_str:
            cell_types.append('CD4T7')
            conditions.append('condition_1')
        elif 'CD4T8' in cell_name_str:
            cell_types.append('CD4T8')
            conditions.append('condition_1')
        elif 'CD4T9' in cell_name_str:
            cell_types.append('CD4T9')
            conditions.append('condition_1')
        else:
            cell_types.append('unknown')
            conditions.append('control')
    
    adata.obs['cell_type'] = cell_types
    adata.obs['condition'] = conditions
    
    print(f"细胞类型分布: {pd.Series(cell_types).value_counts().to_dict()}")
    print(f"条件分布: {pd.Series(conditions).value_counts().to_dict()}")
    
    # 8. 保存预处理后的数据
    print("8. 保存预处理数据...")
    h5ad_file = f"{base_name}.h5ad"
    adata.write(h5ad_file)
    print(f"✅ 预处理完成! 数据已保存为 '{h5ad_file}'")
    
    return adata, h5ad_file

def train_vega_model(h5ad_file, gmt_path='tcat_geps.gmt'):
    """
    使用预处理后的数据训练VEGA模型
    """
    # 从文件路径中提取基本文件名（不带扩展名）
    base_name = os.path.splitext(os.path.basename(h5ad_file))[0]
    output_dir = f"./{base_name}_vega_model/"
    
    print(f"=== 加载预处理数据: {h5ad_file} ===")
    adata = sc.read_h5ad(h5ad_file)
    
    print("=== 设置VEGA模型 ===")
    vega.utils.setup_anndata(adata)
    
    model = vega.VEGA(adata,
                      gmt_paths=gmt_path,
                      add_nodes=1,
                      positive_decoder=True)
    print(model)
    
    print("=== 训练VEGA模型 ===")
    model.train_vega(n_epochs=50)
    
    print("=== 保存训练好的模型 ===")
    model.save(output_dir, save_adata=True, save_history=True)
    print(f"✅ 模型已保存到: {output_dir}")
    
    return model, output_dir

# 主函数 - 处理所有CSV文件
def process_all_files(csv_files, gmt_path='tcat_geps.gmt'):
    """
    批量处理多个CSV文件
    """
    for csv_file in csv_files:
        try:
            print(f"\n{'='*50}")
            print(f"开始处理文件: {csv_file}")
            print(f"{'='*50}")
            
            # 预处理数据
            adata, h5ad_file = preprocess_for_vega_tutorial(csv_file)
            
            # 训练VEGA模型
            model, output_dir = train_vega_model(h5ad_file, gmt_path)
            
            print(f"\n处理完成! 结果保存在: {output_dir}")
            print(f"{'='*50}\n")
            
        except Exception as e:
            print(f"处理文件 {csv_file} 时出错: {str(e)}")
            continue

# 使用示例
if __name__ == "__main__":
    # 在这里列出所有需要处理的CSV文件
    csv_files_to_process = [
        "Task1_Merged_CD4T.csv",
        "Task1_Merged_CD8T.csv"

    ]
    
    # GMT文件路径
    gmt_file = "ImmueSet3_HS.gmt"
    
    # 批量处理所有文件
    process_all_files(csv_files_to_process, gmt_file)