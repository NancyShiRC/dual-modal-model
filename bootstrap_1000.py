#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
分层Bootstrap验证脚本 - 支持Excel多sheet和多数据集

使用方法:
    python bootstrap_1000.py --excel rawdata/model_output.xlsx --config bootstrap_review.yaml
    
    # 指定一个或多个sheet名称（覆盖YAML中的sheets）
    python bootstrap_1000.py --excel rawdata/model_output.xlsx --sheet uniHEIHC conchHEIHC --config bootstrap_review.yaml
    
    # 只分析特定数据集
    python bootstrap_1000.py --excel rawdata/model_output.xlsx --groups internal external --config bootstrap_review.yaml
    
    # 分析全部sheet和指定队列（也可在YAML里设置 sheets: all）
    python bootstrap_1000.py --excel rawdata/model_output.xlsx --sheet all --groups internal external --config bootstrap_review.yaml

参数说明:
    --excel    : Excel文件路径（必需）
    --sheet    : 工作表名称，可指定多个；all表示全部sheet（可选，优先于YAML）
    --config   : YAML配置文件路径（可选，默认为config.yaml）
    --groups   : 要分析的数据集列表（可选，优先于YAML）
    --threshold: 直接指定阈值（可选，会覆盖配置文件中的值）
    --iter     : Bootstrap迭代次数（可选）
    --seed     : 随机种子（可选）

使用：
python bootstrap_1000.py --excel rawdata/model_output.xlsx --config bootstrap_1000.yaml

"""

import argparse
import numpy as np
import pandas as pd
from sklearn.metrics import (
    roc_auc_score,
    average_precision_score,
    precision_score,
    f1_score,
    confusion_matrix
)
import os
import sys

# 尝试导入yaml
try:
    import yaml
except ImportError:
    print("错误: 请先安装PyYAML: pip install pyyaml")
    sys.exit(1)


def load_config(config_path):
    """加载YAML配置文件"""
    if not os.path.exists(config_path):
        print(f"警告: 配置文件 {config_path} 不存在，使用默认配置")
        return None
    
    with open(config_path, 'r', encoding='utf-8') as f:
        config = yaml.safe_load(f)
    print(f"已加载配置文件: {config_path}")
    return config


def parse_arguments():
    """解析命令行参数"""
    parser = argparse.ArgumentParser(
        description='分层Bootstrap验证 - 评估模型性能稳定性（支持Excel多sheet和多数据集）',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例:
  python bootstrap_1000.py --excel rawdata/model_output.xlsx --config bootstrap_review.yaml
  python bootstrap_1000.py --excel rawdata/model_output.xlsx --sheet uniHEIHC conchHEIHC
  python bootstrap_1000.py --excel rawdata/model_output.xlsx --sheet all --groups internal external
  python bootstrap_1000.py --excel rawdata/model_output.xlsx --groups internal external --threshold 0.5
        """
    )
    
    parser.add_argument(
        '--excel', 
        type=str, 
        required=True,
        help='Excel文件路径（必需）'
    )
    
    parser.add_argument(
        '--sheet', 
        type=str, 
        nargs='+',
        default=None,
        help='工作表名称，可指定多个；all表示全部sheet（覆盖YAML中的sheets）'
    )
    
    parser.add_argument(
        '--config', 
        type=str, 
        default='config.yaml',
        help='YAML配置文件路径（默认: config.yaml）'
    )
    
    parser.add_argument(
        '--groups', 
        type=str, 
        nargs='+',
        default=None,
        help='要分析的数据集列表，如: --groups train internal external（默认: 分析所有）'
    )
    
    parser.add_argument(
        '--threshold', 
        type=float, 
        default=None,
        help='分类阈值（覆盖配置文件中的值）'
    )
    
    parser.add_argument(
        '--iter', 
        type=int, 
        default=None,
        help='Bootstrap迭代次数（覆盖配置文件中的值）'
    )
    
    parser.add_argument(
        '--seed', 
        type=int, 
        default=None,
        help='随机种子（覆盖配置文件中的值）'
    )
    
    return parser.parse_args()


def normalize_selection(value):
    """将YAML/命令行中的单个值或列表统一为列表；all表示全部。"""
    if value is None:
        return None
    if isinstance(value, str):
        text = value.strip()
        if text.lower() == 'all':
            return 'all'
        if ',' in text:
            return [item.strip() for item in text.split(',') if item.strip()]
        return [text]
    if isinstance(value, (list, tuple)):
        items = []
        for item in value:
            if isinstance(item, str) and item.strip().lower() == 'all':
                return 'all'
            items.append(str(item).strip())
        return [item for item in items if item]
    return [str(value)]


def get_config_value(config, section, key, default=None):
    """兼容顶层配置和分节配置。"""
    if not config:
        return default
    if section in config and isinstance(config[section], dict) and key in config[section]:
        return config[section][key]
    return config.get(key, default)


def safe_name(name):
    """生成适合作为文件夹/文件名前缀的名称。"""
    return ''.join(c if c.isalnum() or c in ('-', '_') else '_' for c in str(name))


def default_group_aliases():
    """兼容不同sheet中的队列命名。"""
    return {
        'train': ['train', 'Train', 'training', 'Training'],
        'internal': ['internal', 'Internal', 'internal validation', 'Internal Validation'],
        'external': ['external', 'External', 'external validation', 'External Validation'],
    }


def merge_group_aliases(config_aliases):
    """合并默认队列别名和YAML自定义别名。"""
    aliases = default_group_aliases()
    if isinstance(config_aliases, dict):
        for key, value in config_aliases.items():
            normalized = normalize_selection(value)
            if normalized == 'all' or normalized is None:
                continue
            aliases[str(key)] = list(dict.fromkeys([str(key)] + normalized))
    return aliases


def resolve_groups(requested_groups, available_groups, group_aliases):
    """将用户指定的队列名解析为当前sheet中的实际队列名。"""
    if requested_groups is None or requested_groups == 'all':
        return available_groups
    
    resolved = []
    lower_to_actual = {str(group).lower(): group for group in available_groups}
    
    for requested in requested_groups:
        requested_text = str(requested)
        candidates = [requested_text]
        candidates.extend(group_aliases.get(requested_text, []))
        candidates.extend(group_aliases.get(requested_text.lower(), []))
        
        match = None
        for candidate in candidates:
            if candidate in available_groups:
                match = candidate
                break
            lower_candidate = str(candidate).lower()
            if lower_candidate in lower_to_actual:
                match = lower_to_actual[lower_candidate]
                break
        
        if match is None:
            print(f"警告: 当前sheet中不存在数据集 '{requested_text}'，跳过")
        elif match not in resolved:
            resolved.append(match)
    
    return resolved


def summarize(metric_list):
    """计算均值和95%置信区间"""
    arr = np.array(metric_list)
    mean = np.mean(arr)
    ci_lower = np.percentile(arr, 2.5)
    ci_upper = np.percentile(arr, 97.5)
    std_error = np.std(arr)
    return mean, ci_lower, ci_upper, std_error


def bootstrap_analysis(true_labels, pred_probs, threshold, n_iterations=1000, random_seed=42):
    """执行分层bootstrap分析"""
    
    # 设置随机种子
    np.random.seed(random_seed)
    
    # 分离正负样本索引
    pos_indices = np.where(true_labels == 1)[0]
    neg_indices = np.where(true_labels == 0)[0]
    
    n_pos = len(pos_indices)
    n_neg = len(neg_indices)
    
    if n_pos == 0 or n_neg == 0:
        print(f"  警告: 正样本数={n_pos}, 负样本数={n_neg}，跳过分析")
        return None
    
    # 存储结果
    auc_list = []
    prauc_list = []
    sens_list = []
    spec_list = []
    prec_list = []
    f1_list = []
    
    for i in range(n_iterations):
        # 分层bootstrap
        resampled_pos = np.random.choice(pos_indices, size=n_pos, replace=True)
        resampled_neg = np.random.choice(neg_indices, size=n_neg, replace=True)
        
        indices = np.concatenate([resampled_pos, resampled_neg])
        
        sample_labels = true_labels[indices]
        sample_probs = pred_probs[indices]
        
        # AUC
        try:
            auc = roc_auc_score(sample_labels, sample_probs)
            auc_list.append(auc)
        except:
            continue
        
        # PR-AUC
        try:
            prauc = average_precision_score(sample_labels, sample_probs)
            prauc_list.append(prauc)
        except:
            prauc_list.append(0)
        
        # 分类结果
        pred_labels = (sample_probs >= threshold).astype(int)
        
        # 混淆矩阵
        tn, fp, fn, tp = confusion_matrix(sample_labels, pred_labels).ravel()
        
        # 指标
        sensitivity = tp / (tp + fn) if (tp + fn) > 0 else 0
        specificity = tn / (tn + fp) if (tn + fp) > 0 else 0
        precision = precision_score(sample_labels, pred_labels, zero_division=0)
        f1 = f1_score(sample_labels, pred_labels, zero_division=0)
        
        sens_list.append(sensitivity)
        spec_list.append(specificity)
        prec_list.append(precision)
        f1_list.append(f1)
    
    # 汇总结果
    results = {
        'AUC': summarize(auc_list),
        'PR-AUC': summarize(prauc_list),
        'Sensitivity': summarize(sens_list),
        'Specificity': summarize(spec_list),
        'Precision': summarize(prec_list),
        'F1-score': summarize(f1_list)
    }
    
    # 原始性能
    original_auc = roc_auc_score(true_labels, pred_probs)
    original_prauc = average_precision_score(true_labels, pred_probs)
    
    return {
        'bootstrap': results,
        'original': {
            'AUC': original_auc,
            'PR-AUC': original_prauc,
            'n_samples': len(true_labels),
            'n_positive': n_pos,
            'n_negative': n_neg
        },
        'detailed': {
            'auc_list': auc_list,
            'prauc_list': prauc_list,
            'sens_list': sens_list,
            'spec_list': spec_list
        }
    }


def save_results(results_dict, output_dir, sheet_name, group_name, threshold, save_detailed=True):
    """保存结果到文件"""
    
    # 创建输出目录
    os.makedirs(output_dir, exist_ok=True)
    
    # 汇总结果表格
    summary_data = []
    for metric, (mean, ci_l, ci_u, se) in results_dict['bootstrap'].items():
        summary_data.append({
            'Dataset': group_name,
            'Sheet': sheet_name,
            'Metric': metric,
            'Mean': mean,
            'CI_Lower': ci_l,
            'CI_Upper': ci_u,
            'Std_Error': se,
            'Original_Value': results_dict['original'].get(metric, 'N/A')
        })
    
    summary_df = pd.DataFrame(summary_data)
    summary_path = os.path.join(output_dir, f'{safe_name(group_name)}_summary.csv')
    summary_df.to_csv(summary_path, index=False)
    
    # 保存原始数据信息
    info_df = pd.DataFrame([{
        'Dataset': group_name,
        'Sheet': sheet_name,
        'Threshold': threshold,
        'N_Samples': results_dict['original']['n_samples'],
        'N_Positive': results_dict['original']['n_positive'],
        'N_Negative': results_dict['original']['n_negative'],
        'Original_AUC': results_dict['original']['AUC'],
        'Original_PR_AUC': results_dict['original']['PR-AUC']
    }])
    info_path = os.path.join(output_dir, f'{safe_name(group_name)}_info.csv')
    info_df.to_csv(info_path, index=False)
    
    # 保存详细迭代结果
    if save_detailed:
        detailed_df = pd.DataFrame({
            'Iteration': range(1, len(results_dict['detailed']['auc_list']) + 1),
            'AUC': results_dict['detailed']['auc_list'],
            'PR_AUC': results_dict['detailed']['prauc_list'],
            'Sensitivity': results_dict['detailed']['sens_list'],
            'Specificity': results_dict['detailed']['spec_list']
        })
        detailed_path = os.path.join(output_dir, f'{safe_name(group_name)}_detailed.csv')
        detailed_df.to_csv(detailed_path, index=False)
    
    return summary_df


def print_results(results_dict, sheet_name, group_name, n_iterations):
    """打印结果到控制台"""
    
    print(f"\n{'='*50}")
    print(f"Sheet: {sheet_name} | 数据集: {group_name}")
    print(f"{'='*50}")
    print(f"样本信息:")
    print(f"  总样本数: {results_dict['original']['n_samples']}")
    print(f"  阳性样本数: {results_dict['original']['n_positive']}")
    print(f"  阴性样本数: {results_dict['original']['n_negative']}")
    print(f"  原始AUC: {results_dict['original']['AUC']:.4f}")
    print(f"  原始PR-AUC: {results_dict['original']['PR-AUC']:.4f}")
    
    print(f"\nBootstrap结果 ({n_iterations}次, 95% CI):")
    for metric, (mean, ci_l, ci_u, se) in results_dict['bootstrap'].items():
        print(f"  {metric}: Mean={mean:.4f}, 95% CI=({ci_l:.4f}, {ci_u:.4f}), SE={se:.4f}")
    
    print(f"{'='*50}\n")


def analyze_one_sheet(
    excel_path,
    sheet_name,
    output_dir,
    groups_from_args_or_config,
    col_group,
    col_true_label,
    col_pred_prob,
    threshold,
    n_iterations,
    random_seed,
    save_detailed,
    group_aliases
):
    """读取并分析一个sheet，返回该sheet各队列的AUC汇总。"""
    print(f"\n{'#'*70}")
    print(f"正在读取sheet: {sheet_name}")
    print(f"{'#'*70}")
    
    try:
        df = pd.read_excel(excel_path, sheet_name=sheet_name)
        print(f"成功读取sheet {sheet_name}，共 {len(df)} 行数据")
    except Exception as e:
        print(f"错误: 无法读取sheet '{sheet_name}' - {e}")
        return []
    
    required_cols = [col_group, col_true_label, col_pred_prob]
    missing_cols = [col for col in required_cols if col not in df.columns]
    if missing_cols:
        print(f"错误: sheet '{sheet_name}' 缺少必要列: {missing_cols}")
        print(f"可用的列: {list(df.columns)}")
        return []
    
    available_groups = list(df[col_group].dropna().unique())
    print(f"可用的数据集: {available_groups}")
    
    groups_to_analyze = resolve_groups(groups_from_args_or_config, available_groups, group_aliases)
    
    print(f"将要分析的数据集: {groups_to_analyze}")
    if not groups_to_analyze:
        print(f"警告: sheet '{sheet_name}' 没有可分析的数据集")
        return []
    
    sheet_output_dir = os.path.join(output_dir, safe_name(sheet_name))
    all_rows = []
    
    for group_name in groups_to_analyze:
        print(f"\n正在分析 sheet={sheet_name}, 数据集={group_name}...")
        group_df = df[df[col_group] == group_name].copy()
        group_df = group_df.dropna(subset=[col_true_label, col_pred_prob])
        
        true_labels = group_df[col_true_label].values
        pred_probs = group_df[col_pred_prob].values
        
        print(f"  样本数: {len(group_df)}")
        print(f"  阳性样本数: {np.sum(true_labels == 1)}")
        print(f"  阴性样本数: {np.sum(true_labels == 0)}")
        
        results = bootstrap_analysis(
            true_labels,
            pred_probs,
            threshold=threshold,
            n_iterations=n_iterations,
            random_seed=random_seed
        )
        
        if results is None:
            print(f"  跳过 sheet={sheet_name}, group={group_name} (样本不足)")
            continue
        
        save_results(results, sheet_output_dir, sheet_name, group_name, threshold, save_detailed)
        print_results(results, sheet_name, group_name, n_iterations)
        
        all_rows.append({
            'Sheet': sheet_name,
            'Dataset': group_name,
            'N_Samples': results['original']['n_samples'],
            'N_Positive': results['original']['n_positive'],
            'N_Negative': results['original']['n_negative'],
            'Original_AUC': results['original']['AUC'],
            'Bootstrap_AUC_Mean': results['bootstrap']['AUC'][0],
            'Bootstrap_AUC_CI_Lower': results['bootstrap']['AUC'][1],
            'Bootstrap_AUC_CI_Upper': results['bootstrap']['AUC'][2],
            'Bootstrap_AUC_SE': results['bootstrap']['AUC'][3]
        })
    
    if all_rows:
        sheet_summary_df = pd.DataFrame(all_rows)
        sheet_summary_path = os.path.join(sheet_output_dir, f'{safe_name(sheet_name)}_bootstrap1000_AUC.csv')
        os.makedirs(sheet_output_dir, exist_ok=True)
        sheet_summary_df.to_csv(sheet_summary_path, index=False)
        print(f"sheet汇总已保存至: {sheet_summary_path}")
    
    return all_rows


def main():
    # 解析命令行参数
    args = parse_arguments()
    
    # 加载配置文件
    config = load_config(args.config)
    
    # 获取配置参数（优先级: 命令行 > 配置文件 > 默认值）
    
    # 阈值
    if args.threshold is not None:
        threshold = args.threshold
    elif config and 'model' in config:
        threshold = config['model'].get('threshold', 0.5)
    else:
        threshold = 0.5
    
    # 迭代次数
    if args.iter is not None:
        n_iterations = args.iter
    elif config and 'bootstrap' in config:
        n_iterations = config['bootstrap'].get('n_iterations', 1000)
    else:
        n_iterations = 1000
    
    # 随机种子
    if args.seed is not None:
        random_seed = args.seed
    elif config and 'bootstrap' in config:
        random_seed = config['bootstrap'].get('random_seed', 42)
    else:
        random_seed = 42
    
    # 输出目录
    if config and 'output' in config:
        output_dir = config['output'].get('dir', './bootstrap_results')
    else:
        output_dir = './bootstrap_results'
    
    save_detailed = config and config.get('output', {}).get('save_detailed', True)
    
    # sheet/队列配置（优先级: 命令行 > YAML > 默认值）
    config_sheets = get_config_value(config, 'analysis', 'sheets', None)
    config_groups = get_config_value(config, 'analysis', 'groups', None)
    config_group_aliases = get_config_value(config, 'analysis', 'group_aliases', None)
    
    sheets_selection = normalize_selection(args.sheet) if args.sheet is not None else normalize_selection(config_sheets)
    groups_selection = normalize_selection(args.groups) if args.groups is not None else normalize_selection(config_groups)
    group_aliases = merge_group_aliases(config_group_aliases)
    
    # 列名配置
    if config and 'columns' in config:
        col_group = config['columns'].get('group', 'group')
        col_true_label = config['columns'].get('true_label', 'true_label')
        col_pred_prob = config['columns'].get('pred_prob', 'label_1')
        col_sample_id = config['columns'].get('sample_id', 'SampleID')
    else:
        col_group = 'group'
        col_true_label = 'true_label'
        col_pred_prob = 'label_1'
        col_sample_id = 'SampleID'
    
    print(f"\n{'='*60}")
    print(f"Bootstrap分析")
    print(f"{'='*60}")
    print(f"Excel文件: {args.excel}")
    print(f"工作表选择: {sheets_selection if sheets_selection is not None else '第一个sheet'}")
    print(f"队列选择: {groups_selection if groups_selection is not None else '全部队列'}")
    print(f"配置文件: {args.config}")
    print(f"分类阈值: {threshold}")
    print(f"Bootstrap次数: {n_iterations}")
    print(f"随机种子: {random_seed}")
    print(f"输出目录: {output_dir}")
    print(f"{'='*60}\n")
    
    try:
        excel_file = pd.ExcelFile(args.excel)
    except Exception as e:
        print(f"错误: 无法打开Excel文件 - {e}")
        sys.exit(1)
    
    available_sheets = excel_file.sheet_names
    print(f"Excel中的sheet: {available_sheets}")
    
    if sheets_selection is None:
        sheets_to_analyze = [available_sheets[0]]
    elif sheets_selection == 'all':
        sheets_to_analyze = available_sheets
    else:
        sheets_to_analyze = []
        for sheet_name in sheets_selection:
            if sheet_name not in available_sheets:
                print(f"警告: sheet '{sheet_name}' 不存在，跳过")
            else:
                sheets_to_analyze.append(sheet_name)
    
    if not sheets_to_analyze:
        print("错误: 没有可分析的sheet")
        sys.exit(1)
    
    print(f"将要分析的sheet: {sheets_to_analyze}")
    
    # 对每个sheet、每个指定队列进行分析
    summary_all = []
    for sheet_name in sheets_to_analyze:
        summary_all.extend(analyze_one_sheet(
            args.excel,
            sheet_name,
            output_dir,
            groups_selection,
            col_group,
            col_true_label,
            col_pred_prob,
            threshold,
            n_iterations,
            random_seed,
            save_detailed,
            group_aliases
        ))
    
    # 生成汇总报告
    print(f"\n{'='*60}")
    print("汇总报告")
    print(f"{'='*60}")
    
    summary_df = pd.DataFrame(summary_all)
    os.makedirs(output_dir, exist_ok=True)
    summary_path = os.path.join(output_dir, 'all_sheets_auc_summary.csv')
    summary_df.to_csv(summary_path, index=False)
    if summary_df.empty:
        print("没有生成可汇总的结果")
    else:
        print(summary_df.to_string(index=False))
    print(f"\n汇总报告已保存至: {summary_path}")
    
    print(f"\n分析完成！结果保存在: {output_dir}/")


if __name__ == "__main__":
    main()
