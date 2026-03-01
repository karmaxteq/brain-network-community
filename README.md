# 基于冗余度最大化的脑网络社区检测 - Python 实现

## English Summary
This repository contains the implementation, scripts, and experiments described below.
For detailed usage and background, please refer to the Chinese sections.

### English Overview
- Purpose: community detection in brain networks by maximizing redundancy/TC using multivariate information theory.
- Python entry point: `src-python/src_python/analysis/main_tcoptimization.py`.
- Inputs: covariance matrices (can be generated or loaded from `.mat` files).
- Outputs: TSE curve and optimized community assignments under `out/`.

---

本项目提供了基于多元信息理论的脑网络社区检测 Python 实现，通过最大化模块内的冗余度来识别功能相关的脑区模块。本 Python 版本完全基于原始 MATLAB 代码翻译而来，保持了算法的完整性和一致性。

## 项目概述

### 算法原理

本算法基于多元信息理论，通过最大化模块内的冗余度来识别脑网络中的功能社区。与传统的基于二元连接的方法不同，本算法考虑了高阶交互作用，能够更准确地反映大脑的功能组织。

### 核心创新

1. **高阶交互建模**: 不仅考虑两两脑区间的连接，还分析多个脑区同时参与的高阶交互
2. **冗余度优化**: 通过最大化模块内的总相关性 (Total Correlation) 来识别功能相关的脑区
3. **多尺度分析**: 在不同空间尺度上检测冗余模块，找到信息分离与整合的最佳平衡点
4. **局部指标**: 定义了区分脑区在分离器和整合器中作用的局部指标

## 数据说明

本代码包包含完整的仿真功能，可以：
- 使用示例协方差矩阵进行测试
- 生成随机协方差矩阵进行模拟实验
- 加载用户自己的 `.mat` 格式数据（可选）

**无需外部数据即可运行**。参考"使用方法"部分的快速测试示例。

## Python 项目结构

```
src-python/
├── src_python/                    # Python 核心代码
│   ├── analysis/                 # 主要分析模块
│   │   └── main_tcoptimization.py # 主程序入口
│   ├── fcn/                     # 核心函数库
│   │   ├── calc_calt_nint.py    # 神经复杂度计算
│   │   ├── calc_i_alt.py        # 整合度计算
│   │   ├── calc_o_logdet.py     # O 信息计算
│   │   └── logdet.py            # 对数行列式计算
│   ├── ext/                     # 外部依赖
│   │   └── consensus_clustering.py # 共识聚类
│   └── utils/                   # 工具函数
│       ├── __init__.py
│       └── load_data.py         # 数据加载
└── out/                         # 输出结果目录
    └── test/                    # 测试结果
```

## 主要功能模块

### 1. 神经复杂度计算 (`calc_calt_nint.py`)

计算不同大小子网络的整合度，生成神经复杂度和整合度曲线：

```python
def calc_calt_nint(cov: ArrayLike) -> tuple[float, float, float, float]:
    """
    计算神经复杂度和整合度

    参数:
        cov: 协方差矩阵

    返回:
        tuple: (神经复杂度，整合度，O 信息，对偶总相关性)
    """
```

### 2. 整合度计算 (`calc_i_alt.py`)

计算总相关性 (Total Correlation)，衡量变量间的相互依赖：

```python
def calc_i_alt(cov: ArrayLike) -> float:
    """
    计算整合度（总相关性）

    参数:
        cov: 协方差矩阵

    返回:
        float: 整合度值
    """
```

### 3. O 信息计算 (`calc_o_logdet.py`)

计算 O 信息、整合度和对偶总相关性三个多元信息理论指标：

```python
def calc_o_logdet(cov: ArrayLike) -> tuple[float, float, float]:
    """
    计算 O 信息、整合度和对偶总相关性

    参数:
        cov: 协方差矩阵

    返回:
        tuple: (O 信息，整合度，对偶总相关性)
    """
```

### 4. 主程序 (`main_tcoptimization.py`)

实现完整的社区检测流程，包括模拟退火优化：

```python
def run_main_tcoptimization(
    data_dir: Path,
    out_dir: Path,
    comm_dir: Path,
    cfg: AnnealingConfig
) -> None:
    """
    运行主要的社区检测优化流程

    参数:
        data_dir: 数据目录
        out_dir: 输出目录
        comm_dir: 社区结果目录
        cfg: 退火配置参数
    """
```

## 使用方法

### 1. 环境准备

```bash
pip install numpy scipy
```

### 2. 快速测试（无需外部数据）

```python
from src_python.analysis.main_tcoptimization import main

# 运行快速测试（2 次迭代，1000 步退火）
# 使用内部生成的示例数据进行测试
main()
```

### 3. 使用示例协方差矩阵

```python
import numpy as np
from src_python.fcn.calc_calt_nint import calc_calt_nint

# 生成随机正定协方差矩阵用于测试
n = 10  # 10 个节点/脑区
A = np.random.rand(n, n)
cov_matrix = np.dot(A, A.T)  # 确保正定

# 计算神经复杂度
c, i, o, d = calc_calt_nint(cov_matrix)
print(f"Neural complexity: {c}")
```

### 4. 自定义配置

```python
from src_python.analysis.main_tcoptimization import run_main_tcoptimization, AnnealingConfig
from pathlib import Path

# 创建自定义配置
config = AnnealingConfig(
    iter=50,        # 迭代次数
    riter=500000,   # 退火步数
    samp=50,        # 采样数
    seed=42         # 随机种子
)

# 运行分析（可选：如果不提供数据目录，将使用随机生成的数据）
run_main_tcoptimization(
    data_dir=None,  # 设为 None 使用随机数据
    out_dir=Path('out'),
    comm_dir=Path('out/optimized_comm'),
    cfg=config
)
```

### 5. 加载已有数据（可选）

```python
import numpy as np
from scipy.io import loadmat

# 加载用户自己的协方差矩阵数据
data = loadmat('your_data.mat')
cov_matrix = data['cov']  # 根据你的数据格式调整
```

## 输出结果

### 主要输出文件

1. **TSE_HCP_curve.mat**: 神经复杂度和整合度曲线
   - `C`: 神经复杂度
   - `Ilvl`: 不同大小子网络的整合度
   - `O`, `TC`, `D`: O 信息、总相关性、对偶总相关性

2. **anneal_comm_{iter}iter.mat**: 社区检测结果
   - `C_out_all`: 所有迭代的社区划分结果
   - `cost_out_all`: 成本函数值
   - `ciu`: 共识聚类结果
   - `comm_sim`: 社区相似度
   - `sim2yeo`: 与 Yeo 网络的相似度

### 结果解读

- **最优聚类数量**: 通常 K=2-4 在成本函数上表现最佳
- **社区稳定性**: 聚类数量越少，结果越稳定
- **O 信息**: 正值表示冗余主导，负值表示协同主导
- **整合度**: 值越大表示脑区间功能连接越强

## 与 MATLAB 版本的对应关系

本 Python 实现完全基于原始 MATLAB 代码翻译，主要对应关系如下：

| Python 模块 | MATLAB 文件 | 功能描述 |
| ----------- | ----------- | -------- |
| `main_tcoptimization.py` | `main_TCoptimization.m` | 主程序入口 |
| `calc_calt_nint.py` | `calc_calt_nint.m` | 神经复杂度计算 |
| `calc_i_alt.py` | `calc_i_alt.m` | 整合度计算 |
| `calc_o_logdet.py` | `calc_o_logdet.m` | O 信息计算 |
| `logdet.py` | `logdet.m` | 对数行列式计算 |
| `consensus_clustering.py` | `consensus_clustering.m` | 共识聚类 |

### 算法一致性验证

Python 版本与 MATLAB 版本在以下方面保持完全一致：

- **数学公式**: 使用相同的数学定义和计算公式
- **算法流程**: 实现相同的模拟退火优化流程
- **数据处理**: 使用相同的数据预处理和标准化方法
- **结果格式**: 生成相同格式的 MATLAB 文件输出

## 依赖库

- **NumPy**: 数值计算和数组操作
- **SciPy**: 科学计算和 MATLAB 文件 I/O
- **标准库**: pathlib, dataclasses, typing 等

## 性能特点

- **算法完整性**: 实现了 MATLAB 版本的所有核心功能
- **代码可读性**: 添加了详细的中文注释和文档字符串
- **模块化设计**: 每个功能模块独立，便于单独使用
- **类型提示**: 完整的类型注解，提高代码可维护性

## License
This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Contributing
Contributions are welcome! Please feel free to submit issues or pull requests.

## Acknowledgments
This Python implementation is based on the original MATLAB code for brain network community detection using total correlation optimization.
