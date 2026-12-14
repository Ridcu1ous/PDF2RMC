# PDF2RMC

将 PDFgetX3 输出的 X-ray 总散射数据（`.sq`、`.fq`、`.gr`）转换为 RMCProfile 使用的数据格式，支持批量转换、数据截取和等间距重采样。

**运行环境：** Python 3.8+，无需安装第三方库。

## 1. 使用方法

将 `pdfgetx3_to_RMCProfile.py` 放入数据目录，在终端中运行：

```bash
python pdfgetx3_to_RMCProfile.py .
```

以 `sample.sq`、`sample.fq` 和 `sample.gr` 为例，输出文件为：

```text
RMC_converted/
    sample_fromSQ_RMC.fq
    sample_fromFQ_RMC.fq
    sample_as_Dr_RMC.dr
```

同一次 PDFgetX3 处理得到的 `.sq` 和 `.fq` 包含相同的倒空间信息，选择其中一个转换结果即可，优先使用 `.sq`。

其他常用命令：

```bash
# 转换单个文件
python pdfgetx3_to_RMCProfile.py sample.sq

# 指定 Q 范围和步长
python pdfgetx3_to_RMCProfile.py sample.sq --qmin 1 --qmax 20 --dq 0.02

# 指定 r 范围和步长
python pdfgetx3_to_RMCProfile.py sample.gr --rmin 2 --rmax 40 --dr 0.02

# 批量处理所有子目录
python pdfgetx3_to_RMCProfile.py . --recursive

# 指定输出目录
python pdfgetx3_to_RMCProfile.py . -o output

# 生成转换记录
python pdfgetx3_to_RMCProfile.py . --report conversion_report.json

# 查看帮助
python pdfgetx3_to_RMCProfile.py --help
```

## 2. PDFgetX3 与 RMCProfile 的函数定义

### 2.1 倒空间：S(Q) 与 F(Q)

PDFgetX3 的约化结构函数定义为：

$$
F_{\mathrm{PDF}}(Q)=Q[S(Q)-1]
$$

RMCProfile 的 X-ray F(Q) 在相同散射归一化下定义为：

$$
F_{\mathrm{RMC}}(Q)=S(Q)-1=\frac{F_{\mathrm{PDF}}(Q)}{Q},\qquad Q>0
$$

| PDFgetX3 文件 | 输入纵坐标 | 转换方式 | RMCProfile 输出 |
| --- | --- | --- | --- |
| `.sq` | $S(Q)$（无量纲） | $S(Q)-1$ | `_fromSQ_RMC.fq` |
| `.fq` | $Q[S(Q)-1]$（Å⁻¹） | $F(Q)/Q$ | `_fromFQ_RMC.fq` |
| `.gr` | $G_{\mathrm{PDF}}(r)$（Å⁻²） | 保留纵坐标 | `_as_Dr_RMC.dr` |

例如，当 $Q=5$ Å⁻¹、$S(Q)=1.3$ 时，PDFgetX3 的 F(Q) 为 1.5，而 RMCProfile 的 X-ray F(Q) 为 0.3。

### 2.2 X-ray 散射归一化

设 $c_i$ 为元素的原子分数，$f_i(Q)$ 为原子散射因子，则：

$$
\langle f\rangle=\sum_i c_i f_i,\qquad
\langle f^2\rangle=\sum_i c_i f_i^2
$$

PDFgetX3 的标准 X-ray 归一化采用平均散射因子的平方：

$$
S(Q)-1=\frac{I_c(Q)-\langle f^2\rangle}{\langle f\rangle^2}
$$

其中 $I_c(Q)$ 为校正并归一至相应标度的相干散射强度。RMCProfile 支持 `<f>^2` 和 `<f^2>` 两种归一化方式。使用本工具生成的 `.fq` 时，在 X-ray 数据块中设置：

```text
> NORMALIZATION_TYPE :: <f>^2
```

两种归一化的关系为：

$$
F_{\langle f^2\rangle}(Q)=F_{\langle f\rangle^2}(Q)\frac{\langle f(Q)\rangle^2}{\langle f^2(Q)\rangle}
$$

多组分材料中的归一化因子随 Q 变化。本工具输出采用 `<f>^2` 约定。

### 2.3 实空间：G(r)、D(r) 与 partial g(r)

PDFgetX3 的 reduced PDF 为：

$$
G_{\mathrm{PDF}}(r)=\frac{2}{\pi}\int_{Q_{\min}}^{Q_{\max}} F_{\mathrm{PDF}}(Q)\sin(Qr)\,\mathrm{d}Q
$$

RMCProfile 中与之对应的 X-ray D 型函数为：

$$
D_{\mathrm{X,RMC}}(r)=\frac{2}{\pi}\int_{Q_{\min}}^{Q_{\max}} QF_{\mathrm{RMC}}(Q)\sin(Qr)\,\mathrm{d}Q
$$

在归一化、强度标度、Q 范围及 Fourier 窗函数一致时，两者数值对应。

| 函数 | 含义 |
| --- | --- |
| PDFgetX3 `G(r)` | Reduced PDF，单位 Å⁻² |
| RMC X-ray `D(r)` | 对应的 D 型实空间函数 |
| RMC `G(r)` | RMC 采用的另一种 PDF 定义，与 PDFgetX3 的同名函数不同 |
| RMC `D(r) normalised` | RMC 手册中独立的归一化定义，不等同于 PDFgetX3 reduced PDF |
| RMC `g_ij(r)` | 指定原子对的径向分布函数（Partial RDF），无量纲 |

`.gr` 转换保留原始纵坐标，仅调整文件格式及所选 r 网格。常规 X-ray RMC 拟合使用转换后的 `.fq`，通过 `REAL_SPACE_FIT` 在程序内部生成并拟合实空间曲线。

## 3. 参数说明

### 3.1 PDFgetX3：实验数据处理

| 参数 | 单位 | 含义 |
| --- | --- | --- |
| `composition` | — | 样品化学组成，用于散射归一化 |
| `wavelength` | Å | X-ray 波长，用于角度到 Q 的转换 |
| `dataformat` | — | 原始横坐标类型，如 `twotheta`、`QA`、`Qnm` |
| `backgroundfile` | — | 背景数据文件 |
| `bgscale` | — | 背景扣除比例 |
| `qmaxinst` | Å⁻¹ | 可信输入强度和校正多项式的高 Q 上限 |
| `qmin` | Å⁻¹ | PDF Fourier 变换的低 Q 截止 |
| `qmax` | Å⁻¹ | PDF Fourier 变换的高 Q 截止 |
| `rpoly` | Å | 控制校正多项式对应的实空间频率范围，与短程 PDF 可靠性相关 |
| `rmin` / `rmax` | Å | 输出 PDF 的实空间范围 |
| `rstep` | Å | 输出 PDF 的采样间隔 |
| `outputtypes` | — | 选择 `iq`、`sq`、`fq`、`gr` 输出类型 |

### 3.2 PDF2RMC：数据转换

| 参数 | 默认行为 | 含义 |
| --- | --- | --- |
| `inputs` | 必填 | 输入文件、目录或通配符 |
| `-o` / `--outdir` | 各源目录下的 `RMC_converted/` | 指定统一输出目录 |
| `--qmin` / `--qmax` | 源文件有效正 Q 范围 | 截取倒空间数据（Å⁻¹） |
| `--dq` | 自动推断 | 倒空间输出步长（Å⁻¹） |
| `--rmin` / `--rmax` | 源文件实际 r 范围 | 截取实空间数据（Å） |
| `--dr` | 自动推断 | 实空间输出步长（Å） |
| `--strict-grid` | 关闭 | 禁止自动插值；仍可通过 `--dq` 或 `--dr` 显式指定步长 |
| `--allow-gaps` | 关闭 | 允许跨缺测区间插值 |
| `--recursive` | 关闭 | 递归处理子目录 |
| `--force` | 关闭 | 覆盖内容不同的已有输出 |
| `--report` | 不生成 | 输出 JSON 转换记录 |
| `--help` | — | 显示命令帮助 |

脚本先转换纵坐标，再进行线性插值。默认保留等间距网格；非等间距数据采用相邻步长的中位数重采样。输出范围受实际数据范围限制，步长可通过 `--dq` 或 `--dr` 统一。

`--qmin`、`--qmax` 和 `--dq` 作用于 `.sq`、`.fq`；`--rmin`、`--rmax` 和 `--dr` 作用于 `.gr`。改变转换后的 Q 范围时，已有 `.gr` 不会随之重新计算。

### 3.3 RMCProfile：原子构型拟合

| 参数 | 含义 |
| --- | --- |
| `XRAY_RECIPROCAL_SPACE_DATA` | X-ray 倒空间拟合数据块 |
| `FILENAME` | 转换后实验数据的文件名 |
| `DATA_TYPE` / `FIT_TYPE` | 输入数据与拟合函数类型 |
| `NORMALIZATION_TYPE` | 散射归一化方式，本工具对应 `<f>^2` |
| `RECIPROCAL_SPACE_FIT` | 倒空间拟合起止点索引及分段数 |
| `RECIPROCAL_SPACE_PARAMETERS` | 各倒空间拟合分段的起止点索引及权重参数 |
| `REAL_SPACE_FIT` | 实空间拟合起止点索引及分段数 |
| `REAL_SPACE_PARAMETERS` | 各实空间拟合分段的起止点索引及权重参数 |
| `R_SPACING` | 原子对距离直方图的采样间隔（Å） |
| `NUMBER_DENSITY` | 原子数密度 $\rho_0=N/V$（Å⁻³） |
| `MAXIMUM_MOVES` | 原子试探移动的最大距离（Å） |
| `MINIMUM_DISTANCES` | 原子对允许的最小距离（Å） |
| `DISTANCE_WINDOW` | 指定邻居对的距离窗口（Å） |
| `LEFT_TAILS` / `RIGHT_TAILS` | Partial RDF 左、右峰尾约束 |
| `WEIGHT_OPTIMIZATION` | 自动权重优化 |
| `FITTED_SCALE` / `FITTED_OFFSET` | 拟合比例及常数偏移 |
| `CONVOLVE` | 与有限尺寸、截断相关的卷积处理 |
| `TEMPERATURE` | 样品温度 |
| `TIME_LIMIT` | RMC 运行时间上限 |

### 3.4 三个阶段中容易混淆的参数

| PDFgetX3 | PDF2RMC | RMCProfile |
| --- | --- | --- |
| `qmin` / `qmax`：PDF Fourier 变换范围 | `--qmin` / `--qmax`：截取已处理数据 | `RECIPROCAL_SPACE_FIT`：选择拟合点索引 |
| `rmin` / `rmax`：PDF 输出范围 | `--rmin` / `--rmax`：截取已有 PDF | `REAL_SPACE_FIT`：选择内部实空间拟合点索引 |
| `rstep`：PDF 输出步长 | `--dr`：实空间重采样步长 | `R_SPACING`：构型距离直方图步长 |
| `rpoly`：散射数据校正 | — | `MINIMUM_DISTANCES`：原子间距硬约束 |
| `composition`：散射归一化所用组成 | — | 构型文件：实际元素及原子数 |

例如，`qmaxinst = 25`、`qmax = 20` 表示使用至 25 Å⁻¹ 的可信强度进行校正，而 PDF 的 Fourier 变换上限为 20 Å⁻¹。若需匹配该 PDF 的倒空间数据，可设置 `--qmax 20`。

## 4. RMCProfile 输入示例

转换后的文件采用传统两列格式：第一行为数据点数，第二行为说明，后续为 Q（或 r）和函数值。

```text
3
X-ray F(Q)=S(Q)-1; NORMALIZATION_TYPE=<f>^2
1.00  0.20
1.02  0.25
1.04  0.30
```

假设转换后的 Q 范围为 1.00–20.00 Å⁻¹，步长为 0.02 Å⁻¹，共 951 个数据点，则可使用以下 X-ray 数据块：

```text
XRAY_RECIPROCAL_SPACE_DATA ::
  > FILENAME :: sample_fromSQ_RMC.fq
  > DATA_TYPE :: F(Q)
  > FIT_TYPE :: F(Q)
  > NORMALIZATION_TYPE :: <f>^2
  > RECIPROCAL_SPACE_FIT :: 1 951 1
  > RECIPROCAL_SPACE_PARAMETERS :: 1 951 1.0
```

数据点索引与 Q 的对应关系为：

$$
Q_i=Q_1+(i-1)\Delta Q
$$

因此拟合区间填写 `1 951`，而不是物理 Q 值 `1.00 20.00`。实际索引依据转换输出中的点数、起点和步长确定，权重依据拟合方案设置。实空间拟合索引依据 RMC 的内部 r 网格确定。

## 5. 输出日志

| 日志 | 含义 |
| --- | --- |
| `WRITTEN` | 已生成输出文件 |
| `UNCHANGED` | 已有文件与本次结果一致 |
| `auto linear interpolation` | 已自动进行等间距插值 |
| `nonuniform grid` | 严格模式下检测到非等间距数据 |
| `large input gap` | 检测到缺测区间；检查原数据或指定 `--allow-gaps` |
| `output collision` | 输出文件名冲突；使用分目录输出 |
| `exists with different contents` | 已有结果不同；使用 `--force` 或更换输出目录 |
| `max \|(S-1)-(F/Q)\|` | 同名 `.sq` 与 `.fq` 的数值一致性检查 |
| `exceeds PDFgetX3 Fourier qmax` | 转换后的 Q 上限超过原 PDF Fourier 上限 |

输出日志中的 `n`、`range`、`step` 分别表示数据点数、实际范围和采样间隔。

## 6. 参考资料

- [PDFgetX3：输出文件定义](https://www.diffpy.org/doc/pdfgetx3/files)
- [PDFgetX3：参数说明](https://www.diffpy.org/doc/pdfgetx3/options.html)
- [RMCProfile User Manual](https://rmcprofile.ornl.gov/wp-content/uploads/2023/11/rmcprofilemanual.pdf)
- [RMCProfile：数据预处理](https://rmcprofile.ornl.gov/data-pre-processing-for-rmcprofile/)
- Juhás, P. et al. *Journal of Applied Crystallography* **46**, 560–566 (2013). [DOI: 10.1107/S0021889813005190](https://doi.org/10.1107/S0021889813005190)
