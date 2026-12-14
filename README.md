# PDFgetX3 → RMCProfile

**版本：2.0.0｜通用 X-ray 总散射数据转换工具**

将标准 PDFgetX3 输出的 `.sq`、`.fq`、`.gr` 转换为 RMCProfile 6.7.9 X-ray 工作流使用的传统两列文本格式。适用于不同化学组成、晶体/非晶材料、温度、仪器和实验 Q 范围，不包含任何特定样品的晶胞、距离约束或权重。

**环境：** Python 3.8+，仅使用标准库。Windows、Linux、macOS 均可按同一方式调用；本版回归测试在 Linux 上执行。

> 适用前提：输入确实为标准 PDFgetX3 的 X-ray 输出，并采用其通常的 $\langle f\rangle^2$ 归一化。不能仅根据后缀判断其他软件生成的文件是否满足此定义。当前工具不支持中子/电子散射的归一化转换，不处理原始 `.iq` 或衍射强度文件，不自动生成 RMC 结构模型及 `.dat`。

## 1. 快速开始

将脚本放在数据目录中，在 PowerShell、CMD 或终端运行：

```bash
python pdfgetx3_to_RMCProfile.py .
```

默认读取当前目录下的 `.sq`、`.fq`、`.gr`，在每个源文件所在目录下生成 `RMC_converted/`。不会修改源文件。

例如，目录中有 `sample.sq`、`sample.fq`、`sample.gr`，输出为：

```text
RMC_converted/
    sample_fromSQ_RMC.fq
    sample_fromFQ_RMC.fq
    sample_as_Dr_RMC.dr
```

如果同时有同一次处理产生的 `.sq` 和 `.fq`，任选其中一条转换路径供 RMC 拟合即可。优先使用 `.sq` 可以避免除以很小的 Q 放大误差；两条路径不是两套独立实验。

指定可靠的 Q 范围及统一网格（下列数值只是示例，不是默认值）：

```bash
python pdfgetx3_to_RMCProfile.py sample.sq --qmin 1 --qmax 20 --dq 0.02
```

批量扫描多个子目录并记录每个输入与输出的实际网格：

```bash
python pdfgetx3_to_RMCProfile.py . --recursive --report conversion_report.json
```

查看所有参数：

```bash
python pdfgetx3_to_RMCProfile.py --help
```

## 2. 为什么必须转换：同名函数的物理定义不同

### 2.1 倒空间 S(Q)、F(Q)

对于标准 X-ray PDFgetX3 约定，令 $I_c(Q)$ 为经校正并归一到相应标度的相干散射强度，$c_i$ 为原子分数，$f_i(Q)$ 为原子散射因子。忽略书写中的复数散射因子细节，通常有：

$$
\langle f\rangle=\sum_i c_i f_i,\qquad
\langle f^2\rangle=\sum_i c_i f_i^2
$$

$$
S_{\mathrm{PDF}}(Q)-1=\frac{I_c(Q)-\langle f^2\rangle}{\langle f\rangle^2}
$$

PDFgetX3 输出的 reduced structure function 定义为：

$$
F_{\mathrm{PDF}}(Q)=Q[S_{\mathrm{PDF}}(Q)-1]
$$

RMCProfile 6.7.9 的 X-ray `F(Q)` 输入没有这个额外的 Q 因子。在显式选择相同 X-ray 归一化时：

$$
F_{\mathrm{X,RMC}}(Q)=S_{\mathrm{PDF}}(Q)-1=\frac{F_{\mathrm{PDF}}(Q)}{Q},\quad Q>0
$$

| 数据来源 | 纵坐标的含义 | 单位 | 本脚本如何处理 |
|---|---|---|---|
| PDFgetX3 `.iq` | 背景处理后的 $I(Q)$ | 取决于实验 | 不支持 |
| PDFgetX3 `.sq` | $S_{\mathrm{PDF}}(Q)$，高 Q 基线通常为 1 | 无量纲 | 减 1 |
| PDFgetX3 `.fq` | $Q[S_{\mathrm{PDF}}(Q)-1]$ | Å⁻¹ | 除以 Q |
| RMC X-ray `.fq` | $S_{\mathrm{PDF}}(Q)-1$，采用本工具约定 | 无量纲 | 输出目标 |

例：$Q=5$ Å⁻¹，$S(Q)=1.30$。则 PDFgetX3 `.sq` 中为 1.30，PDFgetX3 `.fq` 中为 1.50，而本脚本生成的 RMC `.fq` 中为 0.30。

**不要将原始 PDFgetX3 `.fq` 直接输入 RMC 的 X-ray `F(Q)` 数据块，也不要对已转换的 `.fq` 再除以 Q。** 误乘 Q 会改变整个倒空间范围内的相对权重，不能用单个常数 scale 普遍修复。

### 2.2 X-ray 归一化：`<f>^2` 与 `<f^2>`

RMCProfile 6.7.9 支持两种 X-ray 归一化方式：

```text
> NORMALIZATION_TYPE :: <f>^2
```

```text
> NORMALIZATION_TYPE :: <f^2>
```

前者是平均散射因子的平方，后者是散射因子平方的平均。在一般多组分材料中，两者不相等，而且比值通常依赖 Q。

**本工具固定输出标准 PDFgetX3 对应的 `<f>^2` 约定。因此应在 RMC 的 X-ray 数据块中显式设置 `NORMALIZATION_TYPE :: <f>^2`。** RMCProfile v6.7.9 手册指出，省略此项时默认采用 `<f^2>`。不要把默认值误认为与 PDFgetX3 一致。

假如其他流程确实需要 `<f^2>` 约定，则必须使用实际组成及匹配的 Q 依赖散射因子计算：

$$
F_{\langle f^2\rangle}(Q)=F_{\langle f\rangle^2}(Q)\frac{\langle f(Q)\rangle^2}{\langle f^2(Q)\rangle}
$$

这是在同一分子强度定义和散射因子模型下的换算关系，不是本脚本当前执行的操作。切换归一化后，应从转换后的倒空间重新进行 Fourier 变换，而不是用一个常数直接缩放旧 `.gr`。异常散射、不同散射因子模型或非标准数据处理时还要单独核实相应定义。

### 2.3 实空间 G(r)、D(r)、g(r)

PDFgetX3 `.gr` 是 reduced PDF（不计额外窗函数时）：

$$
G_{\mathrm{PDF}}(r)=\frac{2}{\pi}\int_{Q_{\min}}^{Q_{\max}} F_{\mathrm{PDF}}(Q)\sin(Qr)\,dQ
$$

在匹配的 X-ray 归一化及 Fourier 条件下，RMC 的 D 型函数对应：

$$
D_{\mathrm{X,RMC}}(r)=\frac{2}{\pi}\int_{Q_{\min}}^{Q_{\max}} QF_{\mathrm{X,RMC}}(Q)\sin(Qr)\,dQ
$$

因此，理论上在两者使用相同 Q 范围、窗函数、归一化及数值积分条件时，$D_{\mathrm{X,RMC}}(r)=G_{\mathrm{PDF}}(r)$。

| 函数 | 含义 | 与本脚本关系 |
|---|---|---|
| PDFgetX3 `G(r)` | Reduced PDF，Å⁻² | `.gr` 输入 |
| RMC X-ray `D(r)` | 含 r 因子的 D 型函数 | `_as_Dr_RMC.dr` 对应的数值类型；须核对 X-ray 绝对标度 |
| RMC `G(r)` | 手册中另一种定义，不是 PDFgetX3 的同名 reduced PDF | 不直接输出此类型 |
| RMC partial `g_ij(r)` | 指定原子对的径向分布函数，通常无量纲 | 由 RMC 原子构型计算，不是实验总 PDF |

RMC 手册 §4.3 的中子函数约定中，$D(r)=4\pi r\rho_0G(r)$。其中严格定义的 `D(r) normalised` 还包含数密度及散射权重归一化，低 r 理想极限为 $-r$。这与 PDFgetX3 reduced PDF 不同，不可因为名称带有 “normalised” 就选用该数据类型。

新版脚本明确将 `.gr` 称为 **D-type reduced PDF**，不再使用旧版容易误解的 `D_norm(r)` 名称。转换 `.gr` 时仅复制（必要时插值）原有纵坐标，不额外乘除 $r$ 或 $4\pi\rho_0$，也不重新 Fourier 变换。

对于通常的单一/适当加权的径向分布，可写作 $G_{\mathrm{PDF}}(r)=4\pi r\rho_0[g(r)-1]$。多元素 X-ray 数据中的散射权重具有 Q 依赖性，不能直接将某条 partial RDF 等同于实验总 PDF。

**推荐工作流：** 优先使用转换后的 `.fq` 配合 `XRAY_RECIPROCAL_SPACE_DATA` 和 `REAL_SPACE_FIT`，由 RMC 内部计算实空间曲线。`.dr` 用于检查、绘图或经验证的直接 X-ray 实空间接口。v6.7.9 手册对独立 `XRAY_REAL_SPACE_DATA` 接口有测试充分性提示，不保证所有直接输入场景均可靠。

## 3. PDFgetX3、转换脚本、RMCProfile 三者的参数区别

三个阶段不能混为一谈：PDFgetX3 决定如何把实验强度处理为总散射函数；本脚本改变数据表达和采样；RMC 决定模型如何拟合数据。

### 3.1 PDFgetX3：实验数据处理参数

| 参数 | 单位 | 物理含义 / 注意事项 |
|---|---|---|
| `composition` | — | 实际化学组成，用于散射归一化；RMC 模型的原子分数也应与样品一致 |
| `wavelength` | Å | X-ray 波长；输入为 2θ 时用于 $Q=4\pi\sin\theta/\lambda$ |
| `dataformat` | — | 原始横坐标类型，例如 `twotheta`、`QA`、`Qnm`；本脚本输入的输出文件已使用 Å⁻¹ 或 Å |
| `backgroundfile` / `bgscale` | — | 背景文件和扣除比例；不能用 RMC 的 scale/offset 代替物理背景处理 |
| `qmaxinst` | Å⁻¹ | 可信输入强度的高 Q 上界，也是校正多项式的上限 |
| `qmin` | Å⁻¹ | 生成 PDF 的 Fourier 低 Q 截止，也可能影响前端 Q 裁剪 |
| `qmax` | Å⁻¹ | 生成 PDF 的 Fourier 高 Q 截止，不一定等于 `.sq/.fq` 最后一个 Q |
| `rpoly` | Å | 约束 S(Q)/F(Q) 校正多项式的频率；近似决定短 r 可靠性，过大可能去除真实结构信息 |
| `rmin` / `rmax` | Å | 计算并输出 `.gr` 的实空间范围 |
| `rstep` | Å | `.gr` 的 r 采样间隔，不等同于物理空间分辨率 |
| `outputtypes` | — | 选择输出 `iq,sq,fq,gr` 中哪些数据 |

例如：`qmaxinst=25`、`qmax=20` 表示可以使用至 25 Å⁻¹ 的可信强度进行相应校正，但生成 `.gr` 的 Fourier 上限为 20 Å⁻¹。转换脚本默认读取 `.sq/.fq` 的实际范围，而不自动将其截断在文件头的 `qmax`。

改变 `rpoly`、背景、组分、波长等参数，应该重新执行 PDFgetX3；不能通过转换脚本或 RMC 拟合补做原始校正。

### 3.2 转换脚本：文件与数据网格参数

| 参数 | 默认值 / 行为 | 作用 |
|---|---|---|
| `inputs` | 必填 | 一个或多个文件、目录、通配符 |
| `-o`, `--outdir` | 每个源目录下的 `RMC_converted` | 统一输出目录（平铺）；不同目录下同名输出会报错 |
| `--qmin`, `--qmax` | 源数据有效正 Q 范围 | 选择倒空间输出范围（Å⁻¹） |
| `--dq` | 自动推断 | 指定倒空间等间距步长（Å⁻¹），显式线性插值 |
| `--rmin`, `--rmax` | 源 `.gr` 实际范围 | 选择实空间输出范围（Å） |
| `--dr` | 自动推断 | 指定实空间等间距步长（Å），显式线性插值 |
| `--strict-grid` | 关闭 | 禁止自动插值；如明确给了 `--dq/--dr`，仍允许显式插值 |
| `--allow-gaps` | 关闭 | 明确允许跨大缺测区间插值；通常不建议启用 |
| `--recursive` | 关闭 | 递归扫描目录，支持 `**` 通配符 |
| `--force` | 关闭 | 覆盖内容不同的旧输出；源数据不会被覆盖 |
| `--report` | 不生成 | 指定 JSON 审计报告的文件路径，记录数据定义、实际网格及校验信息 |
| `--version` | — | 显示版本 |
| `--help` | — | 显示帮助 |

Q 参数只作用于 `.sq/.fq`，r 参数只作用于 `.gr`。这里的 `--qmin/--qmax` 与 PDFgetX3 同名参数不同：它们仅选择已经校正的输出数据范围，不重新处理原始强度或重新生成 `.gr`。

新版先完成物理函数转换，再进行插值：`.sq → S−1 → 重采样`，`.fq → F/Q → 重采样`。对于相同源 Q 网格且定义一致的 `.sq/.fq`，在共同目标网格上两者应在数值精度内一致。旧版先插值 F 再除 Q，在低 Q 或曲线弯曲区域可能引入额外差异。

自动模式保留本来已等间距的数据；否则按选中区间的相邻步长中位数重新采样。未指定步长时只使用区间中的实际采样点确定端点；显式步长模式从要求的下界开始（必要时裁剪到测量边界）。终点可能略小于请求的上限，以保证等间距。不外推；若所指定端点超出实际数据不到约半个原始中位数步长，则裁剪并提示，否则报错。

当所选范围内存在大于源中位数步长 1.75 倍的间隔时，默认拒绝跨缺测区间插值，即使指定了 `--dq/--dr` 也一样。只有显式 `--allow-gaps` 才允许继续。这个阈值是数据质量保护规则，不是仪器物理参数。

### 3.3 RMCProfile：结构拟合参数

以下对应 RMCProfile 6.7.9；不属于本脚本的命令行选项。

| RMC `.dat` 参数 | 作用 | 与前两个阶段的关系 |
|---|---|---|
| `XRAY_RECIPROCAL_SPACE_DATA` | X-ray 倒空间数据块 | 使用转换后的 `.fq` |
| `FILENAME` | 输入数据文件名 | 指向转换结果，不是原始 PDFgetX3 `.fq` |
| `DATA_TYPE` / `FIT_TYPE` | 输入/拟合函数的类型 | 此 X-ray 倒空间接口采用 `F(Q)` |
| `NORMALIZATION_TYPE` | X-ray 散射因子归一化 | 本脚本标准输出须设 `<f>^2` |
| `RECIPROCAL_SPACE_FIT` | 倒空间拟合起止**点索引**及分段数 | 不是物理 Q 值、步长或 `qmaxinst` |
| `RECIPROCAL_SPACE_PARAMETERS` | 每段起止点索引及权重 | 第三个数是该段的权重参数 |
| `REAL_SPACE_FIT` | 内部 Fourier 变换后的实空间拟合起止索引及分段数 | 不需要另输入同源 `.gr` |
| `REAL_SPACE_PARAMETERS` | 每段实空间起止索引及权重参数 | 不等于 `rmin/rmax/rstep` |
| `R_SPACING` | RMC 原子对直方图的实空间采样间隔（Å） | 与 PDFgetX3 `rstep`、转换 `--dr` 是不同层级的设置 |
| `QMIN` / `QMAX` / `QSTEP` | 独立 `XRAY_REAL_SPACE_DATA` 块中暂时倒空间变换的 Q 范围及采样 | 若使用直接实空间接口，应核对原 `.gr` 的 Fourier 条件；不是通用顶层关键字 |
| `NUMBER_DENSITY` | 实际原子数密度 $\rho_0=N/V$（Å⁻³） | 由模型和晶胞决定；脚本不从实验文件猜测 |
| `MAXIMUM_MOVES` | 各元素试探移动的最大距离（Å） | 不等于真实热振动振幅或 PDF 网格间隔 |
| `MINIMUM_DISTANCES` | 最短允许原子间距 | 构型硬约束，不是拟合 `rmin` 或 PDFgetX3 `rpoly` |
| `DISTANCE_WINDOW` | 对选定邻居对的距离范围约束 | `MNDIST/MXDIST` 不是数据的 r 截止 |
| `LEFT_TAILS` / `RIGHT_TAILS` | 对指定 partial RDF 的峰尾限制 | 约束构型搜索；不属于实验数据处理 |
| `WEIGHT_OPTIMIZATION` | 启用自动权重优化 | 与 PDFgetX3 强度校正无关 |
| `FITTED_SCALE` / `FITTED_OFFSET` | 允许调整拟合比例或常数偏移 | 不能普遍修复错误的 Q 因子或 Q 依赖归一化 |
| `CONVOLVE` | 相关有限尺寸/截断效应的 sinc 卷积处理 | 不是 PDFgetX3 `rpoly` 或 `qmaxinst`；须按照实际模型与手册决定 |
| `TEMPERATURE` | 样品温度标记 | 改变它不自动生成相应温度结构；若使用额外势能项，另查温度相关设置 |
| `TIME_LIMIT` | RMC 计算时间上限 | 是运行时间，不是 MD 物理时间 |

**点索引示例：** 如果输出 Q 从 1.00 到 20.00 Å⁻¹，步长 0.02 Å⁻¹，共 951 个点，第 $i$ 个数据点为 $Q_i=1.00+(i-1)\times0.02$。全区间的倒空间起止索引可写 1 和 951，而不是 1.00 和 20.00。

```text
XRAY_RECIPROCAL_SPACE_DATA ::
  > FILENAME :: sample_fromSQ_RMC.fq
  > DATA_TYPE :: F(Q)
  > FIT_TYPE :: F(Q)
  > NORMALIZATION_TYPE :: <f>^2
  > RECIPROCAL_SPACE_FIT :: 1 951 1
  > RECIPROCAL_SPACE_PARAMETERS :: 1 951 1.0
```

这只是上述假设网格的一段示例，不是完整 `.dat` 文件；权重 1.0 仅为语法示例，不是跨材料推荐值。真实起止索引应依据脚本输出点数和 RMC 日志重新确定。实空间索引需要依据 RMC 内部 r 网格及程序使用的索引方式核对，不可直接套用 PDFgetX3 `.gr` 的行号。可按需添加 `REAL_SPACE_FIT` 和 `REAL_SPACE_PARAMETERS`。

RMC 的 `F(Q)` 与其内部 Fourier 得到的 `D(r)` 来自同一份实验数据。可以利用不同区间改善拟合，但不能把两者当作独立实验重复验证。

## 4. 常用操作

```bash
# 转换单个文件
python pdfgetx3_to_RMCProfile.py sample.fq

# 同时转换多个文件，检查同名 sq 与 fq 的一致性
python pdfgetx3_to_RMCProfile.py sample.sq sample.fq sample.gr

# 裁剪并统一倒空间网格
python pdfgetx3_to_RMCProfile.py sample.sq --qmin 0.8 --qmax 18 --dq 0.01

# 只转换实空间参考数据
python pdfgetx3_to_RMCProfile.py sample.gr --rmin 1.5 --rmax 30 --dr 0.02

# 多子目录批量处理，避免同名数据互相覆盖
python pdfgetx3_to_RMCProfile.py datasets --recursive --report audit.json

# 指定独立输出目录
python pdfgetx3_to_RMCProfile.py sample.sq -o output

# 检查是否需要自动插值
python pdfgetx3_to_RMCProfile.py sample.sq --strict-grid

# 参数变化后明确覆盖旧结果
python pdfgetx3_to_RMCProfile.py sample.sq --qmin 0.8 --qmax 18 --dq 0.01 --force
```

命令中的数值均为示例。实际 Q/r 选择依据仪器、样品、校正和拟合目标确定。Windows 路径含空格时用引号括住；脚本支持中文路径和文件名，RMC 两列表头仍采用 ASCII 文本（非 ASCII 文件名转义记录）。RMC 可执行程序本身对中文路径的兼容性需要另行验证。

## 5. 输出、校验与常见问题

传统 RMC 两列文件示意：

```text
3
X-ray F(Q)=S(Q)-1; NORMALIZATION_TYPE=<f>^2; source: sample.sq
1 2.0000000000000000e-01
1.02 2.5000000000000000e-01
1.04 3.0000000000000000e-01
```

第一行是数据点数，第二行是说明文字，后续为等间距的两列数值。实际输出使用足够的数字精度，并核查写出后的网格表示。

| 日志 | 含义 / 处理 |
|---|---|
| `WRITTEN` | 新输出已写出；检查 `n / range / step` |
| `UNCHANGED` | 计算结果与已有文件逐字节相同，安全跳过 |
| `exists with different contents` | 原有输出与本次结果不同；使用新目录或明确 `--force` |
| `SKIP generated RMC filename` / `likely RMC format` | 防止对已经转换的文件二次减 1 / 除 Q；检测不是所有可能格式的绝对证明 |
| `auto linear interpolation` | 自动规则化网格；查看步长及实际端点 |
| `nonuniform grid` | 严格模式拒绝自动插值 |
| `large input gap` | 检查缺测或损坏行，不应默认插值填补 |
| `output collision` | 同名文件将写到同一路径；使用默认分目录输出 |
| `exceeds PDFgetX3 Fourier qmax` | 输出倒空间上限超过源文件头的 Fourier 上限；若希望与 `.gr` 对照，显式选择共同 Q 区间 |
| `max |(S-1)-(F/Q)|` | 同目录、同名 `.sq/.fq` 的重叠 Q 区间定义一致性检查；最大绝对差超过 0.001 发出警告，不阻止写出 |
| `F/Q at very small Q` | 很小 Q 处除法可能放大噪声，按实验质量提高 Qmin |
| `NaN or infinity` / `axis is not strictly increasing` | 输入异常；修复原文件，不要仅跳过异常行 |
| `failure(s)` | 检查所有失败，退出码非零表示至少一项失败 |

若启用 `--report`，JSON 中记录识别到的 PDFgetX3 文件头参数、源文件 SHA-256、输出 SHA-256、实际点数和端点、步长、重采样状态及 `.sq/.fq` 一致性检查。报告中识别到的文件头参数只是来源记录，不自动参与转换。不同运行的报告内容可能不同，已有报告不一致时也需要新文件名或 `--force`。

## 6. 通用拟合注意事项

1. 先判断实验数据的函数定义、化学组成、Q 单位和归一化，再转换。仅改文件后缀不能完成物理转换。
2. 对不同温度、压力或其他条件的数据做定量比较时，应选择共同可靠的 Q 范围、可比的网格及 Fourier 处理方式。不能以插值代替实验信息，或者把步长误当分辨率。
3. 实空间分辨率大致受 $\pi/Q_{\max}$ 限制；增加输出网格密度不会恢复未测量的高 Q 信息。
4. 改变输出 Q 范围后，若还需对应的实空间 PDF，应重新计算 Fourier 变换。本脚本不会同步重算已有 `.gr`。
5. 根据每个样品的真实组成、晶胞、数密度、散射因子、仪器分辨率和结构模型配置 RMC；不要从其他样品直接复制距离约束或权重。
6. 若采用显式 `.xray` 文件，核对其适用性及元素顺序；本脚本不生成、不修改 `.xray` 文件或 form-factor 列。
7. PDFgetX3 的校正、函数定义转换与绝对强度标定是不同问题。即使 `.sq` 与 `.fq` 数学一致，也不证明实验背景、吸收、散射归一化或绝对标度已经正确。
8. 建议在正式长时间拟合前运行短测试，确认 RMC 日志实际使用的归一化、网格、索引、数据范围及模型对应关系。

## 7. 版本变化和验证范围

相对原始脚本，新版：

- 去除特定材料、温度及历史拟合的描述；保留三条转换路径和原有输出文件后缀。
- 先转换物理纵坐标再插值，改善两种倒空间输入路径的一致性。
- `.gr` 不再误标为严格意义的 `D_norm(r)`；明确 X-ray `<f>^2` 归一化约定。
- 显式步长也执行缺测检查；新增 `--allow-gaps` 作为明确的放行选项。
- 支持中文文件名、递归扫描、按源目录分开输出、同名冲突检查和可选审计报告。
- 已存在且内容不同的结果不再静默跳过；原子式写入避免留下部分写出的最终文件。
- 支持 Fortran D 指数，检查有限数值、严格递增网格、输出精度，防止典型传统 RMC 文件重复转换。

**验证：** `test_converter.py` 使用人工构造的标准 X-ray `.sq/.fq/.gr` 数据，覆盖 10 项回归测试，包括三类公式、相同目标网格、一致性、自动/严格网格、缺测保护、中文路径、旧输出、多目录、非正 Q、异常输入及文件头提示。运行方法：

```bash
python test_converter.py
```

这些测试验证的是数据转换和文件处理逻辑，不代表已经在所有 RMCProfile 版本、仪器和样品上完成实际拟合或绝对强度标定。当前未实跑 RMCProfile 引擎进行端到端验证。输入误差列及额外列不会传递；非标准归一化和中子/电子数据需另建转换流程。

## 8. 参考资料

- [PDFgetX3 官方文档：输出文件定义](https://www.diffpy.org/doc/pdfgetx3/files)
- [PDFgetX3 官方文档：参数选项](https://www.diffpy.org/doc/pdfgetx3/options.html)
- [PDFgetX3 官方教程](https://www.diffpy.org/doc/pdfgetx3/tutorial.html)
- Juhás, P. et al., J. Appl. Cryst. 46, 560–566 (2013), [DOI: 10.1107/S0021889813005190](https://doi.org/10.1107/S0021889813005190)。
- [RMCProfile User Manual v6.7.9](https://rmcprofile.ornl.gov/wp-content/uploads/2023/11/rmcprofilemanual.pdf)：§4.1 X-ray 数据块与归一化（印刷页 61–65），§4.3 散射函数与 PDF 定义（印刷页 69–73）；其中中子 `normalised` 函数的约定不能直接移用于 X-ray 接口。
- [RMCProfile 官方数据预处理说明](https://rmcprofile.ornl.gov/data-pre-processing-for-rmcprofile/)：函数命名、等间距采样及绝对标度检查。
