# MatlabPRI 说明与映射关系

**目标**
- 复现项目中的 PRI 主分选能力（SDIF、PRI 变换、抖动增强、参差处理），在 MATLAB 环境独立运行。

**环境与运行**
- 环境：`MATLAB R2018+`（或兼容 Octave，若需可调整）
- 运行示例：在 MATLAB 中执行 `MatlabPRI/demo.m`
- 主入口：`MatlabPRI/sortPRI.m`
  - 输入 `signalMatrix` 为 `N x 7` 矩阵：`[toa, mt, azimuth, pitch, pw, cf, signalID]`
  - 参数构造：`para = priParams(minPRI,maxPRI,'alpha',...,'beta',...,'gamma',...,'epsilon',...,'k',...,'jitterProcess',true|false)`
  - 方法选择：`'SDIF'` 或 `'PRITransform'`

**功能映射**
- SDIF 主分选
  - MATLAB：`MatlabPRI/sdif.m`
  - 原项目：`SignalSorting/src/prianalysis.cpp:520`
- PRI 变换主分选（含抖动改进）
  - MATLAB：`MatlabPRI/priTransform.m`
  - 原项目：`SignalSorting/src/prianalysis.cpp:643`（常规），`SignalSorting/src/prianalysis.cpp:759`（抖动改进）
- 抖动处理（递增抖动阈）
  - MATLAB：`MatlabPRI/jitterProcessor.m`
  - 原项目：`SignalSorting/src/prianalysis.cpp:440`
- 参差处理（多 PRI 阶梯/组变）
  - MATLAB：`MatlabPRI/unevenProcessor.m`
  - 原项目：`SignalSorting/src/prianalysis.cpp:912`
- 辐射源探测
  - MATLAB：`MatlabPRI/detectRadiator.m`
  - 原项目：`SignalSorting/src/prianalysis.cpp:267`
- 辐射源提取
  - MATLAB：`MatlabPRI/extractRadiator.m`
  - 原项目：`SignalSorting/src/prianalysis.cpp:325`
- PRI 估计
  - MATLAB：`MatlabPRI/estimatePRI.m`
  - 原项目：`SignalSorting/src/prianalysis.cpp:227`
- 分选结果生成（信号簇分析）
  - MATLAB：`MatlabPRI/analyseSignalVector.m`
  - 原项目：`SignalSorting/src/prianalysis.cpp:60`
- 参数结构
  - MATLAB：`MatlabPRI/priParams.m`（`alpha/beta/gamma/epsilon/k/jitterProcess`、`minPRI/maxPRI`）
  - 原项目：`SignalSorting/include/SignalSorting/prianalysis.hpp:200`（`PRIAnalysisParameter`）
- 集成入口
  - MATLAB：`MatlabPRI/sortPRI.m`（方法切换 + 参差后处理）
  - 原项目：`SignalSortingSimulator/worker.cpp:565-581`、`629-639`（算法选择并接参差）

**关键参数与常量**
- `PRITolerance = 0.5`：与原项目一致（参照 `SignalSorting/include/SignalSorting/prianalysis.hpp:48` 的容差）
- `doaTolerance = 1`：到达方向容差（探测与提取接口默认值一致）
- `jitter`：抖动量相对比例，抖动改进 PRI 变换与抖动处理均遵循原项目逻辑

**输入输出约定**
- 输入矩阵列含义：
  - `toa` 到达时间，`mt` 调制类型，`azimuth` 方位角，`pitch` 俯仰角，`pw` 脉宽，`cf` 载频，`signalID` 唯一编号
- 输出 `results`（元胞数组）元素字段：
  - `signalVector`、`pris`、`jitter`、`pws`、`cfs`、`azimuth`、`pitch`、`mt`、`radiatorType`
  - `radiatorType`：`1` 表示雷达，映射原项目 `RADAR`

**算法一致性说明**
- SDIF：级差直方统计 + 门限生成 + 准 PRI 序列搜索，对应 `C` 级差循环与事件流密度 `lambda` 判据。
- PRI 变换：谱图累积与阈值 `T` 判决；抖动改进使用 `epsilon/zeta0` 约束与移动参考点 `O(k)`，与原项目一致。
- 探测/提取：`std::remainder` 的等效在 MATLAB 使用移位取模 `mod(x + pri/2, pri) - pri/2` 表达，保持对称容差窗口。
- 参差处理：相同 PRI 的结果合并后执行谐波校验与阶梯求和一致性判断；与原项目一致。

**与原项目的差异点**
- 代码组织：MATLAB 以函数文件形式组织；原项目为 C++ 类/命名空间。
- 余数计算：C++ 使用 `std::remainder`；MATLAB 用等效的对称取模公式以保持阈窗对称。
- 结果标识：`resultID` 未实现自增计数；若需要可在 `analyseSignalVector.m` 补充。

**示例**
- 执行 `MatlabPRI/demo.m`：
  - 构造两路抖动固定 PRI 信号（`pri=1000/1500, jitter=0.05/0.1`），运行 PRI 变换主分选并打印结果数。

**参考定位**
- `SignalSorting/src/prianalysis.cpp:227`、`267`、`325`、`440`、`520`、`643`、`759`、`912`
- `SignalSorting/include/SignalSorting/prianalysis.hpp:48`、`200`
- `SignalSortingSimulator/worker.cpp:565-581`、`629-639`
