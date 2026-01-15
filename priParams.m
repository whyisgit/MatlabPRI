function para = priParams(minPRI,maxPRI,varargin)   % 构造PRI分析参数结构，支持名值对覆盖默认值
p = inputParser;                                    % 创建输入解析器
addParameter(p,'alpha',0.5);                        % 阈值时间项系数（常规/改进谱中的 alpha）
addParameter(p,'beta',0.5);                         % 阈值计数项系数（常规/改进谱中的 beta）
addParameter(p,'gamma',0.5);                        % 阈值噪声项系数（常规/改进谱中的 gamma）
addParameter(p,'epsilon',0.15);                     % 抖动比例基础值（改进谱的扩展带宽依据）
addParameter(p,'k',0);                              % 箱数（为0时按范围自动设置：每微秒20箱）
addParameter(p,'jitterProcess',true);               % 是否启用抖动增强处理
parse(p,varargin{:});                               % 解析名值对参数
para.minPRI = minPRI;                               % PRI下限
para.maxPRI = maxPRI;                               % PRI上限
para.alpha = p.Results.alpha;                       % 输出 alpha
para.beta = p.Results.beta;                         % 输出 beta
para.gamma = p.Results.gamma;                       % 输出 gamma
para.epsilon = p.Results.epsilon;                   % 输出 epsilon
para.k = p.Results.k;                               % 输出箱数 k
para.jitterProcess = p.Results.jitterProcess;       % 输出是否执行抖动增强

%inputParser: 解析名值对参数，支持覆盖默认值
%其中的函数：
%   - addParameter: 添加可解析的参数（名、默认值）
%   - parse: 解析输入参数，将结果存储在 Results 字段中
%其中的属性：
%   - Results: 解析后的参数值，以结构体形式存储，此属性只读，
%     Results 结构体的每个字段对应于输入解析器模式中一个参量的名称。parse 函数会填充 Results 属性。
