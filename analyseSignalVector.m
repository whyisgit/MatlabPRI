function res = analyseSignalVector(sig, radiatorType, pris, jitter)
% 功能：对分选出的脉冲簇进行参数统计和封装，生成辐射源描述结构体
% 输入：
%   sig: 脉冲结构体数组（分选出的同一辐射源脉冲）
%   radiatorType: 辐射源类型（目前默认为1）
%   pris: 估计出的PRI值（数组）
%   jitter: 抖动比例（0~1）
% 输出：
%   res: 包含统计结果的结构体（中值参数、特征集合等）

% --- 批量提取各脉冲参数 ---
mt = arrayfun(@(s) s.mt, sig);          % 调制类型 (Modulation Type)
az = arrayfun(@(s) s.azimuth, sig);     % 方位角 (Azimuth)
pit = arrayfun(@(s) s.pitch, sig);      % 俯仰角 (Pitch)
dope = arrayfun(@(s) s.dope, sig);      % 多普勒频率 (Doppler)
aoe = arrayfun(@(s) s.aoe, sig);        % 到达角误差 (Angle of Arrival Error)
pw = arrayfun(@(s) s.pw, sig);          % 脉宽 (Pulse Width)
cf = arrayfun(@(s) s.cf, sig);          % 载频 (Carrier Frequency)
ids = arrayfun(@(s) s.signalID, sig);   % 真实信号ID（用于验证）

% --- 统计主调制类型 (Majority Voting) ---
uMT = unique(mt);                       % 获取所有出现的调制类型
cnt = zeros(numel(uMT),1);
for i=1:numel(uMT)
    cnt(i) = sum(mt==uMT(i));           % 统计每种类型出现的次数
end
[~,k] = max(cnt);                       % 找出出现次数最多的索引
mtMajor = uMT(k);                       % 确定为主调制类型

% --- 统计角度参数 (中值滤波抗野值) ---
azSorted = sort(az);
pitSorted = sort(pit);
midx = ceil(numel(azSorted)/2);         % 计算中位数索引
azMedian = azSorted(midx);              % 方位角中值
pitMedian = pitSorted(midx);            % 俯仰角中值

% --- 统计射频参数 (去重集合) ---
pwSet = unique(roundn(pw,-1));          % 脉宽集合（保留1位小数后去重）
cfSet = unique(roundn(cf,1));           % 载频集合（保留10Hz精度后去重）

% --- 封装结果结构体 ---
res.signalVector = sig;                 % 原始脉冲序列
res.mt = mtMajor;                       % 主调制类型
res.azimuth = azMedian;                 % 方位角（中值）
res.pitch = pitMedian;                  % 俯仰角（中值）
res.dope = median(dope);                % 多普勒（中值）
res.aoe = median(aoe);                  % 角度误差（中值）
res.pws = pwSet;                        % 脉宽列表（可能包含捷变值）
res.cfs = cfSet;                        % 载频列表（可能包含捷变值）
res.pris = pris(:).';                   % PRI列表（转为行向量）
res.jitter = jitter;                    % 抖动比例
res.radiatorType = radiatorType;        % 辐射源类型标记
res.resultID = [];                      % 结果ID（预留字段）
