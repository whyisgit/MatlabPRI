% MATLAB版 PRI 主分选演示脚本
% 功能：生成信号并调用主函数
% 映射：
%   - 信号生成（TOA叠加+抖动）：SignalSorting/src/radiator.cpp:119, 137
%   - 算法选择与流水线：SignalSortingSimulator/worker.cpp:565-581, 629-639
%   - PRI变换主分选：SignalSorting/src/prianalysis.cpp:643（常规），759（抖动改进）

% 分选参数（与原项目 PRIAnalysisParameter 对齐）
para = priParams(0,5000,'alpha',0.1,'beta',0.3,'gamma',0.5,'epsilon',0.04,'k',100,'jitterProcess',true);
% PRI参数：范围10~5000，α/β/γ=0.5，抖动ε=0.1，k=0自动箱数，启用抖动增强

% 五路信号配置
N = [80, 70, 60, 50, 40];       % 各路脉冲数
% N = [800, 700, 600, 500, 400];
pri = [300, 800, 1000, 1700, 2000]; % 各路PRI
startT = [8030, 2070, 0, 10010, 5060]; % 起始到达时间
% jit = [0.05, 0.01, 0.03, 0.02, 0.04]; % PRI抖动比例
% jit = [0.05, 0.05, 0.05, 0.05, 0.05];
% jit = [0.03, 0.03, 0.03, 0.03, 0.03];
jit = [0.04, 0.04, 0.04, 0.04, 0.04];
% jit = [0.1, 0.1, 0.1, 0.1, 0.1];
% jit = [0.01, 0.01, 0.01, 0.01, 0.01];
% jit = [0, 0, 0, 0, 0];
mt = [1, 1, 1, 1, 1];           % 调制类型
az = [10, 10, 10, 10, 10];      % 方位角
pit = [30, 30, 30, 30, 30];     % 俯仰角
pw = [2, 2.5, 3, 1.5, 4];       % 脉宽
cf = [2000, 2100, 2200, 1900, 2300]; % 载频

% 构造信号矩阵：列含义 [toa, mt, azimuth, pitch, pw, cf, signalID]
% 说明：
%   - toa：到达时间（单位：秒）
%   - mt：调制类型（1：矩形，2：三角）
%   - azimuth：方位角（单位：度）
%   - pitch：俯仰角（单位：度）
%   - pw：脉宽（单位：秒）
%   - cf：载频（单位：MHz）
%   - signalID：信号ID（用于后续结果匹配）
S = [];
currentID = 0;
% 记录每个信号的ID范围，用于后续验证
idRanges = zeros(5, 2);

for k = 1:5
    toa = startT(k);
    startID = currentID + 1;
    for i = 1:N(k)
        toa = toa + pri(k)*(1 + (rand-0.5)*2*jit(k));      % TOA按PRI叠加并加入抖动
        currentID = currentID + 1;
        S(end+1,:) = [toa mt(k) az(k) pit(k) pw(k) cf(k) currentID];
    end
    idRanges(k, :) = [startID, currentID];
end

% 运行PRI主分选（可选 'SDIF' 或 'PRITRANSFORM'）
R = sortPRI(S,'SDIF',para);
% R = sortPRI(S,'PRITRANSFORM',para);

%下面都是输出分选结果
disp(['分选出的辐射源数量: ', num2str(numel(R))]);

% --- 性能指标计算 ---
totalPulses = sum(N);
correctCount = 0;
falseCount = 0;
sortedIDs = [];

fprintf('\n--- 分选性能统计 ---\n');
for i = 1:numel(R)
    % 获取当前簇的所有脉冲ID
    clusterSigs = R{i}.signalVector;
    % 从结构体数组中提取每个脉冲的 signalID 字段，形成 ID 数组
    clusterIDs = arrayfun(@(s) s.signalID, clusterSigs);
    % 将当前簇的 ID 拼接到总 ID 列表，用于后续计算漏分率
    sortedIDs = [sortedIDs; clusterIDs(:)];

    % 统计该簇中各真值源的脉冲数
    counts = zeros(1, 5);
    for k = 1:5
        % 统计属于第 k 个辐射源的脉冲个数（根据 ID 范围判断）
        counts(k) = sum(clusterIDs >= idRanges(k,1) & clusterIDs <= idRanges(k,2));
    end

    % 判定主成分（多数投票）
    % 找出当前簇中占比最大的信号源作为“预测结果”
    [maxCount, mainLabel] = max(counts);
    correct = maxCount; % 该簇中预测正确的脉冲数
    false_ = sum(counts) - maxCount; % 该簇中混入的其他信号脉冲数（误分）
    labelStr = sprintf('Signal %d', mainLabel);

    correctCount = correctCount + correct; % 累加总正确数
    falseCount = falseCount + false_; % 累加总误分数

    fprintf('Result %d: Pred=%s, Pulses=%d, Correct=%d, False=%d, PRI=%.1f\n', ...
        i, labelStr, numel(clusterIDs), correct, false_, R{i}.pris(1));

    % --- 诊断信息增强 ---
    if correct > 0
        % 计算该簇内的 ID 范围，判断是否只是原始信号的一个片段
        minID = min(clusterIDs);
        maxID = max(clusterIDs);

        % 计算该簇的时间跨度
        toas = arrayfun(@(s) s.toa, clusterSigs);
        timeSpan = max(toas) - min(toas);

        % 计算该簇内的瞬时 PRI 统计（如果脉冲数>1）
        if numel(toas) > 1
            diffs = diff(sort(toas));
            meanPri = mean(diffs);
            stdPri = std(diffs);
            fprintf('    [Diag] IDs: %d-%d | TimeSpan: %.0f | InnerPRI: %.1f(std=%.1f)\n', ...
                minID, maxID, timeSpan, meanPri, stdPri);
        else
            fprintf('    [Diag] IDs: %d-%d | TimeSpan: 0 | Single Pulse\n', minID, maxID);
        end
    end
end

missCount = totalPulses - numel(sortedIDs); % 计算漏分脉冲数（总脉冲 - 已分选脉冲）
accuracy = correctCount / totalPulses * 100;
errorRate = falseCount / totalPulses * 100; % 增批率/误分率
missRate = missCount / totalPulses * 100;   % 漏批率

fprintf('\n=== 总体指标 ===\n');
fprintf('总脉冲数: %d\n', totalPulses);
fprintf('正确分选数: %d\n', correctCount);
fprintf('误分选数(增批): %d\n', falseCount);
fprintf('漏分选数(漏批): %d\n', missCount);
%打印漏选id
if missCount > 0
    % 找出漏掉的ID
    allIDs = 1:totalPulses;
    missedIDs = setdiff(allIDs, sortedIDs);
    fprintf('    [Missed IDs]: %s\n', mat2str(missedIDs));

    % 分析漏掉的ID属于哪个信号源
    fprintf('    [Missed Analysis]:\n');
    for k = 1:5
        range = idRanges(k, :);
        missedInSource = missedIDs(missedIDs >= range(1) & missedIDs <= range(2));
        if ~isempty(missedInSource)
            fprintf('        Signal %d (PRI=%d): Missed %d pulses (IDs: %s)\n', ...
                k, pri(k), numel(missedInSource), mat2str(missedInSource));
        end
    end
end

fprintf('----------------\n');
fprintf('准确率: %.2f%%\n', accuracy);
fprintf('增批率: %.2f%%\n', errorRate);
fprintf('漏批率: %.2f%%\n', missRate);
