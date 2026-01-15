% MATLAB版 PRI 主分选演示脚本
% 功能：生成信号并调用主函数
% 映射：
%   - 信号生成（TOA叠加+抖动）：SignalSorting/src/radiator.cpp:119, 137
%   - 算法选择与流水线：SignalSortingSimulator/worker.cpp:565-581, 629-639
%   - PRI变换主分选：SignalSorting/src/prianalysis.cpp:643（常规），759（抖动改进）

% 分选参数（与原项目 PRIAnalysisParameter 对齐）
para = priParams(10,5000,'alpha',0.5,'beta',0.5,'gamma',0.5,'epsilon',0.1,'k',500,'jitterProcess',true);
% PRI参数：范围10~5000，α/β/γ=0.5，抖动ε=0.1，k=500(箱宽约10us)，启用抖动增强

% 两路信号配置
N1 = 80; N2 = 70;           % 各路脉冲数
pri1 = 1000; pri2 = 1500;   % 各路PRI
start1 = 0; start2 = 10000; % 起始到达时间
jit1 = 0.05; jit2 = 0.05;    % PRI抖动比例
mt1 = 1; mt2 = 1;           % 调制类型
az1 = 10; az2 = 20;         % 方位角
pit1 = 3; pit2 = 4;         % 俯仰角
pw1 = 2; pw2 = 2.5;         % 脉宽
cf1 = 2000; cf2 = 2100;     % 载频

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
toa = start1;
for i=1:N1
    toa = toa + pri1*(1 + (rand-0.5)*2*jit1);      % TOA按PRI叠加并加入抖动
    S(end+1,:) = [toa mt1 az1 pit1 pw1 cf1 i];
end
toa = start2;
for i=1:N2
    toa = toa + pri2*(1 + (rand-0.5)*2*jit2);
    S(end+1,:) = [toa mt2 az2 pit2 pw2 cf2 N1+i];
end

% 运行PRI主分选（可选 'SDIF' 或 'PRITRANSFORM'）
R = sortPRI(S,'SDIF',para);
% R = sortPRI(S,'PRITRANSFORM',para);

%下面都是输出分选结果---------------------------------------------------------------------
disp(['分选出的辐射源数量: ', num2str(numel(R))]);

% --- 性能指标计算 ---
totalPulses = N1 + N2;
correctCount = 0;
falseCount = 0;
sortedIDs = [];

% 定义真值归属函数
getTrueLabel = @(id) (id > N1) + 1; % 1 for GT1, 2 for GT2

fprintf('\n--- 分选性能统计 ---\n');
for i = 1:numel(R)
    % 获取当前簇的所有脉冲ID
    clusterSigs = R{i}.signalVector;
    clusterIDs = arrayfun(@(s) s.signalID, clusterSigs);
    sortedIDs = [sortedIDs; clusterIDs(:)];

    % 统计该簇中各真值源的脉冲数
    count1 = sum(clusterIDs <= N1);
    count2 = sum(clusterIDs > N1);

    % 判定主成分（多数投票）
    if count1 >= count2
        mainLabel = 1;
        correct = count1;
        false_ = count2;
        labelStr = 'Signal 1';
    else
        mainLabel = 2;
        correct = count2;
        false_ = count1;
        labelStr = 'Signal 2';
    end

    correctCount = correctCount + correct;
    falseCount = falseCount + false_;

    fprintf('Result %d: Pred=%s, Pulses=%d, Correct=%d, False=%d, PRI=%.1f\n', ...
        i, labelStr, numel(clusterIDs), correct, false_, R{i}.pris(1));
end

missCount = totalPulses - numel(sortedIDs);
accuracy = correctCount / totalPulses * 100;
errorRate = falseCount / totalPulses * 100; % 增批率/误分率
missRate = missCount / totalPulses * 100;   % 漏批率

fprintf('\n=== 总体指标 ===\n');
fprintf('总脉冲数: %d\n', totalPulses);
fprintf('正确分选数: %d\n', correctCount);
fprintf('误分选数(增批): %d\n', falseCount);
fprintf('漏分选数(漏批): %d\n', missCount);
fprintf('----------------\n');
fprintf('准确率: %.2f%%\n', accuracy);
fprintf('增批率: %.2f%%\n', errorRate);
fprintf('漏批率: %.2f%%\n', missRate);
