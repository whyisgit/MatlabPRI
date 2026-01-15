% MATLAB版 参差信号分选演示脚本
% 功能：生成两个不同的3参差信号并使用SDIF进行分选
% 验证 unevenProcessor 对参差信号的合并与识别能力

% 分选参数
para = priParams(0,1000,'alpha',0.1,'beta',0.3,'gamma',0.5,'epsilon',0.01,'k',100,'jitterProcess',false);
% 说明：参差信号通常抖动较小，这里设置 epsilon=0.01 (1%) 即可
% 注意：最大PRI需涵盖参差周期的总和 (Signal 2 Frame PRI = 7500)

% 构造参差序列
stagger1 = [100, 140, 150];
stagger2 = [100, 250, 300];

% 脉冲数量 (Frame数量 * 参差级数)
frames1 = 50;
frames2 = 40;
N1 = frames1 * 3;
N2 = frames2 * 3;

startT = [0, 230]; % 起始到达时间
jit = 0;         % 少量抖动

% 信号特征
mt = [1, 2];        % 调制类型区分
az = [10, 50];      % 方位角区分
pit = [30, 60];     % 俯仰角
pw = [2, 4];        % 脉宽
cf = [2000, 3000];  % 载频

% 构造信号矩阵
S = [];
currentID = 0;
idRanges = zeros(2, 2);

% 生成信号1
toa = startT(1);
startID = currentID + 1;
for i = 1:frames1
    for j = 1:3
        % 当前周期的PRI
        currentPri = stagger1(j);
        % 下一个脉冲的TOA = 当前TOA + PRI + 抖动
        toa = toa + currentPri * (1 + (rand-0.5)*2*jit);
        currentID = currentID + 1;
        S(end+1,:) = [toa mt(1) az(1) pit(1) pw(1) cf(1) currentID];
    end
end
idRanges(1, :) = [startID, currentID];

% 生成信号2
toa = startT(2);
startID = currentID + 1;
for i = 1:frames2
    for j = 1:3
        currentPri = stagger2(j);
        toa = toa + currentPri * (1 + (rand-0.5)*2*jit);
        currentID = currentID + 1;
        S(end+1,:) = [toa mt(2) az(2) pit(2) pw(2) cf(2) currentID];
    end
end
idRanges(2, :) = [startID, currentID];

% 运行分选
fprintf('开始分选...\n');
R = sortPRI(S,'SDIF',para);

% 结果分析
fprintf('\n分选结果 (期待: 2个参差信号):\n');
disp(['分选出的辐射源数量: ', num2str(numel(R))]);

totalPulses = N1 + N2;
correctCount = 0;
falseCount = 0;
sortedIDs = [];

for i = 1:numel(R)
    res = R{i};
    clusterSigs = res.signalVector;
    clusterIDs = arrayfun(@(s) s.signalID, clusterSigs);
    sortedIDs = [sortedIDs; clusterIDs(:)];

    % 统计归属
    c1 = sum(clusterIDs >= idRanges(1,1) & clusterIDs <= idRanges(1,2));
    c2 = sum(clusterIDs >= idRanges(2,1) & clusterIDs <= idRanges(2,2));

    if c1 > c2
        matchStr = 'Matches Signal 1';
        correct = c1;
        false_ = c2;
    else
        matchStr = 'Matches Signal 2';
        correct = c2;
        false_ = c1;
    end

    fprintf('  辐射源 %d: %s\n', i, matchStr);
    fprintf('    检测到的参差PRI: %s\n', mat2str(res.pris));
    fprintf('    正确归属脉冲: %d, 错误归属: %d\n', correct, false_);

    correctCount = correctCount + correct;
    falseCount = falseCount + false_;

    % 验证参差特性
    if numel(res.pris) > 1
        fprintf('    [Type] Stagger Signal (Levels: %d)\n', numel(res.pris));
    else
        fprintf('    [Type] Fixed/Jitter Signal\n');
    end
end

missCount = totalPulses - numel(sortedIDs);
fprintf('\n=== 总体指标 ===\n');
fprintf('总脉冲数: %d\n', totalPulses);
fprintf('正确分选: %d\n', correctCount);
fprintf('漏分选: %d\n', missCount);
fprintf('准确率: %.2f%%\n', correctCount/totalPulses*100);
