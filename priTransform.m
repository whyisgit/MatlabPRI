function resVec = priTransform(sig,para)   % PRI变换主分选：基于TOA差的谱累积与阈值判决，含抖动改进分支
resVec = {};                               % 分选结果元胞数组
alpha = para.alpha; beta = para.beta; gamma = para.gamma;    % 阈值参数：时间项、计数项、噪声项系数
minPRI = para.minPRI; maxPRI = para.maxPRI;                  % PRI搜索范围
epsilon = para.epsilon + 0.05;                               % 抖动余量（改进谱的扩展比例）
zeta0 = 0.03;                                                % 时间移位活动因子阈值
K = para.k;                                                  % 箱数（频率分辨率）
N = numel(sig);                                              % 信号数量
if K==0
    K = round((maxPRI - minPRI) * 20);                       % 默认箱数：每微秒20箱，定义箱子宽度为0.05
end
totalT = sig(end).toa - sig(1).toa;                          % 总观测时长
bw = (maxPRI - minPRI)/K;                                    % 箱宽度（PRI分辨率）
O = zeros(K,1);                                              % 改进谱的时间起点向量
C = zeros(K,1);                                              % 自相关计数（每箱累积的配对数）
D = complex(zeros(K,1));                                     % PRI变换谱累积向量，complex表示生成复数
T = zeros(K,1);                                              % 判决阈值向量
binWidth = zeros(K,1);                                       % 抖动改进谱的有效箱宽
tau = zeros(K,1);                                            % 每箱的中心PRI
for i=1:K
    tau(i) = minPRI + (i-1)*bw;                              % 线性PRI轴
    binWidth(i) = max(2*epsilon*tau(i), bw);                 % 抖动时的有效窗口宽度，tau(i)越大，窗宽越大
end
if ~para.jitterProcess
    % 常规PRI变换：对每对脉冲差值进行箱映射与谱累积
    n = 2; m = 1;
    while n<=N
        m = n-1;
        while m>=1
            dif = sig(n).toa - sig(m).toa;                        % 相邻对的TOA差
            if dif>=minPRI && dif<maxPRI
                k = round((dif - minPRI)/bw) + 1;                 % 映射到箱索引，
                % 这里循环内的k是小写，表示第几个箱子，和总箱数K是两个变量
                if k>=1 && k<=K
                    D(k) = D(k) + exp(1i*2*pi*sig(n).toa/tau(k)); % 谱累积：以tau为周期叠加相位
                    % - sig(n).toa ：第 n 个脉冲的到达时间。
                    % - tau(k) ：当前测试的 PRI 周期值
                    C(k) = C(k) + 1;                              % 计数累积
                end
            elseif dif>=maxPRI
                break                                             % 差值超上限，提前跳出内层
            end
            m = m - 1;
        end
        n = n + 1;
    end

    % 阈值计算：时间项/计数项/噪声项三者取较大者
    for i=1:K
        T(i) = max(alpha*totalT/tau(i), max(beta*double(C(i)), gamma*sqrt(N*N*bw/totalT)));
        %1时间密度约束：如果这个 PRI 是真的，它至少应该出现这么多次
        %2谐波/倍频抑制约束：箱子中的脉冲要达到一定数量
        %3噪声约束：真实PRI的峰值必须显著高于随机噪声背景
    end

    % 峰值检测：D(k)大于T(k)
    priSet = [];
    for i=1:K
        if abs(D(i)) > T(i)
            priSet(end+1,:) = [tau(i) 0];                         % 保存候选PRI与0抖动
        end
    end

    % 验证与提取：对每个候选PRI进行辐射源探测与提取
    for r=1:size(priSet,1)
        pri = priSet(r,1);
        for i=1:numel(sig)
            %下面的if和sdif中一样
            if detectRadiator(sig,i,pri)                          % DOA一致+余数窗口判定
                idSet = extractRadiator(sig,i,pri,1,0.01);        % 提取同源脉冲集合
                take = ismember(arrayfun(@(s) s.signalID, sig), idSet);
                sel = sig(take);                                  % 选中集合形成簇
                sig(take) = [];                                   % 从剩余序列剔除
                pris = round(pri);                                % 记录PRI（取整）
                resVec{end+1} = analyseSignalVector(sel,1,pris,0);% 生成结果（雷达、无抖动）
                break
            end
        end
    end
end

% 抖动改进PRI变换：允许PRI±epsilon范围内的差映射并动态更新时间起点O(k)
% 是24-45行的加抖动版本
if para.jitterProcess && ~isempty(sig)
    priSet = [];
    totalT = sig(end).toa - sig(1).toa;                       % 更新剩余序列的总时长
    N = numel(sig);                                           % 更新信号数
    C = zeros(K,1); D = complex(zeros(K,1)); T = zeros(K,1);  % 重新初始化谱/计数/阈值
    n = 2;
    while n<=N
        m = n-1;
        while m>=1
            dif = sig(n).toa - sig(m).toa;
            if dif >= (1 - epsilon)*minPRI && dif < (1 + epsilon)*maxPRI
                k1 = max(round((dif/(1+epsilon) - minPRI)/bw) + 1, 1);  % 下界箱
                k2 = min(round((dif/(1-epsilon) - minPRI)/bw) + 1, K);  % 上界箱
                for k=k1:k2
                    %先赋值O(k)
                    if O(k)==0
                        O(k) = sig(n).toa;                              % 初始化该箱的时间参考点
                    end
                    eta0 = (sig(n).toa - O(k))/tau(k);                  % 相对周数估计
                    nv = round(eta0);                                   % 最近整数周
                    zeta = eta0/nv - 1;                                 % 漂移率估计
                    if (nv==1 && sig(m).toa == O(k)) || (nv>=2 && abs(zeta) <= zeta0)
                        O(k) = sig(n).toa;                               % 满足活动因子条件则更新参考点
                    end
                    %再求C和D,当有偏差时，O(k)不等于当前sig(n).toa，而等于之前的某个sig(n).toa，所以eta也不等于0
                    eta = (sig(n).toa - O(k))/tau(k);                   % 更新相位
                    D(k) = D(k) + exp(1i*2*pi*eta);                     % 改进谱累积
                    C(k) = C(k) + 1;
                end
            elseif dif >= (1 + epsilon)*maxPRI
                break
            end
            m = m - 1;
        end
        n = n + 1;
    end

    % 改进谱阈值：将bw换成binWidth(i)，对应47-53行
    for i=1:K
        % T(i) = max(alpha*totalT/tau(i), max(beta*double(C(i)), gamma*sqrt(N*N*binWidth(i)/totalT)));
        T(i) = max(0.6 * max(abs(D)), gamma*sqrt(N*N*binWidth(i)/totalT)); % 简化阈值：基于最大峰值的相对高度
    end

    % 峰区间扫描：提取最大峰附近的左右边界以估计抖动范围，对应55-61行
    % 它不仅看谁超标了，还看谁跟谁连在一起都超标了 。
    % - 它会找到一段 连续的 、都超过阈值的区域（ n 到 m ）。
    % - 然后在这个区域里找最高的那个顶（ maxD ）。
    % - 接着通过 0.95*maxD 找到这个顶的有效宽度（ l 到 r ）。
    % - 最后根据这个宽度，推算出中心 PRI 和 抖动范围（jit） 。
    n = 1;
    while n<=K
        if abs(D(n)) > T(n)
            % 1. 确定超阈值连通区：寻找连续超过阈值的区间 [n, m-1]
            m = n + 1;
            while m<=K && abs(D(m)) > T(m)
                m = m + 1;
            end
            % 2. 寻找峰值：在连通区内找到最大幅值 maxD
            maxD = abs(D(n));
            for i=n+1:m-1
                maxD = max(maxD, abs(D(i)));
            end
            % 3. 确定有效带宽（3dB带宽类似概念）：找到峰值两侧下降到 95% 处的边界 [l, r-1]
            l = n;
            while l<m && abs(D(l)) < 0.95*maxD
                l = l + 1;
            end
            r = l;
            while r<m && abs(D(r)) >= 0.95*maxD
                r = r + 1;
            end
            % 此时 r 指向第一个小于 0.95*maxD 的位置，或者 m
            % 如果 r = m，且 m 仍然在连通区内，那么 r 可能指向有效区域的末尾+1
            % 如果 m = K+1，那么 r 可能等于 K+1，导致 tau(r) 越界
            % 修正：强制 r 不超过 K
            r = min(r, K);
            l = min(l, K);

            pri1 = tau(l)*(1+epsilon);                                 % 左边界对应PRI上限
            pri2 = tau(r)*(1-epsilon);                                 % 右边界对应PRI下限
            pri = (pri1 + pri2)/2;                                     % 中心PRI估计
            jit = max(abs(pri2 - pri), abs(pri1 - pri))/pri;           % 抖动比例估计
            priSet = [priSet; pri jit];                                % 保存候选PRI与抖动
            n = m;                                                     % 跳至区间末尾继续
        end
        n = n + 1;
    end
    % 带抖动的验证与提取，和63-78行一样，这里多了jit
    for r=1:size(priSet,1)
        pri = priSet(r,1);
        jit = priSet(r,2);
        for i=1:numel(sig)
            if detectRadiator(sig,i,pri,1,jit)                         % 使用抖动容差判定
                idSet = extractRadiator(sig,i,pri,1,jit+0.01);
                take = ismember(arrayfun(@(s) s.signalID, sig), idSet);
                sel = sig(take);
                sig(take) = [];

                pris = round(pri); % 默认值：使用搜索到的PRI

                % PRI 重估逻辑：如果脉冲数足够，根据实际脉冲间隔修正 PRI
                if numel(sel) > 5
                    toas = arrayfun(@(s) s.toa, sel);
                    diffs = diff(sort(toas));
                    if ~isempty(diffs)
                        realPri = median(diffs); % 使用中位数抗野值

                        % 如果修正值与搜索值偏差较大（>5%），则采用修正值
                        if abs(realPri - pri)/pri > 0.05
                            pris = round(realPri);
                            % 同时更新抖动估计
                            jit = (max(diffs) - min(diffs)) / (2 * realPri);
                        end
                    end
                end

                resVec{end+1} = analyseSignalVector(sel,1,pris,roundn(jit,-4)); % 结果记录（抖动四位精度）
                break
            end
        end
    end
end

% 后处理：合并分裂的同源信号
% 采用两轮合并策略：
% 第一轮：合并同频段信号（如 600+600），并修正 PRI（如 600->300）
% 第二轮：合并修正后频率接近的信号（如 300+309）
for roundNum = 1:2
    if numel(resVec) <= 1
        break;
    end

    % 1. 预排序：按 PRI 升序排序
    pris = cellfun(@(x) x.pris(1), resVec);
    [~, sortIdx] = sort(pris);
    resVec = resVec(sortIdx);

    % 标记是否已合并
    mergedMask = false(1, numel(resVec));
    newResVec = {};

    for i = 1:numel(resVec)
        if mergedMask(i), continue; end

        currentRes = resVec{i};
        mergedMask(i) = true;

        % 贪心策略：尝试吸附后续所有未合并的结果
        for j = i+1:numel(resVec)
            if mergedMask(j), continue; end

            nextRes = resVec{j};

            % 判据1：PRI 差异
            pri1 = currentRes.pris(1);
            pri2 = nextRes.pris(1);
            priDiffRatio = abs(pri1 - pri2) / max(pri1, pri2);

            % 判据2：时间空隙
            toas1 = arrayfun(@(s) s.toa, currentRes.signalVector);
            toas2 = arrayfun(@(s) s.toa, nextRes.signalVector);
            min1 = min(toas1); max1 = max(toas1);
            min2 = min(toas2); max2 = max(toas2);

            % Gap: 负值表示重叠
            gap = max(min2 - max1, min1 - max2);
            meanPri = (pri1 + pri2) / 2;

            shouldMerge = false;

            % 只有当 PRI 非常接近 (差异 < 5%) 且时间上没有过大断档 (Gap < 10*PRI) 时才合并
            % max(0, gap) 确保重叠情况（gap<0）也被视为距离为0，自然满足条件
            if priDiffRatio < 0.05
                if max(0, gap) < 10 * meanPri
                    shouldMerge = true;
                end
            end

            % Debug info (只打印符合 PRI 条件的)
            if priDiffRatio < 0.05
                % 获取待合并两段信号的 ID 范围，方便调试
                ids1 = arrayfun(@(s) s.signalID, currentRes.signalVector);
                ids2 = arrayfun(@(s) s.signalID, nextRes.signalVector);
                idRange1 = sprintf('%d-%d', min(ids1), max(ids1));
                idRange2 = sprintf('%d-%d', min(ids2), max(ids2));

                fprintf('[MergeCheck R%d] PRI1=%.1f(IDs:%s) PRI2=%.1f(IDs:%s) Diff=%.1f%% Gap=%.1f(%.1f*PRI) -> ', ...
                    roundNum, pri1, idRange1, pri2, idRange2, priDiffRatio*100, gap, gap/meanPri);

                if shouldMerge
                    fprintf('MERGE!\n');

                    % 执行合并
                    currentRes.signalVector = [currentRes.signalVector; nextRes.signalVector];

                    % 简单更新 PRI (加权平均)
                    n1 = numel(toas1);
                    n2 = numel(toas2);
                    currentRes.pris(1) = (pri1 * n1 + pri2 * n2) / (n1 + n2);

                    mergedMask(j) = true;
                else
                    fprintf('SKIP\n');
                end
            end
        end

        % 整理单个结果内部（按时间排序）
        if numel(currentRes.signalVector) > 0
            [~, sIdx] = sort(arrayfun(@(s) s.toa, currentRes.signalVector));
            currentRes.signalVector = currentRes.signalVector(sIdx);

            % --- 修正：根据合并后的实际脉冲重新计算 PRI ---
            % 防止谐波合并后（如两个PRI=600合并成PRI=300），PRI标签仍显示为600
            if numel(currentRes.signalVector) > 3
                toas = arrayfun(@(s) s.toa, currentRes.signalVector);
                diffs = diff(toas);
                % 使用中位数估计真实PRI，抗抖动和野值
                realPri = median(diffs);

                % 如果计算出的真实 PRI 与记录的 PRI 偏差较大（>20%），则修正
                if abs(realPri - currentRes.pris(1)) / currentRes.pris(1) > 0.2
                    fprintf('    [PRI Fix R%d] Correcting PRI from %.1f to %.1f based on merged pulses.\n', ...
                        roundNum, currentRes.pris(1), realPri);
                    currentRes.pris(1) = realPri;
                end
            end
        end
        newResVec{end+1} = currentRes;
    end
    resVec = newResVec;
end

% 可选抖动增强处理：对剩余序列进行递增抖动容差搜索（兜底大抖动信号）
% 这是最后的防线，处理那些PRI变换（包括改进谱）都无法识别的大抖动信号
% if para.jitterProcess
%     jRes = jitterProcessor(sig,minPRI,maxPRI);
%     if ~isempty(jRes)
%         resVec = [resVec jRes];
%     end
% end
