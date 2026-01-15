function resVec = unevenProcessor(resVec,minPRI,maxPRI)
% UNEVENPROCESSOR 参差/组变信号后处理模块
% 功能：检测并合并被错误拆分的参差信号或重频组变信号，
% 不同于sdif最后的合并，本代码不只是看 PRI 是否接近，而是看脉冲序列的内部结构。而sdif最后主要解决因为时间空隙导致的分裂。
% 例子：
% - 拼参差 ：比如一段脉冲间隔是 [100, 200, 300] 循环，常规分选可能会把它拆成三个 PRI=600 的信号。 unevenProcessor 会尝试把这三段拼起来，验证它们是否正好互补填满一个周期。
% - 拼倍频 ：比如一个 PRI=100 的高频信号被拆成了两个 PRI=200 的。它会拼起来并在中间点（1/3, 1/2, 2/3处）做严格验证。
% 输入：
%   resVec - 初步分选结果（可能包含碎片）
%   minPRI/maxPRI - 合法PRI范围
% 输出：
%   resVec - 合并整理后的最终结果

if isempty(resVec), return, end

fprintf('[UnevenProcessor] Processing %d signal groups...\n', numel(resVec));

% 1. 预排序：按各组信号的最小PRI进行升序排列，使潜在的同源信号相邻
priLess = @(lhs,rhs) min(lhs.pris) < min(rhs.pris);%没用到
% - lhs 和 rhs 代表两个待比较的信号结构体（Left Hand Side, Right Hand Side）。
% - 它的意思是：如果左边信号的最小 PRI 小于右边信号的最小 PRI，则返回 true。
[~,ord] = sort(cellfun(@(r) min(r.pris), resVec));
% - resVec 是一个 cell 数组，里面每个元素 r 都是一个信号结构体。
% - @(r) min(r.pris) 是一个临时函数：对于每一个信号 r ，取出它的 PRI 列表 r.pris 中的 最小值 。
% - cellfun(..., resVec) 的作用是：遍历 resVec 中的每一个信号，算出它们的最小 PRI，最终返回一个数值数组。
%例子
% - 假设 resVec 有三个信号，分别是 [100, 200] , [50] , [300] ，那么这一步就是 [100, 50, 300] 。
% - sort(...) 进行 升序 排序。
%   - ~ （波浪号）：表示我们不关心排序后的具体数值（即 [50, 100, 300] ）。
%   - ord 索引顺序[2, 1, 3]
resVec = resVec(ord);

newRes = {};
low = 1;

% 2. 遍历分组：查找PRI完全相同的连续子序列组
while low<=numel(resVec)
    up = low;
    % 向后寻找所有PRI特征相同的信号（candidate group）
    while up<=numel(resVec) && isequal(resVec{up}.pris, resVec{low}.pris)%这里必须完全相等
        up = up + 1;
    end

    %    % 情况A：只有一个信号，无需合并，直接保留
    if up - low == 1
        newRes{end+1} = resVec{low};
        resVec(low) = [];

        % 情况B：发现多个PRI相同的信号，尝试合并
    elseif up - low > 1
        % 无论是一个还是多个信号，都尝试进行参差分析
        % if up - low >= 1
        % --- 步骤1：物理合并 ---
        sigVec = [];
        for it=low:up-1
            sigVec = [sigVec; resVec{it}.signalVector]; % 拼接脉冲序列
        end
        % 按TOA重新排序，还原时间顺序
        [~,idx] = sort(arrayfun(@(s) s.toa, sigVec));
        sigVec = sigVec(idx);

        % --- 步骤2：尝试作为固定PRI合并（处理倍频拆分问题） ---
        % 如果这些碎片其实是来自同一个固定高重频信号（被误当成几个低重频），
        % 那么拼起来后应该能测出一个很稳定的短PRI。
        pri = estimatePRI(sigVec);

        % 验证假设：检查拼合后的序列是否符合单一固定PRI特征
        % 在序列的1/3, 1/2, 2/3处进行多点采样检测，确保全段连贯
        flag = pri>=minPRI && pri<=maxPRI && ...
            detectRadiator(sigVec,ceil(numel(sigVec)/3),pri) && ...
            detectRadiator(sigVec,ceil(numel(sigVec)/2),pri) && ...
            detectRadiator(sigVec,ceil(2*numel(sigVec)/3),pri);

        if flag
            % 合并成功：确认为固定PRI信号
            if up-low > 1
                fprintf('[UnevenProcessor] Merged %d fragments into Fixed PRI Signal (PRI=%.1f)\n', up-low, pri);
            end
            pris = round(pri);
            newRes{end+1} = analyseSignalVector(sigVec,1,pris,resVec{low}.jitter);
            resVec(low:up-1) = []; % 从待处理列表中移除已合并项
            continue
        end

        % --- 步骤3：尝试作为参差信号合并 ---
        % 如果不是固定PRI，可能是参差信号（如 [1000, 1200, 1500] 循环）
        % 此时原分选结果中的PRI其实是参差周期的总和（Frame PRI）
        framePRI = sum(resVec{low}.pris);

        % 计算相邻脉冲的所有一阶差分（即瞬时PRI）
        priSet = [];
        for it=1:(up-low)
            if it+1 <= numel(sigVec)
                priSet(end+1) = round(sigVec(it+1).toa - sigVec(it).toa);
            end
            % for it=1:numel(sigVec)-1
            %     priSet(end+1) = round(sigVec(it+1).toa - sigVec(it).toa);
        end
        pris = unique(priSet); % 提取所有出现的瞬时PRI值

        % 验证假设：所有独立瞬时PRI之和是否等于总的大周期（允许5%误差）
        % 例如：瞬时PRI有1000, 1200, 1500，总和3700。若原分选PRI也是3700，则匹配成功。
        if abs(framePRI - sum(pris)) < 0.05*framePRI
            % 合并成功：确认为参差信号
            if up-low > 1
                fprintf('[UnevenProcessor] Merged %d fragments into Stagger Signal (FramePRI=%.1f, Levels=%s)\n', ...
                    up-low, framePRI, mat2str(pris));
            else
                fprintf('[UnevenProcessor] Identified Stagger Signal from single fragment (FramePRI=%.1f, Levels=%s)\n', ...
                    framePRI, mat2str(pris));
            end
            newRes{end+1} = analyseSignalVector(sigVec,1,pris,resVec{low}.jitter);
            resVec(low:up-1) = [];
            continue
        end

        % --- 步骤4：合并失败 ---
        % 既不是固定PRI，也不是参差PRI（可能是巧合的同频异源信号），保持原样不合并
        newRes = [newRes resVec(low:up-1)];
        resVec(low:up-1) = [];
    end
end
% 将剩余未处理的项加入结果
newRes = [newRes resVec];
resVec = newRes;
