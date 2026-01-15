function idxSet = extractRadiator(sig,m,pri,doaTol,priTol)
% 功能：把detectRadiator检测到的pri，提取出来
% 参数说明：
% - sig：按到达时间排序的脉冲结构数组，字段含 toa/mt/azimuth/pitch/signalID 等
% - m：种子脉冲索引，作为序列提取的起点
% - pri：候选PRI，用于周期性对齐与余数窗口判定
% - doaTol：方位/俯仰一致性容差（角度门限）
% - priTol：PRI相对容差（比例），是要乘pri的，与绝对容差叠加构成余数窗口
if nargin<4, doaTol = 1; end
if nargin<5, priTol = 0; end
PRITolerance = 0.5;% 绝对PRI余数容差，不乘，直接加上的
N = numel(sig);
%前面和detectRadiator函数一样
idxSet = [];
mt = sig(m).mt;                         % 记录种子脉冲的调制类型，后续要求一致性
j = m;
idxSet = [idxSet sig(j).signalID];      % 将种子脉冲纳入提取集合
dis = [];
i = j+1;
% 正向搜索：从种子脉冲m开始，遍历后续脉冲，检查是否符合周期性对齐和余数窗口条件
while i<=N
    if sig(i).mt==mt && abs(sig(i).azimuth - sig(m).azimuth) < doaTol && abs(sig(i).pitch - sig(m).pitch) < doaTol
        % 余数窗口判定：将与PRI的偏差折算到对称区间[-PRI/2, PRI/2]
        dif = mod(sig(i).toa - sig(j).toa + pri/2, pri) - pri/2;
        % 门限：|dif| <= 相对容差(priTol*pri) + 绝对容差(PRITolerance)
        if dif >= -(priTol*pri + PRITolerance) && dif <= (priTol*pri + PRITolerance)
            % 计算局部搜索截断时间：将当前候选对齐到最近的PRI倍数，并扩展容差窗口
            endToa = sig(j).toa + round((sig(i).toa - sig(j).toa)/pri)*pri + priTol*pri + 1;
            while i<=N && sig(i).toa < endToa
                if sig(i).mt==mt
                    % 在截断窗口内，收集候选脉冲与当前基准(j)的角度差“距离”，用于择优匹配
                    dis = [dis; i abs(sig(i).azimuth - sig(j).azimuth)+abs(sig(i).pitch - sig(j).pitch)];
                end
                i = i + 1;
            end
            if ~isempty(dis)
                [~,k] = min(dis(:,2));   % 选择角度距离最小的候选，提升DOA一致性，有问题----------------------------------
                j = dis(k,1);            % 更新基准索引为最佳候选，实现链式推进
                idxSet = [idxSet sig(j).signalID]; % 将匹配脉冲的ID加入提取集合
                dis = [];
            end
        else
            i = i + 1;
        end
    else
        i = i + 1;
    end
end

j = m;
i = j-1;
% 反向搜索：从种子脉冲m开始，遍历之前的脉冲，检查是否符合周期性对齐和余数窗口条件
while i>=1
    if sig(i).mt==mt && abs(sig(i).azimuth - sig(m).azimuth) < doaTol && abs(sig(i).pitch - sig(m).pitch) < doaTol
        % 反向余数窗口判定：同样将偏差折算到[-PRI/2, PRI/2]，用于向前搜索
        dif = mod(sig(i).toa - sig(j).toa + pri/2, pri) - pri/2;
        if dif >= -(priTol*pri + PRITolerance) && dif <= (priTol*pri + PRITolerance)
            % 反向截断时间：对齐到最近PRI倍数，扩展容差窗口，并向时间更早处搜索
            endToa = sig(j).toa - round((sig(j).toa - sig(i).toa)/pri)*pri - priTol*pri - 1;
            while i>=1 && sig(i).toa > endToa
                if sig(i).mt==mt
                    % 收集反向候选的角度距离，用于在局部窗口内择优
                    dis = [dis; i abs(sig(i).azimuth - sig(j).azimuth)+abs(sig(i).pitch - sig(j).pitch)];
                end
                i = i - 1;
            end
            if ~isempty(dis)
                [~,k] = min(dis(:,2));   % 选择角度距离最小的候选，保持DOA稳定
                j = dis(k,1);            % 更新基准索引为最佳候选，链式向前推进
                idxSet = [idxSet sig(j).signalID]; % 加入匹配脉冲
                dis = [];
            end
        else
            i = i - 1;
        end
    else
        i = i - 1;
    end
end
