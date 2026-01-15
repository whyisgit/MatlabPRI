function flag = detectRadiator(sig,m,pri,doaTol,priTol)
% 功能：检测这些pri是不是真的
% 参数说明：
% - sig：按到达时间排序的脉冲结构数组，字段含 toa/mt/azimuth/pitch/signalID 等
% - m：种子脉冲索引，作为序列搜索的起点
% - pri：候选PRI，用于周期性对齐与余数窗口判定
% - doaTol：方位/俯仰一致性容差（角度门限）
% - priTol：PRI相对容差（比例），参与余数窗口宽度的计算
if nargin<4, doaTol = 1; end
if nargin<5, priTol = 0; end
PRITolerance = 0.5;                         % 绝对PRI余数容差（固定常量，与相对容差叠加）
N = numel(sig);
flag = false;
if m>=1 && m<=N && sig(end).toa - sig(m).toa >= 10*pri % 要求从种子起至少覆盖10个PRI长度的观测窗口
    mt = sig(m).mt;                       % 记录种子脉冲的调制类型，后续要求一致性
    num = 0;
    endToa = sig(m).toa + 10*pri;         % 前向搜索截止时间，覆盖10个PRI周期
    i = m;
    % 正向搜索：从种子脉冲m开始，遍历后续脉冲，检查是否符合周期性对齐和余数窗口条件
    while i<=N
        if sig(i).toa <= endToa
            if sig(i).mt==mt && ...
                    abs(sig(i).azimuth - sig(m).azimuth) < doaTol && ...
                    abs(sig(i).pitch - sig(m).pitch) < doaTol%方位/俯仰容差
                % 余数窗口判定：将与PRI的偏差折算到对称区间[-PRI/2, PRI/2]，感觉有点大
                dif = mod(sig(i).toa - sig(m).toa + pri/2, pri) - pri/2;
                % 门限：|dif| <= 相对容差(priTol*pri) + 绝对容差(PRITolerance)
                if dif >= -(priTol*pri + PRITolerance) && dif <= (priTol*pri + PRITolerance)
                    num = num + 1;        % 计数成功匹配的脉冲数
                    m = i;                % 种子前移到当前匹配位置，形成链式搜索
                end
            end
            i = i + 1;
        else
            break
        end
    end
    if num >= 8%至少找到8个周期一致的匹配，认为存在辐射源，这里10pri里面要有8个，感觉有点过严
        flag = true;
    end
end
