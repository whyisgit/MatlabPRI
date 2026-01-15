function pri = estimatePRI(sig)
% ESTIMATEPRI 快速粗估PRI
% 仅基于一阶差分，返回出现频次最高的差值作为估计的PRI
n = numel(sig);
if n>1
    d = zeros(n-1,1);
    for i=1:n-1
        d(i) = sig(i+1).toa - sig(i).toa;  % 计算相邻脉冲的到达时间差(TOA差分)
    end

    % 自适应分箱粗估：解决大抖动下1us固定箱宽导致的峰值平坦问题
    medPRI = median(d);
    if medPRI > 0
        bw = max(1, medPRI * 0.03);  % 使用中值3%作为箱宽，至少1us
    else
        bw = 1;
    end

    d_quant = round(d / bw) * bw;    % 量化

    u = unique(d_quant);             % 获取所有出现过的差值(去重)
    c = zeros(numel(u),1);
    for i=1:numel(u)
        c(i) = sum(d_quant==u(i));   % 统计每个差值出现的频次
    end
    [~,k] = max(c);                  % 找出出现频次最高的差值
    pri = u(k);                      % 将其作为估计的PRI返回
else
    pri = 0;                                      % 脉冲数不足，无法估计
end
