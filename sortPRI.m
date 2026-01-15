%主函数
function results = sortPRI(signalMatrix,method,para)   % 主入口：将输入矩阵进行PRI主分选并参差后处理
if nargin<2, method = 'SDIF'; end   % 默认算法为SDIF
sig = makeSignals(signalMatrix);    % 将数值矩阵转换为信号结构体数组
sig = sortStructByToa(sig);         % 按到达时间排序，确保序列分析正确
switch upper(method)                % 选择主分选方法
    case 'SDIF'                     % 级差统计方法
        resVec = sdif(sig,para);
    case 'PRITRANSFORM'             % PRI变换谱方法
        resVec = priTransform(sig,para);
    otherwise                       % 兜底：使用SDIF
        resVec = sdif(sig,para);
end
results = unevenProcessor(resVec,para.minPRI,para.maxPRI);  % 参差处理：合并相同PRI簇并谐波校验
end

function sig = makeSignals(M)   % 从矩阵创建信号结构体数组：列为[toa, mt, azimuth, pitch, pw, cf, signalID]
sig = struct('toa',num2cell(M(:,1)),'mt',num2cell(M(:,2)),'azimuth',num2cell(M(:,3)),'pitch',num2cell(M(:,4)),'pw',num2cell(M(:,5)),'cf',num2cell(M(:,6)),'signalID',num2cell(M(:,7)),'dope',num2cell(zeros(size(M,1),1)),'aoe',num2cell(zeros(size(M,1),1)));
end

function sig = sortStructByToa(sig)   % 按到达时间排序
[~,idx] = sort(arrayfun(@(s) s.toa, sig));   % 取每个结构体的toa构成数组并排序，返回索引
sig = sig(idx);   % 根据排序索引重排结构数组
end   % 返回排序后的结构数组
