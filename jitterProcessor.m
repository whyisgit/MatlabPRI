function resVec = jitterProcessor(sig,minPRI,maxPRI,maxJitter)
% JITTERPROCESSOR 抖动信号增强分选模块
% 对剩余脉冲进行大范围抖动搜索，弥补常规SDIF/PRI变换对大抖动信号的漏检
if nargin<4, maxJitter = 0.15; end   % 默认最大抖动容限15%（±15% PRI）
resVec = {};                         % 初始化结果集
while numel(sig) >= 10
    failNum = 0;                     % 连续失败计数，用于提前终止
    for i=1:numel(sig)
        % 1. 预筛选：仅提取与当前种子脉冲(i)调制类型一致的子序列，减少干扰
        sigVec = sig(arrayfun(@(s) s.mt==sig(i).mt, sig));

        % 2. 粗估PRI：利用一阶差分统计快速推测可能的PRI，只返回出现频次最高的一个PRI
        pri = estimatePRI(sigVec);

        if pri>=minPRI && pri<=maxPRI
            flag = false;
            jitter = 0.05;           % 初始抖动容限5%

            % 3. 递增式抖动搜索：从5%逐步扩大到maxJitter，尝试检测辐射源
            while jitter <= maxJitter
                % 尝试以当前jitter容限进行检测（要求MT一致、DOA一致、周期匹配）
                if detectRadiator(sig,i,pri,1,jitter)
                    % 若检测成功，以略大的容限(jitter+0.01)提取完整脉冲簇
                    idSet = extractRadiator(sig,i,pri,1,jitter+0.01);%这里提的没问题，调试过了

                    % 从原序列中剥离已提取的脉冲
                    %take = ismember(arrayfun(@(s) s.signalID, sig), idSet);等效于下面两行
                    allIDs = [sig.signalID];  % 提取结构体数组中的 signalID 字段构成向量
                    take = ismember(allIDs, idSet);

                    sel = sig(take);         % 将识别出的同源脉冲提取到sel变量中
                    sig = sig(~take);        % 从剩余脉冲序列sig中剔除已提取的脉冲，更新待处理列表

                    % 记录结果：生成分析报告，并标记检测到的抖动量
                    pris = round(pri);
                    % 对提取出的脉冲序列进行统计分析（如PRI均值、抖动率），并将结果存入结果列表
                    resVec{end+1} = analyseSignalVector(sel,1,pris,roundn(jitter,-4));
                    flag = true;
                    break            % 提取成功，跳出抖动递增循环
                end
                jitter = jitter + 0.05; % 若失败，增大抖动容限重试
            end
            if flag
                break                % 成功提取一簇后，跳出遍历we循环，重新开始下一轮扫描
            end
        end
        failNum = failNum + 1;       % 记录未成功提取的尝试次数
    end
    % 若遍历了大部分剩余脉冲仍无产出，认为已无剩余信号，退出
    if failNum >= numel(sig)-10
        break
    end
end
