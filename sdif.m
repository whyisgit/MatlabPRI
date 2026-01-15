function resVec = sdif(sig,para)   % SDIF主分选：级差统计→门限判决→序列搜索→提取
%para: 分选所需参数结构体，包含alpha/beta/gamma/epsilon/k/jitterProcess等字段
resVec = {};                       % 分选结果元胞数组
if numel(sig) >= 10
    C = 1;                         % 级差数，从1到8，感觉有点少
    flag = false;                  % 是否在当前C下成功分选
    while C <= 5
        if numel(sig) <= C
            break                  % 脉冲数不足以计算当前级差，退出
        end
        totalT = sig(end).toa - sig(1).toa;                    % 总观测时长
        minPRI = para.minPRI; maxPRI = para.maxPRI;
        K = para.k;%箱数，0表示自动箱数，也就控制了箱子宽度
        if K==0
            if para.jitterProcess
                bw = max(1, (maxPRI - minPRI) / 500); % 自适应：若开启抖动处理，默认约500个箱子(10us左右)
            else
                bw = 1;
            end
        else
            bw = (maxPRI - minPRI)/K;
        end
        histValue = containers.Map('KeyType','double','ValueType','double');
        % 创建一个键值对容器来存储级差直方图，这里不会在变量区显示值，需要在25行用keys取出在转换
        % - 'KeyType','double' : 指定 键 的类型为双精度浮点数（ double ）。
        % - 在 SDIF 算法中， 键 代表计算出的 TOA 差值（即可能的 PRI 值） 。
        % - 'ValueType','double' : 指定 值 的类型为双精度浮点数（ double ）。
        % - 在 SDIF 算法中， 值 代表该差值出现的 次数（统计频数）
        for i=1:(numel(sig)-C)
            dif = sig(i+C).toa - sig(i).toa;
            if dif < minPRI || dif > maxPRI
                continue; % 忽略不在范围内的差值
            end
            if K>0 && dif>=minPRI && dif<maxPRI
                d = round((dif - minPRI)/bw)*bw + minPRI;
            else
                d = round(dif);              % 计算第C级差并取整，round取整定义箱子宽度为1
            end
            if isKey(histValue,d), histValue(d) = histValue(d)+1; else, histValue(d) = 1; end
            % 统计频数：如果容器中已存在该键（即TOA差值d），则将对应值（频数）加1；否则，初始化该键（级差d）并设为1
        end
        n = numel(sig) - C;                                    % 级差样本数
        lambda = para.beta * n / totalT;                       % 事件流密度参数
        ks = keys(histValue);%keys从缓存histValue中获取所有键

        % --- 可视化：绘制直方图和门限曲线 ---
        % 仅在调试或演示模式下启用（可加开关控制）
        % 提取直方图数据
        x_hist = cell2mat(ks);
        y_hist = cell2mat(values(histValue));

        % 按照PRI排序
        [x_hist, idx] = sort(x_hist);
        y_hist = y_hist(idx);

        % 计算门限曲线
        thresh_curve = para.alpha * n * exp(-lambda * x_hist);

        hFig = figure;
        bar(x_hist, y_hist, 'FaceColor', [0.2 0.6 0.8]); hold on;
        plot(x_hist, thresh_curve, 'r-', 'LineWidth', 2);

        % 标记潜在PRI（超过门限的点）
        potential_pri = x_hist(y_hist > 5 & y_hist > thresh_curve);
        if ~isempty(potential_pri)
            plot(potential_pri, y_hist(y_hist > 5 & y_hist > thresh_curve), 'ro', 'MarkerSize', 8, 'LineWidth', 2);
            for p_idx = 1:numel(potential_pri)
                text(potential_pri(p_idx), y_hist(x_hist==potential_pri(p_idx)), ...
                    sprintf('  PRI=%.1f', potential_pri(p_idx)), 'Color', 'red', 'FontSize', 10);
            end
        end

        xlabel(sprintf('PRI (us) [BW: %.2f us]', bw));
        ylabel('Count');
        title(sprintf('SDIF Histogram (Level C=%d, Remaining Pulses=%d)', C, numel(sig)));
        legend('Histogram', 'Threshold', 'Detected PRI');
        grid on;
        hold off;
        % 暂停一下以便观察，或者保存图片
        % pause(1);
        % ------------------------------------

        priSet = [];                                           % 准PRI集合
        priCounts = [];                                        % 记录对应的计数，用于排序
        for t=1:numel(ks)
            v = histValue(ks{t});                              % 当前各个候选pri出现的次数
            if v > 5 && v > para.alpha * n * exp(-lambda * ks{t}) % 双门限：计数下限 + ***统计期望判据***
                % 统计期望判据：当前级差计数v是否大于理论期望（n*exp(-lambda*ks{t})）的5倍，是根据泊松过程推导出的虚警门限。
                priSet(end+1) = ks{t};
                priCounts(end+1) = v;
            end
        end

        % 按峰值计数降序排序，优先提取计数最多的PRI,但如果提取的不连续，则提取失败，
        % 继续第二多的PRI，直到提取成功一个PRI就break
        [~, sortIdx] = sort(priCounts, 'descend');
        priSet = priSet(sortIdx);

        % 对每个准PRI进行序列搜索与提取，上面只用了TOA，下面也用了其他特征参数：DOA+
        for p=1:numel(priSet)%只从上面传下来了一些pri没有别的
            pri = priSet(p);
            if pri>=para.minPRI && pri<=para.maxPRI
                for j=1:numel(sig)
                    % 使用自适应容差：确保能覆盖抖动范围
                    % 若开启jitterProcess，给予全额epsilon容差；否则给较小容差
                    if para.jitterProcess
                        priTol = max(0.01, para.epsilon);
                    else
                        priTol = 0;%没开抖动处理时
                    end

                    flag = detectRadiator(sig,j,pri,1,priTol);        % DOA一致+余数窗口判定
                    if flag
                        idSet = extractRadiator(sig,j,pri,1,priTol);  % 提取同源脉冲集合
                        take = ismember(arrayfun(@(s) s.signalID, sig), idSet);
                        sel = sig(take);                       % 选中集合形成簇
                        sig(take) = [];                        % 从剩余序列剔除

                        % 重新计算精确PRI：基于提取到的脉冲TOA差分（不再直接取箱子中心值）
                        if numel(sel) > 2
                            toas = arrayfun(@(s) s.toa, sel);
                            d_toas = diff(sort(toas));
                            pris = median(d_toas); % 使用中位数估计，保留小数精度
                        else
                            pris = round(pri);     % 样本不足时回退到箱子值
                        end

                        resVec{end+1} = analyseSignalVector(sel,1,pris,0); % 生成结果（雷达、无抖动）

                        % --- 可视化增强：在直方图上标注最终提取结果 ---
                        if isvalid(hFig)
                            figure(hFig); % 切换回当前图
                            hold on;
                            % 在图例下方标注（坐标归一化到右侧中部偏下位置）
                            % 使用 'Units','normalized' 可以避免缩放问题
                            text(0.8, 0.7, ...
                                sprintf('Extracted:\nPRI=%.1f\nPulses=%d', pris, numel(sel)), ...
                                'Units', 'normalized', ...
                                'Color', 'blue', 'FontSize', 8, 'FontWeight', 'bold', ...
                                'BackgroundColor', 'w', 'EdgeColor', 'b', ...
                                'HorizontalAlignment', 'left');
                            hold off;
                            % pause(1); % 暂停以便观察（可选）
                        end
                        % -------------------------------------------

                        break
                    end
                end
                if flag
                    break
                end
            end
        end
        if flag
            C = 1; flag = false;                               % 成功后重置级差，从C=1重新开始
        else
            C = C + 1;                                         % 未成功则增大级差，继续
        end
    end

    % 可选抖动增强处理：对剩余序列进行递增抖动容差搜索
    if para.jitterProcess
        jRes = jitterProcessor(sig,para.minPRI,para.maxPRI);
        if ~isempty(jRes)
            resVec = [resVec jRes];
        end
    end


    % --- 后面加的，为了防止同个信号中断导致分选成多个信号。
    % 后处理：合并分裂的同源信号 ---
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
                    % 使用***中位数***估计真实PRI，抗抖动和野值
                    realPri = median(diffs);
                    priStd = std(diffs);%------------------------------------1.13加

                    % 如果计算出的真实 PRI 与记录的 PRI 偏差较大（>20%），则修正
                    if abs(realPri - currentRes.pris(1)) / currentRes.pris(1) > 0.2
                        % 且要求新序列相对稳定（变异系数 < 10%），避免将参差信号强行修正为中值
                        % if abs(realPri - currentRes.pris(1)) / currentRes.pris(1) > 0.2 && (priStd / realPri < 0.1)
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
end
