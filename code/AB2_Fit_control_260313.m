%%
%这个可以拟合N+1 对N 的“未来效应”

%% 导入变量
clc
clear
targetFolder = fullfile(fileparts(mfilename('fullpath')), '..', 'results');
filePath = fullfile(targetFolder, 'd_data_1108.mat');
load(filePath)
Sub_IDS=1:22;

%% ================== 数据的汇总与分类 =====================
% 构建数据窗口construct sliding window for plots by condition
% d.prevdist=d.prevdist1;%B的刺激和A的运算结果的差异
% d.prevdist=d.prevdist2;%B的刺激和A的inducer的差异
% d.prevdist=d.prevdist3;%B的刺激和A的反应的差异

c_real             = NaN(2, 2);
resnorm_real       = NaN(2, 1);
exitflag_real      = NaN(2, 1);

nboot              = 100;
c_bootstrap        = NaN(2, nboot, 2);
resnorm_bootstrap  = NaN(nboot, 2);
exitflag_bootstrap = NaN(nboot, 2);

nperm              = 100;
c_perm             = NaN(2, nperm, 2);
resnorm_perm       = NaN(nperm, 2);
exitflag_perm      = NaN(nperm, 2);

% 用未进行“刺激偏差矫正”的数据测试下是否存在n+1
% d.errorB_ori_deb=d.errorB_iqr;%

winmean = [];
for ii=1:3
    if ii==1
        d.prevdist = d.prevdist_control;
    elseif ii==2
        d.prevdist = d.prevdist_control2;
    elseif ii==3
        d.prevdist =  d.prevdist_control3;%d.prevdist3(randperm(length(d.prevdist3)));
    end
    %% 创建滑窗数据
    wincent = linspace(-90,90,200);%(-90,90,200); %center of each sliding window
    winsize = 24;%24; % in trials + 1 for the center = 25
    for s = 1:length(Sub_IDS)
        dsub = d(d.sub==s,:);
        %remove mean signed error for each sub
        dsub.errorB_ori_deb=dsub.errorB_ori_deb-mean(dsub.errorB_ori_deb,'omitnan');
        % 同时去掉 prevdist 和 error 的 NaN
        valid_sub          = ~isnan(dsub.prevdist) & ~isnan(dsub.errorB_ori_deb) & ~isnan(dsub.errorA_ori_deb);% errorB_ori_deb_norm
        prevdist_valid_sub = dsub.prevdist(valid_sub);
        error_valid_sub    = dsub.errorB_ori_deb(valid_sub);% errorB_ori_deb_norm
        % 排序
        [v,i]          = sort(prevdist_valid_sub);
        sorteddist_sub = error_valid_sub(i);
        % circular padding
        sorteddist_sub_X3 = [sorteddist_sub; sorteddist_sub; sorteddist_sub];

        for w = 1:length(wincent)
            thiswin = dsearchn(v,wincent(w)) + length(sorteddist_sub);
            idx1    = thiswin - winsize/2;
            idx2    = thiswin + winsize/2;
            winmean_sub     = median(sorteddist_sub_X3(idx1:idx2),'omitnan');
            winmean(w,s,ii) = winmean_sub;
        end
    end
    % winmean是用滑窗平滑后的值，可以用来画图；

    %% ============================ real fit ============================
    valid_cond          = ~isnan(d.prevdist) & ~isnan(d.errorB_ori_deb);% errorB_ori_deb_norm
    prevdist_valid_cond = d.prevdist(valid_cond);
    error_valid_cond    = d.errorB_ori_deb(valid_cond);% errorB_ori_deb_norm
    valnum              = length(error_valid_cond);
    %
    f = @(c,x) x.*c(1).*c(2).*sqrt(2)/exp(-0.5).*exp(-(c(2).*x).^2);
    initialParams = [1, 0.1];
    lowerBounds   = [-15, 0.02];  % 保证 c(2) 不为 0
    upperBounds   = [15, 0.2];
    options       = optimoptions('lsqcurvefit','MaxIterations',2000);
    %
    [c_real(:,ii), resnorm_real(ii), ~, exitflag_real(ii)] = ...
        lsqcurvefit(f, initialParams, prevdist_valid_cond, error_valid_cond, lowerBounds, upperBounds, options);

    %% ======================= bootstrap fit 1 ============================
    for b = 1:nboot
        bsamp   = randsample(valnum, valnum, 'true'); % bootstrap 采样
        x_boots = prevdist_valid_cond(bsamp);
        y_boots = error_valid_cond(bsamp);
        [c_bootstrap(:,b,ii), resnorm_bootstrap(b,ii), ~, exitflag_bootstrap(b,ii)] = ...
            lsqcurvefit(f, initialParams, x_boots, y_boots, lowerBounds, upperBounds, options);
    end

    %% ======================= permutation tast  ============================

    for p = 1:nperm
        error_perm = error_valid_cond .* (randi([0 1], size(error_valid_cond))*2 - 1);
        x_perm     = prevdist_valid_cond;
        y_perm     = error_perm;
        [c_perm(:,p,ii), resnorm_perm(p,ii), ~, exitflag_perm(p,ii)]  = ...
            lsqcurvefit(f, initialParams, x_perm, y_perm, lowerBounds, upperBounds, options);
    end
end

%% ======================= CI & p-value =======================

for ii = 1:3
    clear valid_rows
    valid_rows     = sum(exitflag_bootstrap~=3, 2) == 0;
    amp(ii)        = mean(c_bootstrap(1,valid_rows,ii));
    CI(ii,:)       = prctile(c_bootstrap(1,valid_rows,ii),[2.5 97.5]);
    pval_boots(ii) = (sum(c_bootstrap(1,valid_rows,ii) < 0)./nboot);

    % p-value of permutation
    valid_perm    = sum(exitflag_perm~=3, 2) == 0;

    a_perm        = c_perm(1,valid_perm,ii);
    a_real        = c_real(1,ii);
    pval_perm(ii) = (sum(abs(a_perm) >= abs(a_real)) + 1) / (nperm + 1);
    %     pval_perm(ii) = mean(abs(a_perm) >= abs(a_real));% 这两个应该是只需要一种
end


%%  ======================= 计算峰值 来自豆包  =======================
peak_pos       = NaN(3,1);
neg_peak_pos   = NaN(3,1);
peak_value     = NaN(3,1);
neg_peak_value = NaN(3,1);

for ii = 1:3
    clear valid_rows

    % 用 bootstrap 数据
%     valid_rows     = sum(exitflag_bootstrap~=3, 2) == 0;
%     c_fit          = mean(c_bootstrap(:, valid_rows, ii), 2);% 沿列维度平均，得到列向量
%     c_fit          = squeeze(c_fit);                         % 去除冗余维度，确保为一维
    % 用 real fit数据
    c_fit          = c_real(:,ii);                         % 去除冗余维度，确保为一维
    % 计算峰值位置
    sigma            = 1/(sqrt(2)*c_fit(2));  % 从c_fit(2)推导σ（保持你的尺度定义）
    peak_pos(ii)     = sigma;                 % 正峰值位置（x=σ）
    neg_peak_pos(ii) = -sigma;                % 负峰值位置（x=-σ）

    % 计算峰值
    clear A
    A = c_fit(1) * c_fit(2) * sqrt(2) / exp(-0.5);
    % 计算峰值大小
    peak_value(ii)     = A * peak_pos(ii)  * exp(-(c_fit(2) * peak_pos(ii) )^2);
    neg_peak_value(ii) = A * neg_peak_pos(ii)  * exp(-(c_fit(2) * neg_peak_pos(ii) )^2);
%     peak_value(ii)     = f(c_fit, peak_pos(ii));%证实与上面的计算结果相同
%     neg_peak_value(ii) = f(c_fit, neg_peak_pos(ii));

    % 显示结果
    fprintf('第%d组结果：\n', ii);
    fprintf('正峰值位置: %.4f\n', peak_pos(ii));
    fprintf('正峰值大小: %.4f\n', peak_value(ii));
    fprintf('负峰值位置: %.4f\n', neg_peak_pos(ii));
    fprintf('负峰值大小: %.4f\n', neg_peak_value(ii));
end

%%  =======================  取45度窗口来用非拟合方法检验SDE  =======================
serialbias=[];
bins = [-45 0;0 45];
for ii=1:3
    if ii==1
        d.prevdist = d.prevdist_control;
    elseif ii==2
        d.prevdist = d.prevdist_control2;
    elseif ii==3
        d.prevdist =  d.prevdist_control3;%d.prevdist3(randperm(length(d.prevdist3)));
    end

    for s = 1:length(Sub_IDS)
        ttd1             = d(d.sub==Sub_IDS(s),:);
        serialbias(ii,s) = nanmedian(ttd1.errorB_ori_deb(ttd1.prevdist>bins(2,1) & ttd1.prevdist<=bins(2,2)))...
            - nanmedian(ttd1.errorB_ori_deb(ttd1.prevdist>=bins(1,1) & ttd1.prevdist<bins(1,2)));
    end
end

for ti = 1:size(serialbias,1)
    x                               = serialbias(ti,:);
    [h(ti), p(ti), ci(ti,:), stats] = ttest(x , 0);
    % 输出结果
    fprintf('样本均值: %.4f\n', mean(x));
    fprintf('t 统计量: %.4f\n', stats.tstat);
    fprintf('自由度: %.0f\n', stats.df);
    fprintf('p 值: %.4f\n', p(ti));
    fprintf('95%% 置信区间: [%.4f, %.4f]\n', ci(ti,1), ci(ti,2));
end

%% ============================ 保存变量 & 画图 ==================================
% 写入mat文件
resultsDir = targetFolder;
matPath = fullfile(resultsDir,'AB2_control_data.mat');
% save(matPath);

FigureAB2_LL(wincent,winmean,c_real,serialbias,peak_pos,peak_value)
