%% Import data
clc
clear
script_timer = tic;
script_start_time = datetime('now');
rng('shuffle');
rng_state_start = rng;
targetFolder = fullfile(fileparts(mfilename('fullpath')), '..', 'results');
filePath = fullfile(targetFolder, 'd_data_1108.mat');
load(filePath)
Sub_IDS=1:22;
resultsDir = targetFolder;
batchMatPath = fullfile(resultsDir,'AB3_data_261111.mat');
merge_with_previous_batches = 1;%!!!!!!!!!!

%% Check if there is a difference in the error curve of B when the calculation results are the same in A but the inducers are different.
nboot_run         = 3000;
nperm_run         = 3000;
nboot             = nboot_run;
nperm             = nperm_run;
cue_all           = [30,0,-30];
winmean           = [];
dist_cond         = 3;
cue_cond          = 3;

best_error_real  = inf(cue_cond, dist_cond);
best_params_real = zeros(cue_cond, dist_cond, 3);
c_real_G         = NaN(3, cue_cond, dist_cond);
resnorm_real_G   = NaN(cue_cond, dist_cond);
exitflag_real_G  = NaN(cue_cond, dist_cond);

c_null_real_G        = NaN(3, cue_cond, dist_cond);
resnorm_null_real_G  = NaN(cue_cond, dist_cond);
exitflag_null_real_G = NaN(cue_cond, dist_cond);
d_T_real_G           = NaN(cue_cond, dist_cond);

best_error_boots  = inf(nboot,cue_cond, dist_cond);
best_params_boots = zeros(nboot,cue_cond, dist_cond, 3);
c_boots_G         = NaN(3,nboot,cue_cond, dist_cond);
resnorm_boots_G   = NaN(nboot,cue_cond, dist_cond);
exitflag_boots_G  = NaN(nboot,cue_cond, dist_cond);

best_error_perm   = inf(nperm, cue_cond, dist_cond);
best_params_perm  = zeros(nperm,cue_cond, dist_cond, 3);
c_perm_G          = NaN(3,nperm,cue_cond, dist_cond);
resnorm_perm_G    = NaN(nperm,cue_cond, dist_cond);
exitflag_perm_G   = NaN(nperm,cue_cond, dist_cond);

c_null_perm_G        = NaN(3,nperm,cue_cond, dist_cond);
resnorm_null_perm_G  = NaN(nperm,cue_cond, dist_cond);
exitflag_null_perm_G = NaN(nperm,cue_cond, dist_cond);
d_T_perm_G           = NaN(nperm,cue_cond, dist_cond);

% 拟合参数设置
f2                  = @(c,x) (x-c(3)).*c(1).*c(2).*sqrt(2)/exp(-0.5).*exp(-(c(2).*(x-c(3))).^2);
options1            = optimoptions('lsqcurvefit', 'MaxIterations', 2000);
options2            = optimoptions('lsqnonlin', 'MaxIterations', 2000);
center_values       = -40:5:40;
lowerBounds         = [-15, 0.02, -40];
upperBounds         = [15, 0.2, 40];
d0                  = 0;
lowerBounds_null    = [-15, 0.02];
upperBounds_null    = [15, 0.2];
f_null_d0           = @(c,x) f2([c(1), c(2), d0], x);
trend_weights_by_dist = [-1, 0, 1; 1, 0, -1; 1, 0, -1];

% d.prevdist=d.prevdist1;% RotA-OriB
% d.prevdist=d.prevdist2;% OriA-OriB
% d.prevdist=d.prevdist3;% RespA-OriB
for ii=1:dist_cond
    if ii==1
        d.prevdist=d.prevdist2;% OriA-OriB
    elseif ii==2
        d.prevdist=d.prevdist1;% RotA-OriB
    elseif ii==3
        d.prevdist=d.prevdist3;% RespA-OriB
    end

    x_cond_cell         = cell(1, cue_cond);
    yhat_null_cell      = cell(1, cue_cond);
    residual_null_cell  = cell(1, cue_cond);
    valnum_by_cue       = NaN(1, cue_cond);
    sub_cond_cell       = cell(1, cue_cond);

    for ci = 1:cue_cond
        cue_now = cue_all(ci);
        indices_cue = find(d.cue==cue_now);
        dcond=d(indices_cue,:);

        %% 创建滑窗数据 construct sliding window for plots by condition
        wincent = linspace(-90,90,200);%(-90,90,200); %center of each sliding window
        winsize = 24;%24; % in trials + 1 for the center = 25
        for s = 1:length(Sub_IDS)
            dsub=dcond(dcond.sub==s,:);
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
                thiswin = dsearchn(v, wincent(w))+length(sorteddist_sub);
                winmean(w,s,ci,ii) = median(sorteddist_sub_X3(thiswin-winsize/2:thiswin+winsize/2));
            end
        end

        %% ============================ real fit ============================
        valid_cond          = ~isnan(dcond.prevdist) & ~isnan(dcond.errorB_ori_deb);% errorB_ori_deb_norm
        prevdist_valid_cond = dcond.prevdist(valid_cond);

        dcond.errorB_ori_deb=dcond.errorB_ori_deb-mean(dcond.errorB_ori_deb,'omitnan');
        error_valid_cond    = dcond.errorB_ori_deb(valid_cond);% errorB_ori_deb_norm
        sub_valid_cond     = dcond.sub(valid_cond);
        prevdist_valid_cond = prevdist_valid_cond(:);
        error_valid_cond    = error_valid_cond(:);
        valnum              = numel(error_valid_cond);

        % 第一阶段：固定 c3，优化 c1, c2
        clear init_params c_opt resnorm
        for c3 = center_values
            % 创建残差函数 f_fixed_c3
            f_fixed_c3       = @(c) f2([c(1), c(2), c3], prevdist_valid_cond) - error_valid_cond;
            initial_c        = [max(abs(error_valid_cond)), 0.1];  % 动态初始值
            initial_c        = max(lowerBounds(1:2), min(upperBounds(1:2), initial_c));
            %
            [c_opt, resnorm] = lsqnonlin(f_fixed_c3, initial_c, lowerBounds(1:2), upperBounds(1:2), options2);
            if resnorm < best_error_real(ci,ii)
                best_error_real(ci,ii)     = resnorm;
                best_params_real(ci,ii, :) = [c_opt, c3];
            end
        end
        % 第二阶段：联合优化 c1, c2, c3
        init_params = squeeze(best_params_real(ci,ii, :));
        [c_real_G(:,ci,ii), resnorm_real_G(ci,ii), ~, exitflag_real_G(ci,ii)] = ...
            lsqcurvefit(f2, init_params, prevdist_valid_cond, error_valid_cond, lowerBounds, upperBounds, options1);

       %%  ============================ Null model fit ============================
        % Null model for testing d: fix d = 0, re-estimate a and w.
        initial_null = [max(abs(error_valid_cond)), 0.1];
        initial_null = max(lowerBounds_null, min(upperBounds_null, initial_null));
        [c_null_real, resnorm_null_real_G(ci,ii), ~, exitflag_null_real_G(ci,ii)] = ...
            lsqcurvefit(f_null_d0, initial_null, prevdist_valid_cond, error_valid_cond,lowerBounds_null, upperBounds_null, options1);
        c_null_real_G(:,ci,ii) = [c_null_real(:); d0];
        d_T_real_G(ci,ii) = resnorm_null_real_G(ci,ii) - resnorm_real_G(ci,ii);

        % Store null-model residuals for synchronized permutation test
        yhat_null_real = f_null_d0(c_null_real_G(1:2,ci,ii), prevdist_valid_cond);
        residual_null  = error_valid_cond - yhat_null_real;
        x_cond_cell{ci}        = prevdist_valid_cond;
        yhat_null_cell{ci}     = yhat_null_real(:);
        residual_null_cell{ci} = residual_null(:);
        valnum_by_cue(ci)      = valnum;
        sub_cond_cell{ci}     = sub_valid_cond(:);
        %% ======================= bootstrap fit 1 ============================
        for b = 1:nboot
            disp(['now b is ', num2str(b)])
            clear init_params c_opt resnorm
            bsamp   = randsample(valnum, valnum, 'true'); % bootstrap 采样
            x_boots = prevdist_valid_cond(bsamp);
            y_boots = error_valid_cond(bsamp);

            % 第一阶段：固定 c3，优化 c1, c2
            for c3 = center_values
                f_fixed_c3 = @(c) f2([c(1), c(2), c3], x_boots) - y_boots;
                initial_c = [max(abs(y_boots)), 0.1];  % 动态初始值
                initial_c = max(lowerBounds(1:2), min(upperBounds(1:2), initial_c));
                [c_opt, resnorm] = lsqnonlin(f_fixed_c3, initial_c, lowerBounds(1:2), upperBounds(1:2), options2);
                if resnorm < best_error_boots(b, ci,ii)
                    best_error_boots(b, ci,ii) = resnorm;
                    best_params_boots(b, ci,ii, :) = [c_opt, c3];
                end
            end
            %第二阶段：联合优化 c1, c2, c3
            init_params = squeeze(best_params_boots(b, ci,ii, :));
            [c_boots_G(:, b, ci,ii), resnorm_boots_G(b, ci,ii), ~, exitflag_boots_G(b, ci,ii)] = ...
                lsqcurvefit(f2, init_params, x_boots, y_boots, lowerBounds, upperBounds, options1);
        end
    end

    %% ======================= permutation test for d ============================
    for p = 1:nperm
        disp(['now synchronized permutation for d is ', num2str(p), ', dist is ', num2str(ii)])
        for ci = 1:cue_cond
            x_perm = x_cond_cell{ci};
            %
            residual_perm = residual_null_cell{ci};
            sub_perm = sub_cond_cell{ci};

            for s = Sub_IDS
                idx_s = find(sub_perm == s);
                if numel(idx_s) > 1
                    residual_perm(idx_s) = ...
                        residual_null_cell{ci}(idx_s(randperm(numel(idx_s))));
                end
            end
            y_perm = yhat_null_cell{ci} + residual_perm;

            % Null model on permuted data: d fixed at 0, a and w re-estimated.
            initial_null_perm = c_null_real_G(1:2,ci,ii)';
            initial_null_perm = max(lowerBounds_null, min(upperBounds_null, initial_null_perm));
            [c_null_perm, resnorm_null_perm_G(p,ci,ii), ~, exitflag_null_perm_G(p,ci,ii)] = ...
                lsqcurvefit(f_null_d0, initial_null_perm, x_perm, y_perm, ...
                lowerBounds_null, upperBounds_null, options1);
            c_null_perm_G(:,p,ci,ii) = [c_null_perm(:); d0];

            % Full model on permuted data: a, w and d are all re-estimated.
            clear init_params c_opt resnorm
            best_error_perm(p,ci,ii) = Inf;
            for c3 = center_values
                f_fixed_c3 = @(c) f2([c(1), c(2), c3], x_perm) - y_perm;
                initial_c = [max(abs(y_perm)), 0.1];
                initial_c = max(lowerBounds(1:2), min(upperBounds(1:2), initial_c));
                [c_opt, resnorm] = lsqnonlin(f_fixed_c3, initial_c, ...
                    lowerBounds(1:2), upperBounds(1:2), options2);
                if resnorm < best_error_perm(p,ci,ii)
                    best_error_perm(p,ci,ii) = resnorm;
                    best_params_perm(p,ci,ii,:) = [c_opt, c3];
                end
            end
            init_params = squeeze(best_params_perm(p,ci,ii,:));
            [c_perm_G(:,p,ci,ii), resnorm_perm_G(p,ci,ii), ~, exitflag_perm_G(p,ci,ii)] = ...
                lsqcurvefit(f2, init_params, x_perm, y_perm, lowerBounds, upperBounds, options1);
            %
            d_T_perm_G(p,ci,ii) = resnorm_null_perm_G(p,ci,ii) - resnorm_perm_G(p,ci,ii);
        end
    end
end   % 1=SB-ORA|2=SB-SA|3=SB-ResA

%% ======================= Merge current batch with previous batches =======================
batch_nboot = nboot;
batch_nperm = nperm;
previous_nboot = 0;
previous_nperm = 0;

if merge_with_previous_batches && exist(batchMatPath, 'file')
    previous_results = load(batchMatPath);

    if isfield(previous_results, 'c_boots_G') && ~isempty(previous_results.c_boots_G)
        previous_nboot = size(previous_results.c_boots_G, 2);
        best_error_boots  = cat(1, previous_results.best_error_boots, best_error_boots);
        best_params_boots = cat(1, previous_results.best_params_boots, best_params_boots);
        c_boots_G         = cat(2, previous_results.c_boots_G, c_boots_G);
        resnorm_boots_G   = cat(1, previous_results.resnorm_boots_G, resnorm_boots_G);
        exitflag_boots_G  = cat(1, previous_results.exitflag_boots_G, exitflag_boots_G);
    end

    if isfield(previous_results, 'c_perm_G') && ~isempty(previous_results.c_perm_G)
        previous_nperm = size(previous_results.c_perm_G, 2);
        best_error_perm       = cat(1, previous_results.best_error_perm, best_error_perm);
        best_params_perm      = cat(1, previous_results.best_params_perm, best_params_perm);
        c_perm_G              = cat(2, previous_results.c_perm_G, c_perm_G);
        resnorm_perm_G        = cat(1, previous_results.resnorm_perm_G, resnorm_perm_G);
        exitflag_perm_G       = cat(1, previous_results.exitflag_perm_G, exitflag_perm_G);
        c_null_perm_G         = cat(2, previous_results.c_null_perm_G, c_null_perm_G);
        resnorm_null_perm_G   = cat(1, previous_results.resnorm_null_perm_G, resnorm_null_perm_G);
        exitflag_null_perm_G  = cat(1, previous_results.exitflag_null_perm_G, exitflag_null_perm_G);
        d_T_perm_G            = cat(1, previous_results.d_T_perm_G, d_T_perm_G);
    end
end

if exist('previous_results', 'var') && isfield(previous_results, 'batch_history')
    batch_history = previous_results.batch_history;
else
    batch_history = struct('start_time', {}, 'end_time', {}, ...
        'elapsed_seconds', {}, 'elapsed_minutes', {}, ...
        'batch_nboot', {}, 'batch_nperm', {}, ...
        'previous_nboot', {}, 'previous_nperm', {}, ...
        'total_nboot', {}, 'total_nperm', {});
end
if exist('previous_results', 'var')
    clear previous_results
end

nboot = size(c_boots_G, 2);
nperm = size(c_perm_G, 2);
total_nboot = nboot;
total_nperm = nperm;
current_batch_boot_index = previous_nboot + (1:batch_nboot);
current_batch_perm_index = previous_nperm + (1:batch_nperm);
disp(['Merged bootstrap samples: previous ', num2str(previous_nboot), ...
    ', current ', num2str(batch_nboot), ', total ', num2str(total_nboot)])
disp(['Merged permutation samples: previous ', num2str(previous_nperm), ...
    ', current ', num2str(batch_nperm), ', total ', num2str(total_nperm)])

%% ======================= CI & p-value =======================

d_G                   = NaN(cue_cond, dist_cond);
d_CI_G                = NaN(cue_cond, dist_cond, 2);
d_pval_perm_G         = NaN(cue_cond, dist_cond);
d_pval_param_perm_G   = NaN(cue_cond, dist_cond);
d_pval_pair_boot_G    = NaN(cue_cond, dist_cond);
d_diff21              = NaN(1, dist_cond);
d_diff31              = NaN(1, dist_cond);
d_diff32              = NaN(1, dist_cond);
d_CI21                = NaN(dist_cond, 2);
d_CI31                = NaN(dist_cond, 2);
d_CI32                = NaN(dist_cond, 2);
d_p21                 = NaN(1, dist_cond);
d_p31                 = NaN(1, dist_cond);
d_p32                 = NaN(1, dist_cond);
d_pair_real_G         = NaN(3, dist_cond);        % rows: 21, 31, 32
d_pair_boot_G         = NaN(3, nperm, dist_cond); % rows: 21, 31, 32
d_pair_p_perm_G       = NaN(3, dist_cond);        % rows: 21, 31, 32
d_trend_real_G        = NaN(1, dist_cond);
d_trend_perm_G        = NaN(nperm, dist_cond);
d_trend_p_perm_G      = NaN(1, dist_cond);
d_trend_p_abs_perm_G  = NaN(1, dist_cond);

for ii = 1:dist_cond
    for ci = 1:cue_cond
        clear valid_rows
        valid_rows            = sum(exitflag_boots_G(:,ci,ii)~=3, 2) == 0;
        % p-value of bootstrap
        amp_G(ci,ii)          = mean(c_boots_G(1,valid_rows,ci,ii));
        a_pval_boots_G(ci,ii) = (sum(c_boots_G(1,valid_rows,ci,ii) < 0)./nboot);
        a_CI_G(ci,ii,:)       = prctile(c_boots_G(1,valid_rows,ci,ii),[2.5 97.5]);
        %
        d_G(ci,ii)            = mean(c_boots_G(3,valid_rows,ci,ii));
        d_CI_G(ci,ii,:)       = prctile(c_boots_G(3,valid_rows,ci,ii),[2.5 97.5]);
        %         d_pval_boots_G(ci,ii) = (sum(c_boots_G(3,valid_rows,ci,ii) >0)./nboot);
        boot_d = c_boots_G(3, valid_rows, ci, ii);
        gt0_flag = (ci==1 && ii==1) || (ci~=1 && ii~=1);
%         gt0_flag = (ci==1 && ii==1) || (ci~=1 && ii~=1);
        if gt0_flag
            d_pval_boots_G(ci,ii) = sum(boot_d > 0) / nboot;
        else
            d_pval_boots_G(ci,ii) = sum(boot_d < 0) / nboot;
        end
        % Permutation p-value for d. Main test uses RSS_null - RSS_full.
        valid_perm1 = exitflag_perm_G(:,ci,ii) > 0 & ...
            exitflag_null_perm_G(:,ci,ii) > 0 & ...
            ~isnan(d_T_perm_G(:,ci,ii));
        n_valid_perm1 = sum(valid_perm1);
        if n_valid_perm1 > 0
            d_perm = c_perm_G(3,valid_perm1,ci,ii);
            d_real = c_real_G(3,ci,ii);
            d_T_perm = d_T_perm_G(valid_perm1,ci,ii);
            d_T_real = d_T_real_G(ci,ii);
            % 这是根据残差检验计算的p值；
            d_pval_perm_G(ci,ii) = (sum(d_T_perm >= d_T_real) + 1) / (n_valid_perm1 + 1);
            %这是根据计算出来的d的大小来计算的p值，双侧检验
            d_pval_param_perm_G(ci,ii) = (sum(abs(d_perm) >= abs(d_real)) + 1) / (n_valid_perm1 + 1);
        else
            d_pval_perm_G(ci,ii) = NaN;
            d_pval_param_perm_G(ci,ii) = NaN;
        end
    end

    valid_perm = all(exitflag_perm_G(:,:,ii) > 0 & exitflag_null_perm_G(:,:,ii) > 0, 2);
    valid_boots_all = all(exitflag_boots_G(:,:,ii) > 0, 2);
    n_valid_boots_all = sum(valid_boots_all);

    d_real_21  = c_real_G(3,2,ii) - c_real_G(3,1,ii);
    d_real_31  = c_real_G(3,3,ii) - c_real_G(3,1,ii);
    d_real_32  = c_real_G(3,3,ii) - c_real_G(3,2,ii);
    d_perm_21  = c_perm_G(3,valid_perm,2,ii) - c_perm_G(3,valid_perm,1,ii);
    d_perm_31  = c_perm_G(3,valid_perm,3,ii) - c_perm_G(3,valid_perm,1,ii);
    d_perm_32  = c_perm_G(3,valid_perm,3,ii) - c_perm_G(3,valid_perm,2,ii);
    d_boot_21  = c_boots_G(3,valid_boots_all,2,ii) - c_boots_G(3,valid_boots_all,1,ii);
    d_boot_31  = c_boots_G(3,valid_boots_all,3,ii) - c_boots_G(3,valid_boots_all,1,ii);
    d_boot_32  = c_boots_G(3,valid_boots_all,3,ii) - c_boots_G(3,valid_boots_all,2,ii);

    % 下面这些值如果用置换检验的结果来计算，似乎就不符合当前置换检验的H0假设
    d_pair_real_G(:,ii) = [d_real_21; d_real_31; d_real_32];
    d_pair_boot_G(1,valid_boots_all,ii) = d_boot_21;
    d_pair_boot_G(2,valid_boots_all,ii) = d_boot_31;
    d_pair_boot_G(3,valid_boots_all,ii) = d_boot_32;
    if ii==1
        d_pval_pair_boot_G(1,ii) = (sum(d_boot_21 <= 0) + 1) / (n_valid_boots_all + 1);
        d_pval_pair_boot_G(2,ii) = (sum(d_boot_31 <= 0) + 1) / (n_valid_boots_all + 1);
        d_pval_pair_boot_G(3,ii) = (sum(d_boot_32 <= 0) + 1) / (n_valid_boots_all + 1);
        d_pval_pair_boot_G(4,ii) = (sum(d_boot_31 >= 60) + 1) / (n_valid_boots_all + 1);
    else
        d_pval_pair_boot_G(1,ii) = (sum(d_boot_21 >= 0) + 1) / (n_valid_boots_all + 1);
        d_pval_pair_boot_G(2,ii) = (sum(d_boot_31 >= 0) + 1) / (n_valid_boots_all + 1);
        d_pval_pair_boot_G(3,ii) = (sum(d_boot_32 >= 0) + 1) / (n_valid_boots_all + 1);
        d_pval_pair_boot_G(4,ii) = (sum(d_boot_31 <= -60) + 1) / (n_valid_boots_all + 1);
    end


    d_diff21(ii) = d_G(2,ii)-d_G(1,ii);
    d_diff31(ii) = d_G(3,ii)-d_G(1,ii);
    d_diff32(ii) = d_G(3,ii)-d_G(2,ii);

    if any(valid_boots_all)
        d_CI21(ii,:) = prctile(d_boot_21,[2.5 97.5]);
        d_CI31(ii,:) = prctile(d_boot_31,[2.5 97.5]);
        d_CI32(ii,:) = prctile(d_boot_32,[2.5 97.5]);
    else
        d_CI21(ii,:) = [NaN NaN];
        d_CI31(ii,:) = [NaN NaN];
        d_CI32(ii,:) = [NaN NaN];
    end
end


%% ============================ 保存变量 & 画图 ==================================
matPath = batchMatPath;
script_elapsed_seconds = toc(script_timer);
script_elapsed_minutes = script_elapsed_seconds / 60;
script_end_time = datetime('now');
rng_state_end = rng;
current_batch_info = struct( ...
    'start_time', script_start_time, ...
    'end_time', script_end_time, ...
    'elapsed_seconds', script_elapsed_seconds, ...
    'elapsed_minutes', script_elapsed_minutes, ...
    'batch_nboot', batch_nboot, ...
    'batch_nperm', batch_nperm, ...
    'previous_nboot', previous_nboot, ...
    'previous_nperm', previous_nperm, ...
    'total_nboot', total_nboot, ...
    'total_nperm', total_nperm);
batch_history(end+1) = current_batch_info;
disp(['AB3 script finished in ', num2str(script_elapsed_minutes, '%.2f'), ' minutes.'])
save(matPath);

% FigureAB3_LL
