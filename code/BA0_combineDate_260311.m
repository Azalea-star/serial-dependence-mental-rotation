%%  针对202503收集的数据所修改的数据分析文件
clear all; clc;
Sub_IDS                = 1:22;%:26;
block_size             = 36;
total_trials           = 216;
start_trials           = 1:block_size:total_trials;
sequence               = zeros(1, total_trials);
sequence(start_trials) = 1;

%% ==============================导入并整理数据=========================
%create empty table
d = table();
fpath = [fullfile(fileparts(mfilename('fullpath')), '..', 'data', '3月')]; %set where the data are
fpath2 = [fullfile(fileparts(mfilename('fullpath')), '..', 'data')];
cd(fpath);
for ai = 1:length(Sub_IDS)
    clear RT;clear ST;clear ep;
    if ai==8
        cd(fpath2);
    end
    if ai<8
        bi=ai;
    else
        bi=ai-7;
    end
    Sub_ID=Sub_IDS(bi);
    if Sub_ID < 10
        Sub_ID = ['00',num2str(Sub_ID)];%%%为了保持整齐，在个位数的·被试编号前面加上“0”——编号的格式为字符串数据
    else
        Sub_ID = num2str(Sub_ID);
    end
    % get file names
    files = dir([Sub_ID, '*']);

    td2 = table();
    for block = 1:length(files)
        subNow=ai;
        load (files(block,1).name);
%         isPresent = contains(files(block,1).name, '_Session1_');  % 返回 true
        td = table();
        td.sub = repmat(subNow,length(ST.TrialList),1);
        td.subName = cellstr(repmat(ep.SubName,length(ST.TrialList),1));
        td.subAge = cellstr(repmat(ep.Subage,length(ST.TrialList),1));
        td.subSex = cellstr(repmat(ep.SubSex,length(ST.TrialList),1));
        td.inducerOri = ST.InducerOrien_valueList;
        td.cue = round(ST.InducerCue_valueList);
        td.resultOri = round(ST.InducerResult_valueList);
        td.BOri = round(ST.GaborB_valueList);

        td.respA = RT.ResponseList(:,1);
        td.distA  = RT.ErrorList(:,1);
        td.resDurA  = RT.RTduration(:,1);
        td.resStartA  = RT.RTstart(:,1);
        td.respB = RT.ResponseList(:,2);
        td.distB  = RT.ErrorList(:,2);
        td.resDurB  = RT.RTduration(:,2);
        td.resStartB  = RT.RTstart(:,2);

        td.firstTrial=sequence';
        td2 = [td2;td];
    end
    d = [d;td2];
end

d.resultOri2=d.resultOri;
tol = 1e-6;  % 容差
d.resultOri2(abs(d.resultOri + 30) < tol) = 150;%当答案为-30时，要转化为150
d = movevars(d, 'resultOri2', 'after', 'resultOri');

% % 验证反应差异的计算是否正确；
% d.resdist 是后期计算出来的反应误差；d.dist是在实验进行时就记录的误差；
% resdist=[];
% for i = 1:height(d)
%     reserror = rad2deg(circ_dist2(deg2rad(d.resp(i)),[deg2rad(d.ori(i)),deg2rad(d.ori(i)+180)]));
%     [v,p] = min(abs(reserror));
%     resdist(i) = reserror(p);
% end
% d.dist= resdist';

%% =======================计算前后刺激差异===============================
%计算每个试次与先前刺激的差异 compute diff between current and prev ori
prevdist1= [];prevdist2= [];prevdist3= [];prevdist4= [];
prevdist5= [];prevdist6= [];prevdist52= [];prevdist62= [];
for s = 1:length(Sub_IDS)
    td=d(d.sub==s,:);

    prevdisttemp1=[];prevdisttemp2=[];prevdisttemp3=[];prevdisttemp4=[];prevdisttemp5=[];
    for i = 2:height(td) %2:height(td)
        dist = rad2deg(circ_dist2(deg2rad(td.BOri(i-1)),[deg2rad(td.resultOri(i)),deg2rad(td.resultOri(i)+180)]));%程序里面方向的呈现是反着的，所以需要反过来
        [v,p] = min(abs(dist));
        prevdisttemp1(i) = dist(p);
        %
        dist2= rad2deg(circ_dist2(deg2rad(td.BOri(i-1)),[deg2rad(td.inducerOri(i)),deg2rad(td.inducerOri(i)+180)]));%程序里面方向的呈现是反着的，所以需要反过来
        [v2,p2] = min(abs(dist2));
        prevdisttemp2(i) = dist2(p2);
        %
        dist3 = rad2deg(circ_dist2(deg2rad(td.respB(i-1)),[deg2rad(td.resultOri(i)),deg2rad(td.resultOri(i)+180)]));%程序里面方向的呈现是反着的，所以需要反过来
        [v3,p3] = min(abs(dist3));
        prevdisttemp3(i) = dist3(p3);
        %
        dist4= rad2deg(circ_dist2(deg2rad(td.respB(i-1)),[deg2rad(td.inducerOri(i)),deg2rad(td.inducerOri(i)+180)]));%程序里面方向的呈现是反着的，所以需要反过来
        [v4,p4] = min(abs(dist4));
        prevdisttemp4(i) = dist4(p4);

        if i<height(td)-1
            dist5   = rad2deg(circ_dist2(deg2rad(td.BOri(i)),[deg2rad(td.resultOri(i)),deg2rad(td.resultOri(i)+180)]));
            [v5,p5] = min(abs(dist5));
            prevdisttemp5(i) = dist5(p5);

            dist52   = rad2deg(circ_dist2(deg2rad(td.BOri(i)),[deg2rad(td.inducerOri(i)),deg2rad(td.inducerOri(i)+180)]));
            [v52,p52] = min(abs(dist52));
            prevdisttemp52(i) = dist52(p52);

            dist6   = rad2deg(circ_dist2(deg2rad(td.respB(i)),[deg2rad(td.resultOri(i)),deg2rad(td.resultOri(i)+180)]));
            [v6,p6] = min(abs(dist6));
            prevdisttemp6(i) = dist6(p6);

            dist62   = rad2deg(circ_dist2(deg2rad(td.respB(i)),[deg2rad(td.inducerOri(i)),deg2rad(td.inducerOri(i)+180)]));
            [v62,p62] = min(abs(dist62));
            prevdisttemp62(i) = dist62(p62);

        else
            prevdisttemp5(i) = NaN; prevdisttemp52(i) = NaN;
            prevdisttemp6(i) = NaN; prevdisttemp62(i) = NaN;
        end

    end
    prevdisttemp1(1)=nan;prevdisttemp2(1)=nan;prevdisttemp3(1)=nan;prevdisttemp4(1)=nan;%prevdisttemp5(1)=nan;
    prevdist1=[prevdist1, prevdisttemp1];prevdist2=[prevdist2, prevdisttemp2];prevdist3=[prevdist3, prevdisttemp3];prevdist4=[prevdist4, prevdisttemp4];
    prevdist5=[prevdist5, prevdisttemp5];prevdist52=[prevdist52, prevdisttemp52];prevdist6=[prevdist6, prevdisttemp6];prevdist62=[prevdist62, prevdisttemp62];
    prevdisttemp= [];prevdisttemp2= [];prevdisttemp3= [];prevdisttemp4= [];%prevdisttemp5= [];
end
d.prevdist1= prevdist1';d.prevdist2= prevdist2';d.prevdist3= prevdist3'; d.prevdist4= prevdist4';
d.prevdist5= prevdist5';d.prevdist52= prevdist52';d.prevdist6= prevdist6';d.prevdist62= prevdist62';
% 移除没有先前试次的数据
d.prevdist1(d.firstTrial==1) = nan; d.prevdist2(d.firstTrial==1) = nan;
d.prevdist3(d.firstTrial==1) = nan; d.prevdist4(d.firstTrial==1) = nan;
%
% prevdist1：先前刺激对当前结果；
% prevdist2：先前刺激对当前inducer；
% prevdist3：先前反应对当前结果；
% prevdist4：先前反应对当前inducer；

% 统计下每个被试的试次数目；
for s1 = 1:length(Sub_IDS)
    TrialPerSub(s1) = sum(d.sub == Sub_IDS(s1)); % 统计 sub 列中等于当前 s1 的行数
end

%% 按照large-scale的格式赋值一个新变量，方便后续增加的分析
old_vars   = {'cue','prevdist1','prevdist2','prevdist3','prevdist4',...
    'prevdist5','prevdist52','prevdist6','prevdist62',...
    'inducerOri','resultOri2','BOri',...
    'respA','respB','distA','distB', 'resStartA', 'resDurA', 'resStartB', 'resDurB', 'sub','firstTrial','subName','subAge','subSex'};
new_vars   = {'cue','delta1','delta2','delta3','delta4',...
    'delta5','delta52','delta6','delta62',...
    'thetaA_Ori','thetaA_roted','thetaB',...
    'respA','respB','errorA','errorB','rtA_star','rtA_dur','rtB_star','rtB_dur','obs','firstTrial','subName','subAge','subSex'};
% new_vars2  = {'block','cond','study','experiment','stimulus','expnum','stimtype','studynum'};

tbl_extracted = d(:, old_vars);
tbl_extracted.Properties.VariableNames = new_vars;
master = tbl_extracted;
% disp('master的最终变量名：');
% disp(master.Properties.VariableNames);
%% ===================Error Preprocessing（large-scale的）===================
nbasis  = 6;  % Number of basis functions for bias removal
new_tbl = table();  % Initialize table to store preprocessed data
sd_mfreethr = [1:45;-45:-1]; % model free serial dependence bias abs delta range
ss_mfreethr = [10:25 100:115; 65:80 155:170];
sb = unique(master.obs);  % Get unique subjects

cue=[30, 0, -30];
% Loop over each subject
for i = 1:numel(sb)
    for c = 1:3
        cueNow = cue(c);
        tbl_subject = master(master.obs==sb(i)&master.cue==cueNow,:);  % Subset data for the current subject

        % Remove improbable data (errors > 90° likely only in motion data)
        outA           = abs(tbl_subject.errorA) > 90;
        outB           = abs(tbl_subject.errorB) > 90;
        out            = outA | outB;
        %     fprintf('outA=%d;outB=%d\n',sum(outA),sum(outB));
        erroriqrA      = tbl_subject.errorA;  erroriqrB  = tbl_subject.errorB;
        errorsdA       = tbl_subject.errorA;  errorsdB   = tbl_subject.errorB;
        erroriqrA(out) = nan;                 erroriqrB(out) = nan;
        errorsdA(out)  = nan;                 errorsdB(out)  = nan;
        % Remove outliers based on quartiles
        out_q_A           = isoutlier(erroriqrA, 'quartiles');
        out_q_B           = isoutlier(erroriqrB, 'quartiles');
        out_q             = out_q_A | out_q_B;
        erroriqrA(out_q)  = nan;
        erroriqrB(out_q)  = nan;
        % Separate variable removing errors based on 3std
        out_sd_A          = abs(errorsdA)>(mean(abs(errorsdA),'omitnan')+3*std(errorsdA,'omitnan'));
        out_sd_B          = abs(errorsdB)>(mean(abs(errorsdB),'omitnan')+3*std(errorsdB,'omitnan'));
        out_sd            = out_sd_A | out_sd_B;
        errorsdA(out_sd)  = nan;
        errorsdB(out_sd)  = nan;
        % Remove outliers based on reaction time (> 10s)
        mu = mean(tbl_subject.rtA_dur, 'omitnan');
        sd = std(tbl_subject.rtA_dur, 'omitnan');
        upper = mu + 2 * sd;
        lower = mu - 2 * sd;
        out_rtA           = (tbl_subject.rtA_dur > upper)&(tbl_subject.rtA_dur<0.2);%10;%这个任务难一点，这里怎么弄还需要再思考；
        out_rtB           = (tbl_subject.rtB_dur > upper)&(tbl_subject.rtB_dur<0.2);%10;
        out_rt            = out_rtA | out_rtB;
        erroriqrA(out_rt) = nan;
        errorsdB(out_rt)  = nan;

        % Store outliers in new columns
        tbl_subject.outliers_q = out_q;
        tbl_subject.outliers_sd = out_sd;
        tbl_subject.outliers_rt  = out_rt;

        % Store the 3SD cleaned error with no other prep
        tbl_subject.errorA_iqr = erroriqrA;
        tbl_subject.errorB_iqr = erroriqrB;
        tbl_subject.errorA_sd = errorsdA;
        tbl_subject.errorB_sd = errorsdB;

        % Save model-free stimulus-specific bias A
        tbl_subject.mfree_ss_bias_factorA = nan(size(tbl_subject.thetaA_Ori));
        tbl_subject.mfree_ss_bias_factorA(ismember(tbl_subject.thetaA_Ori,ss_mfreethr(1,:))) = tbl_subject.errorA_iqr(ismember(tbl_subject.thetaA_Ori,ss_mfreethr(1,:)));
        tbl_subject.mfree_ss_bias_factorA(ismember(tbl_subject.thetaA_Ori,ss_mfreethr(2,:))) = -tbl_subject.errorA_iqr(ismember(tbl_subject.thetaA_Ori,ss_mfreethr(2,:)));
        % B
        tbl_subject.mfree_ss_bias_factorB = nan(size(tbl_subject.thetaB));
        tbl_subject.mfree_ss_bias_factorB(ismember(tbl_subject.thetaB,ss_mfreethr(1,:))) = tbl_subject.errorB_iqr(ismember(tbl_subject.thetaB,ss_mfreethr(1,:)));
        tbl_subject.mfree_ss_bias_factorB(ismember(tbl_subject.thetaB,ss_mfreethr(2,:))) = -tbl_subject.errorB_iqr(ismember(tbl_subject.thetaB,ss_mfreethr(2,:)));

        %% Orientation Bias Correction for A
        % Convert angles to full angular space and radians
        theta360A = tbl_subject.thetaA_Ori * 2;  % Scale by 2 for orientation data
        tbl_subject.thetaA_cent = tbl_subject.thetaA_Ori - 90;  % Center angles around 90°

        % Create sine and cosine basis sets
        Xsin = nan(size(theta360A, 1), nbasis);
        Xcos = nan(size(theta360A, 1), nbasis);
        for b = 1:nbasis
            Xsin(:, b) = sin(deg2rad(theta360A * b));
            Xcos(:, b) = cos(deg2rad(theta360A * b));
        end

        % Fit and remove orientation bias using regression
        X              = horzcat(ones(size(Xsin, 1), 1), Xsin, Xcos);  % Include intercept
        nanout         = isnan(erroriqrA) | isnan(X(:, 2));  % Identify rows with NaN values
        beta           = pinv(X(~nanout, :)) * erroriqrA(~nanout);  % Fit model
        predictedA      = X * beta;  % Predicted error based on orientation]
        tbl_subject.errorA_ori_deb = erroriqrA - predictedA;  % Demean the errors

        %% Orientation Bias Correction for B
        % Convert angles to full angular space and radians
        theta360B = tbl_subject.thetaB * 2;  % Scale by 2 for orientation data
        tbl_subject.thetaB_cent = tbl_subject.thetaB - 90;  % Center angles around 90°

        % Create sine and cosine basis sets
        Xsin = nan(size(theta360B, 1), nbasis);
        Xcos = nan(size(theta360B, 1), nbasis);
        for b = 1:nbasis
            Xsin(:, b) = sin(deg2rad(theta360B * b));
            Xcos(:, b) = cos(deg2rad(theta360B * b));
        end

        % Fit and remove orientation bias using regression
        X              = horzcat(ones(size(Xsin, 1), 1), Xsin, Xcos);  % Include intercept
        nanout         = isnan(erroriqrB) | isnan(X(:, 2));  % Identify rows with NaN values
        beta           = pinv(X(~nanout, :)) * erroriqrB(~nanout);  % Fit model
        predictedB      = X * beta;  % Predicted error based on orientation]
        tbl_subject.errorB_ori_deb = erroriqrB - predictedB;  % Demean the errors

        %% Serial Dependence Bias Correction for A
        % 这里只选取trialB（n-1）的反应对TrialA(n)的刺激的SDE（前后差异为delta3）作为示范
        % Convert angles to full angular space
        delta360 = tbl_subject.delta4 * 2;  % Scale by 2 for orientation data
        % Create sine and cosine basis sets
        Xsin = nan(size(delta360, 1), nbasis);
        Xcos = nan(size(delta360, 1), nbasis);
        for b = 1:nbasis
            Xsin(:, b) = sin(deg2rad(delta360 * b));
            Xcos(:, b) = cos(deg2rad(delta360 * b));
        end
        % Fit and remove serial dependence bias using regression
        error          = tbl_subject.errorA_ori_deb;  % Start with errors corrected for orientation bias
        X              = horzcat(Xsin, Xcos);  % Intercept already removed above
        nanout         = isnan(error) | isnan(X(:, 2));  % Identify rows with NaN values
        beta           = pinv(X(~nanout, :)) * error(~nanout);  % Fit model
        predicted      = X * beta;  % Predicted error based on serial dependence
        tbl_subject.errorA_ori_deb_sd_deb = error - predicted;  % Demean the errors

        %% Add a normalized version of the errors
        % 这个数据应该是用来画S1（large-scale一文）的，因为我们的数据配对较多，可以只选取OriA-OriB的这个效应对作为示范；
        % 目的是为了证明我们做了cardinal bias的消除，并且这个对我们的结果没有颠覆性影响（预想结果，有待证实）；
        tbl_subject.errorB_norm = normalize(tbl_subject.errorB);
        tbl_subject.errorB_iqr_norm = normalize(tbl_subject.errorB_iqr);
        tbl_subject.errorB_ori_deb_norm = normalize(tbl_subject.errorB_ori_deb);
        %     tbl_subject.errorB_ori_deb_sd_deb_norm = normalize(tbl_subject.errorB_ori_deb_sd_deb);

        tbl_subject.errorA_norm = normalize(tbl_subject.errorA);
        tbl_subject.errorA_iqr_norm = normalize(tbl_subject.errorA_iqr);
        tbl_subject.errorA_ori_deb_norm = normalize(tbl_subject.errorA_ori_deb);
        tbl_subject.errorA_ori_deb_sd_deb_norm = normalize(tbl_subject.errorA_ori_deb_sd_deb);% 这个没做

        %     % Save model-free sd bias after cleaning
        %     tbl_subject.mfree_sd_bias_factor = nan(size(tbl_subject.delta4));
        %     tbl_subject.mfree_sd_bias_factor(ismember(tbl_subject.delta4,sd_mfreethr(1,:))) = tbl_subject.errorA_ori_deb(ismember(tbl_subject.delta4,sd_mfreethr(1,:)));
        %     tbl_subject.mfree_sd_bias_factor(ismember(tbl_subject.delta4,sd_mfreethr(2,:))) = -tbl_subject.errorA_ori_deb(ismember(tbl_subject.delta4,sd_mfreethr(2,:)));
        %     tbl_subject.mfree_sd_bias_factor(tbl_subject.delta4==0) = 0;

        % Append preprocessed data to new_tbl
        new_tbl     = vertcat(new_tbl, tbl_subject);
    end
end
master          = new_tbl;  % Update master table with preprocessed data

%% 按照large-scale的格式，再把相关变量传递回'd';这样可以沿用先前的分析文档
old_vars   = {'cue','prevdist1','prevdist2','prevdist3','prevdist4',...
    'prevdist5','prevdist52','prevdist6','prevdist62',...
    'inducerOri','resultOri2','BOri',...
    'respA','respB','distA','distB', 'resStartA', 'resDurA', 'resStartB', 'resDurB', 'sub','firstTrial','subName','subAge','subSex'};
new_vars   = {'cue','delta1','delta2','delta3','delta4',...
    'delta5','delta52','delta6','delta62',...
    'thetaA_Ori','thetaA_roted','thetaB',...
    'respA','respB','errorA','errorB','rtA_star','rtA_dur','rtB_star','rtB_dur','obs','firstTrial','subName','subAge','subSex'};
% new_vars2  = {'block','cond','study','experiment','stimulus','expnum','stimtype','studynum'};
clear d
d          = master;
d          = renamevars(d, new_vars, old_vars);

% 统计一下各个被试的剩余有效试次数以及总体空值的占比
for s1 = 1:length(Sub_IDS)
    TrialPerSub(s1) = sum(d.sub == Sub_IDS(s1) & ~isnan(d.errorA_iqr));
end
Clean_ratio1 = sum(isnan(d.errorA_iqr)) / numel(d.errorA_iqr);
Clean_ratio2 = sum(isnan(d.errorB_iqr)) / numel(d.errorB_iqr);
Clean_ratio3 = sum(isnan(d.errorB_iqr)|isnan(d.errorA_iqr)) / numel(d.errorB_iqr);
% Clean_ratio3 = sum(isnan(d.errorB_sd)|isnan(d.errorA_sd)) / numel(d.errorB_sd);
%% ================================保存数据================================
currentDir = fileparts(mfilename('fullpath'));
% currentDir = pwd;
resultsDir = fullfile(currentDir,'results');
figDir     = fullfile(resultsDir,'figures');
tableDir   = fullfile(resultsDir,'tables');
if ~exist(resultsDir,'dir')
    mkdir(resultsDir);
end
if ~exist(figDir,'dir')
    mkdir(figDir);
end
if ~exist(tableDir,'dir')
    mkdir(tableDir);
end
% 数据
tbl = master;
clear master
tbl.thetaA_Ori(tbl.thetaA_Ori==180) = 0;
tbl.thetaA_roted(tbl.thetaA_roted==180) = 0;
tbl.thetaB(tbl.thetaB==180) = 0;
tbl.delta1(tbl.delta1==-90) = 90;  % -90 和 90 等价
tbl.delta2(tbl.delta2==-90) = 90;
tbl.delta3(tbl.delta3==-90) = 90;
% 写入表格
csvPath = fullfile(tableDir,'SD_ma_master_table_BA_261108.csv');
writetable(tbl, csvPath,'Delimiter',';');
% 写入mat文件
matPath = fullfile(resultsDir,'d_data_BA_261108.mat');
save(matPath,'tbl','d');
