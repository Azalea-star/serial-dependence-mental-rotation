%% 读取数据并计算被试级误差 SD
% 绘图开关：0 = 全部；1 = A 整体；2 = A/B 整体并排；3 = B 分 cue；4 = A/B 并排。
plotChoice = 2;
savefig = 1;
onlyfig = 1;%1==不做数据分析
if ~isscalar(plotChoice) || ~ismember(plotChoice,0:4)
    error('plotChoice must be 0, 1, 2, 3, or 4.');
end

% 单独运行任一绘图节前，先运行本节。
% Trial A and B error scatter by rotation cue (sample SD, degrees).
scriptPath = mfilename('fullpath');
if isempty(scriptPath)
    scriptPath = matlab.desktop.editor.getActiveFilename;
end
outputDir = fileparts(scriptPath);
inputFile = fullfile(fileparts(outputDir), 'results', 'tables', ...
    'SD_ma_master_table_1108.csv');
data = readtable(inputFile, 'Delimiter', ';');
errorDeg = data.errorA_ori_deb;%errorA_ori_deb_sd_deb;
subjects = unique(data.obs(isfinite(data.obs)));
cues = [-30 0 30];
% Use the same eligible AB pairs for both cue panels.
validPair = isfinite(data.errorA_ori_deb) & isfinite(data.errorB_ori_deb) & ...
    isfinite(data.delta1) & isfinite(data.delta2);
counts = zeros(numel(subjects), 4);
scatterDeg = nan(numel(subjects), 4);

for i = 1:numel(subjects)
    subjectRows = data.obs == subjects(i) & isfinite(errorDeg);
    for j = 1:4
        rows = subjectRows;
        if j > 1
            rows = rows & validPair & data.cue == cues(j-1);
        end
        counts(i,j) = nnz(rows);
        if counts(i,j) >= 2
            scatterDeg(i,j) = std(errorDeg(rows), 0);
        end
    end
end

summary = array2table([subjects counts scatterDeg], 'VariableNames', ...
    {'obs','n_overall','n_minus30','n_zero','n_plus30', ...
    'sd_overall_deg','sd_minus30_deg','sd_zero_deg','sd_plus30_deg'});
writetable(summary, fullfile(outputDir, 'error_scatter_by_participant.csv'));


% The same row's A cue is the preceding cue for B.
bSubjects = subjects;
bCounts = counts(:,2:4);
bScatter = nan(size(bCounts));
for i = 1:numel(subjects)
    for j = 1:numel(cues)
        rows = validPair & data.obs == subjects(i) & data.cue == cues(j);
        if bCounts(i,j) >= 2
            bScatter(i,j) = std(data.errorB_ori_deb(rows), 0);
        end
    end
end
bSummary = table(repmat(bSubjects,numel(cues),1), ...
    repelem(cues(:),numel(bSubjects)), bCounts(:), bScatter(:), ...
    'VariableNames', {'obs','previous_A_cue_deg','n_B_trials','B_error_SD_deg'});
writetable(sortrows(bSummary,{'obs','previous_A_cue_deg'}), ...
    fullfile(outputDir,'error_scatter_B_by_previous_A_cue.csv'));
%% 描述统计：总体及三个 cue 条件下的被试级 error scatter
if onlyfig ==0
    % 每位被试先计算误差 SD，再对被试级 SD 汇总。
    % MeanErrorSD 是反应误差 SD 的组均值；BetweenSubjectSD 是这些 SD 的被试间变异。
    % 95% CI 对应被试级 SD 的组均值，使用 t 分布计算。
    bOverallScatter = nan(numel(subjects),1);
    for si = 1:numel(subjects)
        rows = data.obs == subjects(si) & isfinite(data.errorB_ori_deb);
        if nnz(rows) >= 2
            bOverallScatter(si) = std(data.errorB_ori_deb(rows),0);
        end
    end

    descriptiveValues = [scatterDeg(:,1), scatterDeg(:,2:4), bOverallScatter, bScatter];
    trialName = {'A';'A';'A';'A';'B';'B';'B';'B'};
    conditionName = {'Overall';'-30';'0';'+30';'Overall';'-30';'0';'+30'};
    nSubjects = zeros(8,1);
    meanErrorSD = nan(8,1);
    betweenSubjectSD = nan(8,1);
    semErrorSD = nan(8,1);
    medianErrorSD = nan(8,1);
    quartile25 = nan(8,1);
    quartile75 = nan(8,1);
    meanCILower = nan(8,1);
    meanCIUpper = nan(8,1);

    for gi = 1:size(descriptiveValues,2)
        valuesNow = descriptiveValues(:,gi);
        valuesNow = valuesNow(isfinite(valuesNow));
        nSubjects(gi) = numel(valuesNow);
        if isempty(valuesNow)
            continue
        end
        meanErrorSD(gi) = mean(valuesNow);
        medianErrorSD(gi) = median(valuesNow);
        quartile25(gi) = quantile(valuesNow,0.25);
        quartile75(gi) = quantile(valuesNow,0.75);
        if nSubjects(gi) >= 2
            betweenSubjectSD(gi) = std(valuesNow,0);
            semErrorSD(gi) = betweenSubjectSD(gi)/sqrt(nSubjects(gi));
            ciHalfWidth = tinv(0.975,nSubjects(gi)-1)*semErrorSD(gi);
            meanCILower(gi) = meanErrorSD(gi)-ciHalfWidth;
            meanCIUpper(gi) = meanErrorSD(gi)+ciHalfWidth;
        end
    end

    descriptiveTable = table(trialName,conditionName,nSubjects,meanErrorSD, ...
        betweenSubjectSD,semErrorSD,medianErrorSD,quartile25,quartile75, ...
        meanCILower,meanCIUpper,'VariableNames', ...
        {'Trial','Cue','N','MeanErrorSD','BetweenSubjectSD','SEM', ...
        'MedianErrorSD','Q25','Q75','MeanCI95Lower','MeanCI95Upper'});
    disp('Error scatter descriptive statistics (degrees):');
    disp(descriptiveTable);
    writetable(descriptiveTable,fullfile(outputDir,'error_scatter_descriptives.csv'));

    % 描述统计按每列有效值汇总；重复测量 ANOVA 只纳入三个 cue 都有 SD 的被试。
    % 这里分析的因变量是被试级误差 SD，三个 cue 是同一被试的重复测量。
    % 两项 ANOVA 独立于 plotChoice，每次运行完整脚本都会重新计算。

    %% Trial A：三个 cue 的单因素重复测量方差分析
    anovaValuesA = scatterDeg(:,2:4);
    completeA = all(isfinite(anovaValuesA),2);
    anovaInputA = array2table(anovaValuesA(completeA,:), ...
        'VariableNames',{'Minus30','Zero','Plus30'});
    anovaSubjectsA = subjects(completeA);
    if height(anovaInputA) < 3
        error('Trial A requires at least three participants with complete cue data.');
    end
    fprintf('\nTrial A: %d complete participants; %d excluded for missing cue SD.\n', ...
        nnz(completeA),nnz(~completeA));
    % Cue 为分类的被试内因素，避免将 -30、0、+30 当作线性连续预测量。
    withinDesignA = table(categorical({'Minus30';'Zero';'Plus30'}), ...
        'VariableNames',{'Cue'});
    rmA = fitrm(anovaInputA,'Minus30-Plus30 ~ 1','WithinDesign',withinDesignA);
    ranovaA = ranova(rmA,'WithinModel','Cue');
    mauchlyA = mauchly(rmA);
    epsilonA = epsilon(rmA);
    % R2021a 的 ranova 数值列可能是 double 子类，转为普通 double 便于导出。
    tablesA = {ranovaA,mauchlyA,epsilonA};
    for tableIndex = 1:numel(tablesA)
        numericTable = tablesA{tableIndex};
        for columnIndex = 1:width(numericTable)
            columnName = numericTable.Properties.VariableNames{columnIndex};
            sourceColumn = numericTable.(columnName);
            doubleColumn = double(sourceColumn);
            if isa(sourceColumn,'internal.stats.DoubleTableColumn')
                doubleColumn(sourceColumn.absent) = NaN;
            end
            numericTable.(columnName) = doubleColumn;
        end
        tablesA{tableIndex} = numericTable;
    end
    ranovaA = tablesA{1};
    mauchlyA = tablesA{2};
    epsilonA = tablesA{3};

    disp(ranovaA);
    disp(mauchlyA);
    disp(epsilonA);
    writetable(ranovaA,fullfile(outputDir,'error_scatter_A_ranova.csv'),'WriteRowNames',true);
    writetable(mauchlyA,fullfile(outputDir,'error_scatter_A_mauchly.csv'),'WriteRowNames',true);
    writetable(epsilonA,fullfile(outputDir,'error_scatter_A_epsilon.csv'),'WriteRowNames',true);
    writetable(addvars(anovaInputA,anovaSubjectsA,'Before',1,'NewVariableNames','obs'), ...
        fullfile(outputDir,'error_scatter_A_anova_input.csv'));

    % 汇报原始 F 检验、GG 校正后的自由度和 p 值，以及偏 eta 平方。
    effectRowA = find(strcmp(ranovaA.Properties.RowNames,'(Intercept):Cue'),1);
    errorRowA = find(strcmp(ranovaA.Properties.RowNames,'Error(Cue)'),1);
    if isempty(effectRowA) || isempty(errorRowA)
        error('Trial A: expected Cue effect/error rows were not returned by ranova.');
    end
    fValueA = ranovaA.F(effectRowA);
    dfEffectA = ranovaA.DF(effectRowA);
    dfErrorA = ranovaA.DF(errorRowA);
    pRawA = ranovaA.pValue(effectRowA);
    pGGA = ranovaA.pValueGG(effectRowA);
    epsGGA = epsilonA.GreenhouseGeisser(1);
    partialEtaSquaredA = ranovaA.SumSq(effectRowA) / ...
        (ranovaA.SumSq(effectRowA)+ranovaA.SumSq(errorRowA));
    fprintf('Trial A: F(%g,%g) = %.4f, p = %.6g, partial eta squared = %.4f\n', ...
        dfEffectA,dfErrorA,fValueA,pRawA,partialEtaSquaredA);
    fprintf('Trial A, GG corrected: F(%.3f,%.3f) = %.4f, p_GG = %.6g, epsilon = %.4f\n', ...
        dfEffectA*epsGGA,dfErrorA*epsGGA,fValueA,pGGA,epsGGA);

    %% Trial B：三个 cue 的单因素重复测量方差分析
    completeB = all(isfinite(bScatter),2);
    anovaInputB = array2table(bScatter(completeB,:), ...
        'VariableNames',{'Minus30','Zero','Plus30'});
    anovaSubjectsB = subjects(completeB);
    if height(anovaInputB) < 3
        error('Trial B requires at least three participants with complete cue data.');
    end
    fprintf('\nTrial B: %d complete participants; %d excluded for missing cue SD.\n', ...
        nnz(completeB),nnz(~completeB));
    % Cue 为分类的被试内因素，避免将 -30、0、+30 当作线性连续预测量。
    withinDesignB = table(categorical({'Minus30';'Zero';'Plus30'}), ...
        'VariableNames',{'Cue'});
    rmB = fitrm(anovaInputB,'Minus30-Plus30 ~ 1','WithinDesign',withinDesignB);
    ranovaB = ranova(rmB,'WithinModel','Cue');
    mauchlyB = mauchly(rmB);
    epsilonB = epsilon(rmB);
    % R2021a 的 ranova 数值列可能是 double 子类，转为普通 double 便于导出。
    tablesB = {ranovaB,mauchlyB,epsilonB};
    for tableIndex = 1:numel(tablesB)
        numericTable = tablesB{tableIndex};
        for columnIndex = 1:width(numericTable)
            columnName = numericTable.Properties.VariableNames{columnIndex};
            sourceColumn = numericTable.(columnName);
            doubleColumn = double(sourceColumn);
            if isa(sourceColumn,'internal.stats.DoubleTableColumn')
                doubleColumn(sourceColumn.absent) = NaN;
            end
            numericTable.(columnName) = doubleColumn;
        end
        tablesB{tableIndex} = numericTable;
    end
    ranovaB = tablesB{1};
    mauchlyB = tablesB{2};
    epsilonB = tablesB{3};

    disp(ranovaB);
    disp(mauchlyB);
    disp(epsilonB);
    writetable(ranovaB,fullfile(outputDir,'error_scatter_B_ranova.csv'),'WriteRowNames',true);
    writetable(mauchlyB,fullfile(outputDir,'error_scatter_B_mauchly.csv'),'WriteRowNames',true);
    writetable(epsilonB,fullfile(outputDir,'error_scatter_B_epsilon.csv'),'WriteRowNames',true);
    writetable(addvars(anovaInputB,anovaSubjectsB,'Before',1,'NewVariableNames','obs'), ...
        fullfile(outputDir,'error_scatter_B_anova_input.csv'));

    % 汇报原始 F 检验、GG 校正后的自由度和 p 值，以及偏 eta 平方。
    effectRowB = find(strcmp(ranovaB.Properties.RowNames,'(Intercept):Cue'),1);
    errorRowB = find(strcmp(ranovaB.Properties.RowNames,'Error(Cue)'),1);
    if isempty(effectRowB) || isempty(errorRowB)
        error('Trial B: expected Cue effect/error rows were not returned by ranova.');
    end
    fValueB = ranovaB.F(effectRowB);
    dfEffectB = ranovaB.DF(effectRowB);
    dfErrorB = ranovaB.DF(errorRowB);
    pRawB = ranovaB.pValue(effectRowB);
    pGGB = ranovaB.pValueGG(effectRowB);
    epsGGB = epsilonB.GreenhouseGeisser(1);
    partialEtaSquaredB = ranovaB.SumSq(effectRowB) / ...
        (ranovaB.SumSq(effectRowB)+ranovaB.SumSq(errorRowB));
    fprintf('Trial B: F(%g,%g) = %.4f, p = %.6g, partial eta squared = %.4f\n', ...
        dfEffectB,dfErrorB,fValueB,pRawB,partialEtaSquaredB);
    fprintf('Trial B, GG corrected: F(%.3f,%.3f) = %.4f, p_GG = %.6g, epsilon = %.4f\n', ...
        dfEffectB*epsGGB,dfErrorB*epsGGB,fValueB,pGGB,epsGGB);

    % ANOVA 汇总。P_GG 为球形性校正后的 p 值，并非多重比较校正。
    anovaSummary = table({'A';'B'},[nnz(completeA);nnz(completeB)], ...
        [fValueA;fValueB],[dfEffectA;dfEffectB],[dfErrorA;dfErrorB], ...
        [pRawA;pRawB],[epsGGA;epsGGB],[dfEffectA*epsGGA;dfEffectB*epsGGB], ...
        [dfErrorA*epsGGA;dfErrorB*epsGGB],[pGGA;pGGB], ...
        [partialEtaSquaredA;partialEtaSquaredB], ...
        'VariableNames',{'Trial','N','F','DF1','DF2','P_Uncorrected', ...
        'Epsilon_GG','DF1_GG','DF2_GG','P_GG','PartialEtaSquared'});
    disp('Repeated measures ANOVA summary:');
    disp(anovaSummary);
    writetable(anovaSummary,fullfile(outputDir,'error_scatter_anova_summary.csv'));


    %% A、B 各三个 cue 的双侧配对比较
    % 对六次比较统一进行 Holm 校正；差值 CI 是未经多重比较校正的 95% CI。
    cuePairs = [1 2; 1 3; 2 3];
    pairwiseTrial = repelem({'A';'B'},3);
    firstCue = repmat(cues(cuePairs(:,1))',2,1);
    secondCue = repmat(cues(cuePairs(:,2))',2,1);
    pairN = zeros(6,1);
    differenceMean = nan(6,1);
    differenceCILower = nan(6,1);
    differenceCIUpper = nan(6,1);
    pairT = nan(6,1);
    pairDF = nan(6,1);
    pairPRaw = nan(6,1);
    pairDz = nan(6,1);
    trialValues = {anovaValuesA,bScatter};
    for trialIndex = 1:2
        comparisonValues = trialValues{trialIndex};
        for comparisonIndex = 1:3
            rowIndex = (trialIndex-1)*3+comparisonIndex;
            x = comparisonValues(:,cuePairs(comparisonIndex,1));
            y = comparisonValues(:,cuePairs(comparisonIndex,2));
            validComparison = isfinite(x) & isfinite(y);
            difference = x(validComparison)-y(validComparison);
            pairN(rowIndex) = numel(difference);
            if pairN(rowIndex) < 2
                error('Insufficient paired observations for cue comparison.');
            end
            [~,pairPRaw(rowIndex),differenceCI,pairStats] = ttest(difference);
            differenceMean(rowIndex) = mean(difference);
            differenceCILower(rowIndex) = differenceCI(1);
            differenceCIUpper(rowIndex) = differenceCI(2);
            pairT(rowIndex) = pairStats.tstat;
            pairDF(rowIndex) = pairStats.df;
            pairDz(rowIndex) = mean(difference)/std(difference,0);
        end
    end
    [sortedP,sortOrder] = sort(pairPRaw);
    sortedAdjustedP = cummax((6:-1:1)'.*sortedP);
    pairPHolm = nan(6,1);
    pairPHolm(sortOrder) = min(sortedAdjustedP,1);
    pairwiseTable = table(pairwiseTrial,firstCue,secondCue,pairN,differenceMean, ...
        differenceCILower,differenceCIUpper,pairT,pairDF,pairPRaw,pairPHolm,pairDz, ...
        'VariableNames',{'Trial','FirstCue','SecondCue','N','MeanDifference', ...
        'CI95Lower','CI95Upper','T','DF','P_Raw','P_HolmSix','CohensDz'});
    disp('Paired cue comparisons (first cue minus second cue):');
    disp(pairwiseTable);
    writetable(pairwiseTable,fullfile(outputDir,'error_scatter_paired_comparisons.csv'));

end
%% 图 1 Trial A 整体误差散布
if plotChoice == 0 || plotChoice == 1
    % 图幅（厘米）、文字和导出设置
    figureUnits = 'centimeters';
    figureWidth = 10;
    figureHeight = 4.5;
    axisFont = 'Helvetica';
    axisFontSize = 7;
    labelFont = 'AvantGarde';
    labelFontSize = 9;
    titleFontSize = 9;
    resolution = 500;
    heading = 'Trial A: overall error scatter';
    outputName = 'error_scatter_overall.png';
    figureHandle = figure;
    set(gcf,'Color',[1 1 1],'Units',figureUnits, ...
        'Position',[1 1 figureWidth figureHeight]);
    ax = axes('Parent',figureHandle);
    values = scatterDeg(:,1);
    labels = {'Overall'};
    colors = [0.30 0.40 0.52];
    % 逐组绘制核密度、箱线和被试散点
    nGroups = size(values,2);
    hold(ax,'on');
    for j = 1:nGroups
        x = sort(values(isfinite(values(:,j)),j));
        y = nGroups-j+1;
        color = colors(j,:);
        if isempty(x)
            continue
        end
        if range(x) > 0
            gridX = linspace(min(x),max(x),100);
            density = ksdensity(x,gridX,'Bandwidth',0.1*range(x));
            height = 0.32*density/max(density);
            patch(ax,[gridX fliplr(gridX)],[y+height y+zeros(size(gridX))], ...
                color,'FaceAlpha',0.30,'EdgeColor',color,'LineWidth',0.5);
        end
        q = quantile(x,[0.25 0.5 0.75]);
        span = q(3)-q(1);
        inside = x(x >= q(1)-1.5*span & x <= q(3)+1.5*span);
        boxY = y-0.09;
        line(ax,[inside(1) inside(end)],[boxY boxY],'Color',color,'LineWidth',0.5);
        patch(ax,q([1 3 3 1]),boxY+[-0.045 -0.045 0.045 0.045], ...
            color,'FaceAlpha',0.30,'EdgeColor',color,'LineWidth',0.5);
        scatter(ax,q(2),boxY,30,'w','filled','MarkerEdgeColor',color,'LineWidth',0.5);
        jitter = 0.09*(mod((1:numel(x))'*0.61803398875,1)-0.5);
        scatter(ax,x,y-0.25+jitter,18,color,'filled','MarkerFaceAlpha',0.75);
    end
    yticks(ax,1:nGroups);
    yticklabels(ax,flip(labels));
    ylim(ax,[0.55 nGroups+0.48]);
    % 坐标轴和文字
    set(gca, 'Box','off','LineWidth',0.5, ...
        'XGrid','off','YGrid','off','TickDir','in','TickLength',[.01 .01], ...
        'XColor',[.1 .1 .1],'YColor',[.1 .1 .1], ...
        'FontName',axisFont,'FontSize',axisFontSize);
    hXLabel = xlabel('Error SD (°)');
    set(hXLabel,'FontName',labelFont,'FontSize',labelFontSize);
    title(heading,'FontName',axisFont,'FontSize',titleFontSize,'FontWeight','normal');
    if savefig==1
        exportgraphics(figureHandle,fullfile(outputDir,outputName), ...
            'ContentType','image','Resolution',resolution);
    end
end

%% 图 2 Trial A 和 Trial B 的整体误差散布并排比较
if plotChoice == 0 || plotChoice == 2
    % 图幅（厘米）、文字和导出设置
    figureUnits = 'centimeters';
    figureWidth = 17;
    figureHeight = 5;
    axisFont = 'Helvetica';
    axisFontSize = 7;
    labelFont = 'AvantGarde';
    labelFontSize = 9;
    titleFontSize = 9;
    resolution = 500;
    figureHandle = figure;
    set(gcf,'Color',[1 1 1],'Units',figureUnits, ...
        'Position',[1 1 figureWidth figureHeight]);
    % % 尺寸调试
    % set(gcf,'Color',[1 1 1],'Units',figureUnits, 'Position',[1 1 17 5]);
    panelValues = {scatterDeg(:,1), bOverallScatter};
    panelTitles = {'Trial A: overall error scatter','Trial B: overall error scatter'};
    labels = {'Overall'};
    colors = [0.30 0.40 0.52];
    axAB = gobjects(1,2);
    for panel = 1:2
        ax = subplot(1,2,panel,'Parent',figureHandle);
        axAB(panel) = ax;
        values = panelValues{panel};
        heading = panelTitles{panel};
        nGroups = size(values,2);
        hold(ax,'on');
        for j = 1:nGroups
            x = sort(values(isfinite(values(:,j)),j));
            y = nGroups-j+1;
            color = colors(j,:);
            if isempty(x)
                continue
            end
            if range(x) > 0
                gridX = linspace(min(x),max(x),100);
                density = ksdensity(x,gridX,'Bandwidth',0.1*range(x));
                height = 0.32*density/max(density);
                patch(ax,[gridX fliplr(gridX)],[y+height y+zeros(size(gridX))], ...
                    color,'FaceAlpha',0.30,'EdgeColor',color,'LineWidth',0.5);
            end
            q = quantile(x,[0.25 0.5 0.75]);
            span = q(3)-q(1);
            inside = x(x >= q(1)-1.5*span & x <= q(3)+1.5*span);
            boxY = y-0.09;
            line(ax,[inside(1) inside(end)],[boxY boxY],'Color',color,'LineWidth',0.5);
            patch(ax,q([1 3 3 1]),boxY+[-0.045 -0.045 0.045 0.045], ...
                color,'FaceAlpha',0.30,'EdgeColor',color,'LineWidth',0.5);
            scatter(ax,q(2),boxY,30,'w','filled','MarkerEdgeColor',color,'LineWidth',0.5);
            jitter = 0.09*(mod((1:numel(x))'*0.61803398875,1)-0.5);
            scatter(ax,x,y-0.25+jitter,18,color,'filled','MarkerFaceAlpha',0.75);
        end
        yticks(ax,1:nGroups);
        yticklabels(ax,flip(labels));
        ylim(ax,[0.55 nGroups+0.48]);
        % 坐标轴和文字
        set(gca, 'Box','off','LineWidth',0.5, ...
            'XGrid','off','YGrid','off','TickDir','in','TickLength',[.01 .01], ...
            'XColor',[.1 .1 .1],'YColor',[.1 .1 .1], ...
            'FontName',axisFont,'FontSize',axisFontSize);
        hXLabel = xlabel('Error SD (°)');
        set(hXLabel,'FontName',labelFont,'FontSize',labelFontSize);
        title(heading,'FontName',axisFont,'FontSize',titleFontSize,'FontWeight','normal');
    end
    % 两个面板使用相同的误差 SD 横轴范围
    limitsA = xlim(axAB(1));
    limitsB = xlim(axAB(2));
    linkaxes(axAB,'x');
    xlim(axAB(1),[min(limitsA(1),limitsB(1)) max(limitsA(2),limitsB(2))]);
    if savefig==1
        exportgraphics(figureHandle,fullfile(outputDir,'error_scatter_A_B_overall.png'), ...
            'ContentType','image','Resolution',resolution);
    end
end

%% 图 3 Trial B 按前一次 A 的旋转 cue 分组
if plotChoice == 0 || plotChoice == 3
    % 图幅（厘米）、文字和导出设置
    figureUnits = 'centimeters';
    figureWidth = 10;
    figureHeight = 6.5;
    axisFont = 'Helvetica';
    axisFontSize = 7;
    labelFont = 'AvantGarde';
    labelFontSize = 9;
    titleFontSize = 9;
    resolution = 500;
    heading = 'Trial B: error scatter by preceding A cue';
    outputName = 'error_scatter_B_by_previous_A_cue.png';
    figureHandle = figure;
    set(gcf,'Color',[1 1 1],'Units',figureUnits, ...
        'Position',[1 1 figureWidth figureHeight]);
    ax = axes('Parent',figureHandle);
    values = bScatter;
    labels = {'-30°','0°','+30°'};
    colors = [121 147 81; 167 212 119; 255 116 139]/255;
    % 逐组绘制核密度、箱线和被试散点
    nGroups = size(values,2);
    hold(ax,'on');
    for j = 1:nGroups
        x = sort(values(isfinite(values(:,j)),j));
        y = nGroups-j+1;
        color = colors(j,:);
        if isempty(x)
            continue
        end
        if range(x) > 0
            gridX = linspace(min(x),max(x),100);
            density = ksdensity(x,gridX,'Bandwidth',0.1*range(x));
            height = 0.32*density/max(density);
            patch(ax,[gridX fliplr(gridX)],[y+height y+zeros(size(gridX))], ...
                color,'FaceAlpha',0.30,'EdgeColor',color,'LineWidth',0.5);
        end
        q = quantile(x,[0.25 0.5 0.75]);
        span = q(3)-q(1);
        inside = x(x >= q(1)-1.5*span & x <= q(3)+1.5*span);
        boxY = y-0.09;
        line(ax,[inside(1) inside(end)],[boxY boxY],'Color',color,'LineWidth',0.5);
        patch(ax,q([1 3 3 1]),boxY+[-0.045 -0.045 0.045 0.045], ...
            color,'FaceAlpha',0.30,'EdgeColor',color,'LineWidth',0.5);
        scatter(ax,q(2),boxY,30,'w','filled','MarkerEdgeColor',color,'LineWidth',0.5);
        jitter = 0.09*(mod((1:numel(x))'*0.61803398875,1)-0.5);
        scatter(ax,x,y-0.25+jitter,18,color,'filled','MarkerFaceAlpha',0.75);
    end
    yticks(ax,1:nGroups);
    yticklabels(ax,flip(labels));
    ylim(ax,[0.55 nGroups+0.48]);
    % 坐标轴和文字
    set(gca, 'Box','off','LineWidth',0.5, ...
        'XGrid','off','YGrid','off','TickDir','in','TickLength',[.01 .01], ...
        'XColor',[.1 .1 .1],'YColor',[.1 .1 .1], ...
        'FontName',axisFont,'FontSize',axisFontSize);
    hXLabel = xlabel('Error SD (°)');
    set(hXLabel,'FontName',labelFont,'FontSize',labelFontSize);
    title(heading,'FontName',axisFont,'FontSize',titleFontSize,'FontWeight','normal');
    if savefig==1
        exportgraphics(figureHandle,fullfile(outputDir,outputName), ...
            'ContentType','image','Resolution',resolution);
    end
end

%% 图 4 Trial A 和 Trial B 按 cue 并排比较
if plotChoice == 0 || plotChoice == 4
    % 图幅（厘米）、文字和导出设置
    figureUnits = 'centimeters';
    figureWidth = 17;
    figureHeight = 5;
    axisFont = 'Helvetica';
    axisFontSize = 7;
    labelFont = 'AvantGarde';
    labelFontSize = 9;
    titleFontSize = 9;
    resolution = 500;
    figureHandle = figure;
    set(gcf,'Color',[1 1 1],'Units',figureUnits, ...
        'Position',[1 1 figureWidth figureHeight]);
    % % 尺寸调试
    % set(gcf,'Color',[1 1 1],'Units',figureUnits, 'Position',[1 1 17 5]);
    panelValues = {scatterDeg(:,2:4), bScatter};
    panelTitles = {'Trial A: current A cue','Trial B: preceding A cue'};
    labels = {'-30°','0°','+30°'};
    colors = [121 147 81; 167 212 119; 255 116 139]/255;
    axAB = gobjects(1,2);
    for panel = 1:2
        ax = subplot(1,2,panel,'Parent',figureHandle);
        axAB(panel) = ax;
        values = panelValues{panel};
        heading = panelTitles{panel};
        nGroups = size(values,2);
        hold(ax,'on');
        for j = 1:nGroups
            x = sort(values(isfinite(values(:,j)),j));
            y = nGroups-j+1;
            color = colors(j,:);
            if isempty(x)
                continue
            end
            if range(x) > 0
                gridX = linspace(min(x),max(x),100);
                density = ksdensity(x,gridX,'Bandwidth',0.1*range(x));
                height = 0.32*density/max(density);
                patch(ax,[gridX fliplr(gridX)],[y+height y+zeros(size(gridX))], ...
                    color,'FaceAlpha',0.30,'EdgeColor',color,'LineWidth',0.5);
            end
            q = quantile(x,[0.25 0.5 0.75]);
            span = q(3)-q(1);
            inside = x(x >= q(1)-1.5*span & x <= q(3)+1.5*span);
            boxY = y-0.09;
            line(ax,[inside(1) inside(end)],[boxY boxY],'Color',color,'LineWidth',0.5);
            patch(ax,q([1 3 3 1]),boxY+[-0.045 -0.045 0.045 0.045], ...
                color,'FaceAlpha',0.30,'EdgeColor',color,'LineWidth',0.5);
            scatter(ax,q(2),boxY,30,'w','filled','MarkerEdgeColor',color,'LineWidth',0.5);
            jitter = 0.09*(mod((1:numel(x))'*0.61803398875,1)-0.5);
            scatter(ax,x,y-0.25+jitter,18,color,'filled','MarkerFaceAlpha',0.75);
        end
        yticks(ax,1:nGroups);
        yticklabels(ax,flip(labels));
        ylim(ax,[0.55 nGroups+0.48]);
        % 坐标轴和文字
        set(gca, 'Box','off','LineWidth',0.5, ...
            'XGrid','off','YGrid','off','TickDir','in','TickLength',[.01 .01], ...
            'XColor',[.1 .1 .1],'YColor',[.1 .1 .1], ...
            'FontName',axisFont,'FontSize',axisFontSize);
        hXLabel = xlabel('Error SD (°)');
        set(hXLabel,'FontName',labelFont,'FontSize',labelFontSize);
        title(heading,'FontName',axisFont,'FontSize',titleFontSize,'FontWeight','normal');
    end
    % 两个面板使用相同的误差 SD 横轴范围
    limitsA = xlim(axAB(1));
    limitsB = xlim(axAB(2));
    linkaxes(axAB,'x');
    xlim(axAB(1),[min(limitsA(1),limitsB(1)) max(limitsA(2),limitsB(2))]);
    if savefig==1
        exportgraphics(figureHandle,fullfile(outputDir,'error_scatter_A_B_by_cue.png'), ...
            'ContentType','image','Resolution',resolution);
    end
end
