%% 导入变量
clc
clear
targetFolder = fileparts(mfilename('fullpath'));
filePath = fullfile(targetFolder,'results', 'd_data_1108.mat');
load(filePath)

Sub_IDS = 1:22;
% 可以剔除在预处理之后剩余试次量少于200的被试，但是对比结果感觉差不多
% toRemove = [6, 16, 21];
% Sub_IDS = Sub_IDS(~ismember(Sub_IDS, toRemove));

%%
% % 查看试次nA的各个条件下，试次nA与nB的平均反应
% % 因为方向刺激的循环问题，所以这个统计不太适合。
% % 比如在正确答案在180时，有时候反应是170，有时候反应是10（越界了），这样一平均就会出现问题
% % 所以新建一个d.respA2来代替
d.respA2=d.respA;
indx1=find(d.resultOri_orig==180);
indx2=find(d.resultOri_orig==0);
indx3=find(d.resultOri_orig==-30);

for ii=1:length(indx1)
    indx1v=indx1(ii);
    if d.respA2(indx1v)<90
        d.respA2(indx1v)=d.respA2(indx1v)+180;
    end
end
for ii=1:length(indx2)
    indx2v=indx2(ii);
    if d.respA2(indx2v)>90
        d.respA2(indx2v)=d.respA2(indx2v)-180;
    end
end
for ii=1:length(indx3)
    indx3v=indx3(ii);
    if d.respA2(indx3v)>60
        d.respA2(indx3v)=d.respA2(indx3v)-180;
    end
end

%==========================分条件计算均值==========================
xI = 0:30:150;
XC = [30,0,-30];
mean1=[]; mean2=[]; mean3=[]; mean4=[];mean_S=[];
mean12=[];mean22=[];mean32=[];mean42=[];
% 行—操作数；列—运算
for s = 1:length(Sub_IDS)
    ttd1 = d(d.sub==s,:);
    for s1 = 1:length(xI)
        for s2 = 1:length(XC)
            idx = (ttd1.inducerOri==xI(s1)) & (ttd1.cue==XC(s2));

            mean1(s1,s2)  = mean(ttd1.respA2(idx),'omitnan');
            mean2(s1,s2)  = mean(ttd1.distA(idx),'omitnan');% errorA_ori_deb_norm
            mean3(s1,s2)  = mean(ttd1.respB(idx),'omitnan');
            mean4(s1,s2)  = mean(ttd1.distB(idx),'omitnan');
            mean_S(s1,s2) = xI(s1)+XC(s2);
            mean_S2(s1,s2)= 90;
        end
    end
    mean12(:,:,s) = mean1;
    mean22(:,:,s) = mean2;
    mean32(:,:,s) = mean3;
    mean42(:,:,s) = mean4;
    mean_S        = mean_S;
    mean_S2       = mean_S2;
end
% B 平均各个被试的均值
mean33=mean(mean32,3);%均值
std33 = std(mean32, 0, 3);%标准差
n = size(mean32, 3); %被试量
se13 = std33 ./ sqrt(n); % 标准误

%% 画图
% A 平均各个被试的反应均值
mean13=mean(mean12,3);%均值
std13 = std(mean12, 0, 3);%标准差
n = size(mean12, 3); %被试量
se13 = std13 ./ sqrt(n); % 标准误

% A2 平均各个被试的误差均值
mean23=mean(mean22,3);%均值
std23 = std(mean22, 0, 3);%标准差
n = size(mean22, 3); %被试量
se23 = std23 ./ sqrt(n); % 标准误

figureHandle = figure;
subplot(1,2,1)
% colors = [161,169,208;240,152,140;150,204,203]/255; % 生成与数据列数匹配的颜色矩阵
% colors = [255, 116, 139;167, 212, 119;228, 241, 172]/255;
colors = [255, 116, 139;167, 212, 119;121, 147, 81]/255;
for pi = 1:size(mean13, 2)
    errorbar(xI, mean13(:, pi), se13(:, pi), 'Color', colors(pi, :), 'LineWidth', 1);
    hold on
end

plot(xI, mean_S, 'o-', 'LineWidth', 0.5, 'MarkerSize', 2, ...
     'LineStyle', '--', 'Color', [0.6 0.6 0.6]);

% 坐标区调整
set(gca,'Box','off',...                    % 边框
    'LineWidth',0.5,...                                     % 线宽
    'XGrid', 'off', 'YGrid', 'off', ...                     % 网格
    'TickDir', 'in', 'TickLength', [.01 .01], ...           % 刻度
    'XMinorTick', 'off', 'YMinorTick', 'off', ...           % 小刻度
    'XColor', [.1 .1 .1],  'YColor',[.1 .1 .1],...          % 坐标轴颜色
    'XTick', [0:30:150],...
    'Xlim' , [-10 160], ...                                  % 坐标轴范围
    'YTick', -30:30:200,...                                  % 刻度位置、间隔
    'Ylim' , [-50 200], ...    %-6:1:6                        % 坐标轴范围[16 22]
    'Xticklabel',{[0:30:150]},...% X坐标轴刻度标签
    'Yticklabel',{'150' [0:30:200]})
% 标题和图例
% hTitle = title('MultiStackBar');
hXLabel = xlabel('Initial stimulus in Trial A (°)');
hYLabel = ylabel('Average response in Trial A(°)');%error
hLegend = legend('cue=+30','cue=0', 'cue=-30');
hLegend.ItemTokenSize = [5, 5]; % 调整图例标记大小
set(hLegend, 'EdgeColor', 'none');
set(hLegend, 'Location', 'southeast');%northeastoutside
% Legend位置微调
% % P = hLegend.Position;
% % hLegend.Position = P + [0.01 -0.5 0 0];

% 字体和字号
set([hYLabel], 'FontName','AvantGarde')
set([hYLabel], 'FontSize', 9)
set(gca, 'FontName', 'Helvetica')
set(gca, 'FontSize', 7)

subplot(1,2,2)
for pi = 1:size(mean23, 2)
    errorbar(xI, mean23(:, pi), se23(:, pi), 'Color', colors(pi, :), 'LineWidth', 1);
    hold on
end

% %加一条均值虚线
% mean_col = mean(mean23, 2);s
% plot(xI, mean_col, '--', 'Color', [0 0 0], 'LineWidth', 0.5);
% hold on



% plot(xI, mean_S, 'o-', 'LineWidth', 0.5, 'MarkerSize', 2, ...
%      'LineStyle', '--', 'Color', [0.6 0.6 0.6]);

% 坐标区调整
set(gca,'Box','off',...                    % 边框
    'LineWidth',0.5,...                                     % 线宽
    'XGrid', 'off', 'YGrid', 'off', ...                     % 网格
    'TickDir', 'in', 'TickLength', [.01 .01], ...           % 刻度
    'XMinorTick', 'off', 'YMinorTick', 'off', ...           % 小刻度
    'XColor', [.1 .1 .1],  'YColor',[.1 .1 .1],...          % 坐标轴颜色
    'XTick', [0:30:150],...
    'Xlim' , [-10 160], ...                                  % 坐标轴范围
    'YTick', -30:5:30,...                                  % 刻度位置、间隔
    'Ylim' , [-15 15], ...    %-6:1:6                        % 坐标轴范围[16 22]
    'Xticklabel',{[0:30:150]},...% X坐标轴刻度标签
    'Yticklabel',{[-30:5:30]})
% 标题和图例
hXLabel = xlabel('Initial stimulus in Trial A (°)');
hYLabel = ylabel('Average response error in Trial A(°)');%error
% 字体和字号
set([hXLabel, hYLabel], 'FontName','AvantGarde')
set([hXLabel, hYLabel], 'FontSize', 9)
set(gca, 'FontName', 'Helvetica')
set(gca, 'FontSize', 7)
% 背景颜色
set(gcf,'Color',[1 1 1])
figureUnits = 'centimeters';
figureWidth = 16; figureHeight = 5;
set(gcf, 'Units', figureUnits, 'Position', [0 0 figureWidth figureHeight]);
% 图片输出
resolution=500;
exportgraphics(figureHandle, fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'figures', 'P1b_261121.png'), ...
               'ContentType', 'image', ...
               'Resolution', resolution);

%% 转化为SPSS数据结构的方差分析数据
tempMatrix = permute(mean12, [3, 1, 2]);
AnovaMatrix_mean12 = reshape(tempMatrix, 22, []);

tempMatrix = permute(mean22, [3, 1, 2]);
AnovaMatrix_mean22 = reshape(tempMatrix, 22, []);

%% 针对TrialB的绘图（目前正文不需要）

% B 平均各个被试的反应均值
mean33=mean(mean32,3);%均值
std33 = std(mean32, 0, 3);%标准差
n = size(mean32, 3); %被试量
se13 = std33 ./ sqrt(n); % 标准误

% B 平均各个被试的误差均值
mean43=mean(mean42,3);%均值
std43 = std(mean42, 0, 3);%标准差
n = size(mean42, 3); %被试量
se23 = std43 ./ sqrt(n); % 标准误
