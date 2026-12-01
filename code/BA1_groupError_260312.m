%% 导入变量
clc
clear
targetFolder = fileparts(mfilename('fullpath'));
filePath = fullfile(targetFolder,'results', 'd_data_BA_261108.mat');
load(filePath)

Sub_IDS = 1:22;
% 可以剔除在预处理之后剩余试次量少于200的被试，但是对比结果感觉差不多
% toRemove = [6, 16, 21];
% Sub_IDS = Sub_IDS(~ismember(Sub_IDS, toRemove));

%%
wincent = linspace(0,180,200);%(-90,90,200); %center of each sliding window
winsize = 24;%24; % in trials + 1 for the center = 25
for s = 1:length(Sub_IDS)
    dsub = d(d.sub==s,:);
    %remove mean signed error for each sub
    dsub.errorB_ori_deb=dsub.errorB_ori_deb-mean(dsub.errorB_ori_deb,'omitnan');
    % 同时去掉 prevdist 和 error 的 NaN
    valid_sub          = ~isnan(dsub.BOri) & ~isnan(dsub.errorB_iqr);% errorB_ori_deb_norm
    Ori_valid_sub      = dsub.BOri(valid_sub);
    error_valid_sub    = dsub.errorB_iqr(valid_sub);% errorB_ori_deb_norm
    resp_valid_sub     = dsub.respB(valid_sub);% errorB_ori_deb_norm
    % 排序
    [v,i]          = sort(Ori_valid_sub);
    sortedOri_sub  = error_valid_sub(i);
    sortedRes_sub  = resp_valid_sub(i);
    % circular padding
    sortedErr_sub_X3 = [sortedOri_sub; sortedOri_sub; sortedOri_sub];
    sortedRes_sub_X3 = [sortedRes_sub; sortedRes_sub; sortedRes_sub];

    for w = 1:length(wincent)
        thiswin = dsearchn(v,wincent(w)) + length(sortedOri_sub);
        idx1    = thiswin - winsize/2;
        idx2    = thiswin + winsize/2;
        winmean_sub     = median(sortedErr_sub_X3(idx1:idx2),'omitnan');
        winmean_sub2    = median(sortedRes_sub_X3(idx1:idx2),'omitnan');
        winmean(w,s,1) = winmean_sub;
        winmean(w,s,2) = winmean_sub2;
    end
end

winmean_error   = winmean;
colorNow     = [255, 116, 139;167, 212, 119;121, 147, 81]/255;
alpha        = 0.5;
figureHandle = figure;
subplot(1,3,1:2);
f            = @(c,x) x.*c(1).*c(2).*sqrt(2)/exp(-0.5).*exp(-(c(2).*x).^2);
options      = optimoptions('lsqcurvefit','MaxIterations',2000);

y1              = mean(winmean_error(:,:,1),2);
% y2              = mean(winmean_error(:,:,2),2);%
% 这个是平均反应，跟平均反应误差的尺度相差太大，所以不适合画在同一张图里
% 并且似乎也不太需要这张图
% 只需要对trialA的反应画图，是为了检测旋转操作的有效性；
initialParams  = [1, 0.1];
lowerBounds    = [-15, 0.02];  % 保证 c(2) 不为 0
upperBounds    = [15, 0.2];
colorWithAlpha = [colorNow(1, :), alpha];
hold on; p1 = plot(wincent,y1,'color',colorWithAlpha);
hold on; p2 = boundedline(wincent,squeeze(mean(winmean_error(:,:,1),2))',squeeze(std(winmean_error(:,:,1),[],2)./sqrt(20))','--',...
    'cmap',colorNow(1,:),...
    'alpha',...
    'transparency', 0.1);

%------------------------------- 图片参数设置 ----------------------------------------
set(gca,'Box','off',...                     %边框
    'LineWidth',0.5,...                                          % 线宽
    'XGrid', 'off', 'YGrid', 'off', ...                          % 网格
    'TickDir', 'in', 'TickLength', [.01 .01], ...                % 刻度
    'XMinorTick', 'off', 'YMinorTick', 'off', ...                % 小刻度
    'XColor', [.1 .1 .1],  'YColor',[.1 .1 .1],...               % 坐标轴颜色
    'Xlim' , [0 180], ...                                       % 坐标轴范围
    'XTick', [0:20:180],...
    'Xticklabel',{[0:20:180]},...% X坐标轴刻度标签
    'Ylim' , [-3.5 3.5], ...                                     % 坐标轴范围[16 22]
    'YTick', [-4:1:4],...                                        % 刻度位置、间隔
    'Yticklabel',{[-4:1:4]})
% 标题和图例
% hTitle = title('MultiStackBar');
hXLabel = xlabel('Initial stimulus in Trial B (°)');
hYLabel = ylabel('Average response error in Trial B(°)');%error
% 字体和字号
set([hYLabel], 'FontName','AvantGarde')
set([hYLabel], 'FontSize', 9)
set(gca, 'FontName', 'Helvetica')
set(gca, 'FontSize', 7)
% 背景颜色
set(gcf,'Color',[1 1 1])
figureUnits = 'centimeters';
figureWidth = 16; figureHeight = 5;
set(gcf, 'Units', figureUnits, 'Position', [0 0 figureWidth figureHeight]);
% 图片输出
resolution=500;

%                'ContentType', 'image', ...
%                'Resolution', resolution);
