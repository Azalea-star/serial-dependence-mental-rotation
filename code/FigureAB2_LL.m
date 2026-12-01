%

function FigureAB2_LL(wincent,winmean,c_real,serialbias,peak_pos,peak_value)
%=============================拟合S函数并画图===================================
% colorNow2     = [161,169,208;240,152,140;150,204,203]/255;
% colorNow     = [255, 116, 139;167, 212, 119;228, 241, 172]/255;
c_figure     = c_real;% 这里要考虑 拟合曲线是用滑窗后的数据，还是用非滑窗的数据
winmeanNow   = winmean;
colorNow     = [255, 116, 139;167, 212, 119;121, 147, 81]/255;
alpha        = 0.5;
figureHandle = figure;
subplot(1,3,1:2);
f            = @(c,x) x.*c(1).*c(2).*sqrt(2)/exp(-0.5).*exp(-(c(2).*x).^2);
options      = optimoptions('lsqcurvefit','MaxIterations',2000);
for i = 1:size(winmeanNow,3)
    y              = mean(winmeanNow(:,:,i),2);
    initialParams  = [1, 0.1];
    lowerBounds    = [-15, 0.02];  % 保证 c(2) 不为 0
    upperBounds    = [15, 0.2];
    colorWithAlpha = [colorNow(i, :), alpha];
    %     [c_figure(:,i), resnorm(i)] = lsqcurvefit(f, initialParams, wincent', y, lowerBounds, upperBounds, options);

    hold on; p1(i) = plot(wincent,y,'color',colorWithAlpha);
    hold on; p2(i) = boundedline(wincent,squeeze(mean(winmeanNow(:,:,i),2))',squeeze(std(winmeanNow(:,:,i),[],2)./sqrt(20))','--',...
        'cmap',colorNow(i,:),...
        'alpha',...
        'transparency', 0.1);
    hold on; p3(i) = plot(wincent,f(c_figure(:,i),wincent),'color',colorNow(i,:),'linewidth',2);
end
%------------------------------- 图片参数设置 ----------------------------------------
set(gca,'Box','off',...                     %边框
    'LineWidth',0.5,...                                          % 线宽
    'XGrid', 'off', 'YGrid', 'off', ...                          % 网格
    'TickDir', 'in', 'TickLength', [.01 .01], ...                % 刻度
    'XMinorTick', 'off', 'YMinorTick', 'off', ...                % 小刻度
    'XColor', [.1 .1 .1],  'YColor',[.1 .1 .1],...               % 坐标轴颜色
    'Xlim' , [-85 85], ...                                       % 坐标轴范围
    'XTick', [-80:20:80],...
    'Xticklabel',{[-80:20:80]},...% X坐标轴刻度标签
    'Ylim' , [-3.5 3.5], ...                                     % 坐标轴范围[16 22]
    'YTick', [-4:1:4],...                                        % 刻度位置、间隔
    'Yticklabel',{[-4:1:4]})
%     txta = sprintf('a=%+0.2f', c_original(1));
%     text(40,-1.5,txta,'FontSize',9,'Fontname','Times New Roman', 'HorizontalAlignment', 'center');

%------------------------------- 添加辅助线 -------------------------------
ylim = get(gca, 'YLim');
pLX  = line([0 0], ylim-0.5, 'Color', [0.5 0.5 0.5], 'LineWidth', 0.5);
xlim = get(gca, 'XLim');
pLy  = line(xlim, [0 0], 'Color', [0.5 0.5 0.5], 'LineWidth', 0.5);
% delete(pLX);  delete(pLy);
pL31 = line([-45 -1], [ylim(2)-0.1 ylim(2)-0.1 ], ...
    'Color', [0.5 0.5 0.5], ...
    'LineWidth', 0.5, ...
    'LineStyle', '--');  % 设置为虚线样式
pL32 = line([-45 -45], [ylim(2)-0.2 ylim(2)], 'Color', [0.5 0.5 0.5],'LineWidth', 0.5);  % 设置为虚线样式
pL33 = line([-1 -1], [ylim(2)-0.2 ylim(2)], 'Color', [0.5 0.5 0.5],'LineWidth', 0.5);  % 设置为虚线样式
pL41 = line([1 45], [ylim(2)-0.1 ylim(2)-0.1 ], ...
    'Color', [0.5 0.5 0.5], ...
    'LineWidth', 0.5, ...
    'LineStyle', '--');  % 设置为虚线样式
pL42 = line([45 45], [ylim(2)-0.2 ylim(2)], 'Color', [0.5 0.5 0.5],'LineWidth', 0.5);  % 设置为虚线样式
pL43 = line([1 1], [ylim(2)-0.2 ylim(2)], 'Color', [0.5 0.5 0.5],'LineWidth', 0.5);  % 设置为虚线样式
% 挑选一个峰值标注幅度值alpha
pLp  = line([peak_pos(1) peak_pos(1)], [0 peak_value(1)], 'Color', [0.5 0.5 0.5],'LineWidth', 0.5);  % 设置为虚线样式
txta = sprintf('a');
pt1  = text(peak_pos(1)+4,0.5,txta,'FontSize',9,'Fontname','Times New Roman', 'HorizontalAlignment', 'center');

% 标题
% hTitle = title('MultiStackBar');
hXLabel = xlabel('Relative orientation (A → OriB) (°)');
hYLabel = ylabel('Error on current trial(B)(°)');
% 图例
labels = {'OriA-OriB', 'RotA-OriB','RespA-OriB'};
legend_handles = [p3(1), p3(2),p3(3)];
hLegend        =legend(legend_handles, labels);
hLegend.ItemTokenSize = [15, 15]; % 调整图例标记大小
set(hLegend, 'EdgeColor', 'none','Location', 'southeast');
% 字体和字号
set(gca, 'FontName', 'Helvetica')
set([hXLabel, hYLabel], 'FontName','AvantGarde')
set(gca, 'FontSize', 7)
set([hXLabel, hYLabel], 'FontSize', 9)
set(gcf,'Color',[1 1 1])
% 图片输出
figureUnits = 'centimeters';
figureWidth = 10; figureHeight = 8;
resolution  = 500;
set(gcf, 'Units', figureUnits, 'Position', [0 0 figureWidth figureHeight]); % define the new figure dimensions


%% 画非模型检验的图
% bar_color = [161,169,208;240,152,140;150,204,203]/255;
% figureHandle = figure;
x_fig        = [0.3 1 1.7];
bar_color    = colorNow;
scatterColor = bar_color * 0.8;  % 调暗80%
width        = 0.3;              % 柱状图宽度
subplot(1,3,3);
for ni = 1:size(serialbias,1)
    senow  = std(serialbias(ni,:)) / sqrt(size(serialbias,2));
    fb(ni) = bar(x_fig(ni),mean(serialbias(ni,:)),width,'stacked','FaceColor',bar_color(ni,:),'EdgeColor','k','LineWidth',0.5,'FaceAlpha', 0.7);
    hold on;
    xScatter     = x_fig(ni) + 0.1*rand(size(serialbias, 2), 1)-0.05;
    fsca         = scatter(xScatter, serialbias(ni, :), 10, scatterColor(ni,:), 'filled');
    fe(ni)       = errorbar(x_fig(ni),mean(serialbias(ni,:)),senow,senow,'Color', [0 0 0],'LineWidth', 1);
    %,'LineStyle','none','Color',scatter_color,'Linewidth',...
    %1.5,'Capsize',12
    %     set(fe(i,j), 'LineStyle', 'none', 'Color', line_color,'LineWidth', 1)
    text(x_fig(ni),8,'***','FontSize',7,'Fontname','Times New Roman', 'HorizontalAlignment', 'center');
end
%============================图片美化==================================
set(gca,'Box','off',...                    % 边框
    'LineWidth',0.5,...                                       % 线宽
    'XGrid', 'off', 'YGrid', 'off', ...                       % 网格
    'TickDir', 'in', 'TickLength', [.01 .01], ...             % 刻度
    'XMinorTick', 'off', 'YMinorTick', 'off', ...             % 小刻度
    'XColor', [.1 .1 .1],  'YColor',[.1 .1 .1],...            % 坐标轴颜色
    'Xlim' , [0 2], ...                                       % 坐标轴范围
    'XTick', [0.3,1,1.7],...
    'Xticklabel',{'OriA-OriB', 'RotA-OriB','RespA-OriB'},...  % X坐标轴刻度标签
    'Ylim' , [-4 10], ...                                     % 坐标轴范围[16 22]
    'YTick', [-4:2:12],...                                    % 刻度位置、间隔
    'Yticklabel',{[-4:2:12]})
%     txta = sprintf('a=%+0.2f', c_original(1));
%     text(40,-1.5,txta,'FontSize',9,'Fontname','Times New Roman', 'HorizontalAlignment', 'center');

% 标题
% hTitle = title('');
hXLabel = xlabel(' ');
hYLabel = ylabel('Median absolute error on current trial(B)(°)');
% 字体和字号
set(gca, 'FontName', 'Helvetica')
set([hXLabel, hYLabel], 'FontName','AvantGarde')
set(gca, 'FontSize', 5)
set([hXLabel, hYLabel], 'FontSize', 9)
set(gcf,'Color',[1 1 1])
% 图片输出
figureUnits = 'centimeters';
figureWidth = 17; figureHeight = 8;
resolution  = 500;
set(gcf, 'Units', figureUnits, 'Position', [0 0 figureWidth figureHeight]); % define the new figure dimensions
% if saveIF==1
    exportgraphics(figureHandle, fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'figures', 'P2_261108.png'),...
        'ContentType', 'image', 'Resolution', resolution);
% end
end
