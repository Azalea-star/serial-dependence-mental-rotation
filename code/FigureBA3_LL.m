%% =======================================
% =============== Figure2_LL =================

%%
%从A到B的拟合，用上面程序得到的结果和下面的一样。
% c_figure1   = c_real_G(:,:,2);% 这里要考虑 拟合曲线是用滑窗后的数据，还是用非滑窗的数据
c_figure1 = NaN(3, size(c_boots_G, 3));

for ci = 1:size(c_boots_G, 3)
    valid_rows = exitflag_boots_G(:, ci, 1) == 3;
    if any(valid_rows)
        c_figure1(:, ci) = mean(c_boots_G(:, valid_rows, ci, 2), 2);
    end
end

winmeanNow  = squeeze(winmean(:,:,:,2));
% colorNow    = [255, 116, 139;167, 212, 119;228, 241, 172]/255;
colorNow  = [255, 116, 139;167, 212, 119;121, 147, 81]/255;
f2          = @(c,x) (x-c(3)).*c(1).*c(2).*sqrt(2)/exp(-0.5).*exp(-(c(2).*(x-c(3))).^2);
% 优化选项
options1      = optimoptions('lsqcurvefit', 'MaxIterations', 2000);
options2      = optimoptions('lsqnonlin', 'MaxIterations', 2000);
center_values = -40:1:40;
best_params   = zeros(size(winmeanNow,3), 3);  % 存储每个条件的最佳参数
best_error    = inf(size(winmeanNow,3), 1);    % 存储最小误差
alpha         = 0.5;

figureHandle = figure;
subplot(1,2,1);
for ci = 1:3
    y_data         = squeeze(mean(winmeanNow(:,:,ci),2));
    colorWithAlpha = [colorNow(ci, :), alpha];
    % 固定c(3)，优化其他参数
%     for c3 = center_values
%         % 定义目标函数（仅优化c(1)和c(2)）
%         f_fixed_c3 = @(c) f2([c(1), c(2), c3], wincent') - y_data;
%         % 优化c(1)和c(2)
%         initial_c = [1, 0.1];  % 初始参数
%         lb = [0, 0.01];  % 下界
%         ub = [15, 0.5];  % 上界
%         [c_opt, resnorm] = lsqnonlin(f_fixed_c3, initial_c, lb, ub, options2);
%         % 记录最佳参数
%         if resnorm < best_error(i)
%             best_error(i) = resnorm;
%             best_params(i,:) = [c_opt, c3];
%         end
%     end
%     [c_figure1(i,:), resnorm_figure(i)] = lsqcurvefit(f2, best_params(i,:), wincent', y_data, ...
%         [0, 0.01, -50], [15, 0.5, 50], options1);

    % 绘制结果
    hold on;
    p2(ci) = boundedline(wincent, squeeze(mean(winmeanNow(:,:,ci),2))', ...
        squeeze(std(winmeanNow(:,:,ci),[],2)./sqrt(20))', '--', ...
        'cmap', colorNow(ci,:), ...
        'alpha',...
        'transparency', 0.15);
    hold on; p1(ci) = plot(wincent,y_data,'color',colorWithAlpha);
    hold on; p3(ci) = plot(wincent, f2(c_figure1(:,ci), wincent), ...
        'Color', colorNow(ci,:), 'LineWidth', 1.5);
end
%------------------------------- 图片参数设置 ----------------------------------------
% 坐标区调整
set(gca,'Box','off',...                     % 边框
    'LineWidth',0.5,...                                  % 线宽
    'XGrid', 'off', 'YGrid', 'off', ...                       % 网格
    'TickDir', 'in', 'TickLength', [.01 .01], ...            % 刻度
    'XMinorTick', 'off', 'YMinorTick', 'off', ...             % 小刻度
    'XColor', [.1 .1 .1],  'YColor',[.1 .1 .1],...            % 坐标轴颜色
    'Xlim' , [-95 95], ...                                     % 坐标轴范围
    'XTick', [-80:20:80],...
    'Xticklabel',{[-80:20:80]},...% X坐标轴刻度标签
    'Ylim' , [-5 5], ...                                     % 坐标轴范围[16 22]
    'YTick', -10:1:10,...                                      % 刻度位置、间隔
    'Yticklabel',{[-10:1:10]})

%------------------------------- 添加辅助线 -------------------------------
xlim = get(gca, 'XLim');
pLy  = line(xlim, [0 0], 'Color', [0.5 0.5 0.5], 'LineWidth', 0.5);
% pLp1 = line([c_origina_2(1,3) c_origina_2(1,3)], [-0.5 0.5], 'Color', colorNow(1,:),'LineWidth', 1.5);  % 设置为虚线样式
% pLp2 = line([c_origina_2(2,3) c_origina_2(2,3)], [-0.5 0.5], 'Color', colorNow(2,:),'LineWidth', 1.5);  % 设置为虚线样式
% pLp3 = line([c_origina_2(3,3) c_origina_2(3,3)], [-0.5 0.5], 'Color', colorNow(3,:),'LineWidth', 1.5);  % 设置为虚线样式
% % delete(pLp3)
txt1 = sprintf('RespB-OriA');
pt1  = text(-50,4.5,txt1,'FontSize',9,'Fontname','Times New Roman', 'HorizontalAlignment', 'center');
% delete(pt1)

% 标题和图例
% hTitle = title('MultiStackBar');
% hXLabel = xlabel('Relative orientation of the previous response(A)(°)');% to the current stimulus(B)
hXLabel = xlabel('Relative orientation (RespB → OriA) (°)');
hYLabel = ylabel('Error on current trial(A)(°)');
% labels = {'small SO', 'Medium SO','large SO'};
% labels = {'large RA', 'Medium RA','small RA'};
labels         = {'+30', '0','-30'};
legend_handles = [p3(1), p3(2),p3(3)];
hLegend        = legend(legend_handles, labels);
hLegend.ItemTokenSize = [15, 15]; % 调整图例标记大小
set(hLegend, 'EdgeColor', 'none','Location', 'southeast');

% 字体和字号
set(gca, 'FontName', 'Helvetica')
set([hXLabel, hYLabel], 'FontName','AvantGarde')
set(gca, 'FontSize', 7)
set([hXLabel, hYLabel], 'FontSize', 9)
set(gcf,'Color',[1 1 1]) % 背景颜色

%%
clear winmeanNow
% c_figure2   = c_real_G(:,:,1);
c_figure2 = NaN(3, size(c_boots_G, 3));

for ci = 1:size(c_boots_G, 3)
    valid_rows = exitflag_boots_G(:, ci, 1) == 3;
    if any(valid_rows)
        c_figure2(:, ci) = mean(c_boots_G(:, valid_rows, ci, 1), 2);
    end
end

winmeanNow = squeeze(winmean(:,:,:,1));
% colorNow = [161,169,208;240,152,140;150,204,203]/255;
% 模型函数：确保与 wincent 和 y_data 维度匹配
f2         = @(c,x) (x-c(3)).*c(1).*c(2).*sqrt(2)/exp(-0.5).*exp(-(c(2).*(x-c(3))).^2);
% 优化选项
options1   = optimoptions('lsqcurvefit', 'MaxIterations', 2000);
options2   = optimoptions('lsqnonlin', 'MaxIterations', 2000);
% 定义要测试的c(3)值范围（-40到40，步长1）
center_values = -40:1:40;
clear best_params best_error
best_params = zeros(size(winmeanNow,3), 3);  % 存储每个条件的最佳参数
best_error  = inf(size(winmeanNow,3), 1);    % 存储最小误差
alpha       = 0.5;
%
subplot(1,2,2);
clear p1 p2 p3
for ci = 1:3
    y_data         = squeeze(mean(winmeanNow(:,:,ci),2));
    colorWithAlpha = [colorNow(ci, :), alpha];
%     % 固定c(3)，优化其他参数
%     for c3 = center_values
%         % 定义目标函数（仅优化c(1)和c(2)）
%         f_fixed_c3 = @(c) f2([c(1), c(2), c3], wincent') - y_data;
%         % 优化c(1)和c(2)
%         initial_c = [1, 0.1];  % 初始参数
%         lb = [0, 0.01];  % 下界
%         ub = [15, 0.5];  % 上界
%         [c_opt, resnorm] = lsqnonlin(f_fixed_c3, initial_c, lb, ub, options2);
%
%         % 记录最佳参数
%         if resnorm < best_error(i)
%             best_error(i) = resnorm;
%             best_params(i,:) = [c_opt, c3];
%         end
%     end
%     [c_figure2(i,:), resnorm_3(i)] = lsqcurvefit(f2, best_params(i,:), wincent', y_data, ...
%         [0, 0.01, -50], [15, 0.5, 50], options1);

    % 绘制结果
    hold on;
    p2(ci) = boundedline(wincent, squeeze(mean(winmeanNow(:,:,ci),2))', ...
        squeeze(std(winmeanNow(:,:,ci),[],2)./sqrt(20))', '--', ...
        'cmap', colorNow(ci,:), ...
        'alpha',...
        'transparency', 0.15);
    hold on;p1(ci) =  plot(wincent,y_data,'color',colorWithAlpha);
    hold on;p3(ci) = plot(wincent, f2(c_figure2(:,ci), wincent), ...
        'Color', colorNow(ci,:), 'LineWidth', 1.5);
end
%==================================图片美化===========================

% 坐标区调整
set(gca,'Box','off',...                     % 边框
    'LineWidth',0.5,...                                  % 线宽
    'XGrid', 'off', 'YGrid', 'off', ...                       % 网格
    'TickDir', 'in', 'TickLength', [.01 .01], ...            % 刻度
    'XMinorTick', 'off', 'YMinorTick', 'off', ...             % 小刻度
    'XColor', [.1 .1 .1],  'YColor',[.1 .1 .1],...            % 坐标轴颜色
    'Xlim' , [-95 95], ...                                     % 坐标轴范围
    'XTick', [-80:20:80],...
    'Xticklabel',{[-80:20:80]},...% X坐标轴刻度标签
    'Ylim' , [-5 5], ...                                     % 坐标轴范围[16 22]
    'YTick', -10:1:10,...                                      % 刻度位置、间隔
    'Yticklabel',{[-10:1:10]})

%===========================添加辅助线==================================
xlim = get(gca, 'XLim');
pLy  = line(xlim, [0 0], 'Color', [0.5 0.5 0.5], 'LineWidth', 0.5);
% pLp1 = line([c_origina_2(1,3) c_origina_2(1,3)], [-0.5 0.5], 'Color', colorNow(1,:),'LineWidth', 1.5);  % 设置为虚线样式
% pLp2 = line([c_origina_2(2,3) c_origina_2(2,3)], [-0.5 0.5], 'Color', colorNow(2,:),'LineWidth', 1.5);  % 设置为虚线样式
% pLp3 = line([c_origina_2(3,3) c_origina_2(3,3)], [-0.5 0.5], 'Color', colorNow(3,:),'LineWidth', 1.5);  % 设置为虚线样式
% % delete(pLp3)

txt1 = sprintf('RespA-OriB');
pt1  = text(-50,4.5,txt1,'FontSize',9,'Fontname','Times New Roman', 'HorizontalAlignment', 'center');
% delete(pt1)

% 标题和图例
% hTitle = title('MultiStackBar');
% hXLabel = xlabel('Relative orientation of the previous response(A)(°)');% to the current stimulus(B)
hXLabel = xlabel('Relative orientation (RespB → RotA) (°)');
hYLabel = ylabel('Error on current trial(A)(°)');
% labels = {'small SO', 'Medium SO','large SO'};
% labels = {'large RA', 'Medium RA','small RA'};
labels = {'+30', '0','-30'};
legend_handles = [p3(1), p3(2),p3(3)];
hLegend        = legend(legend_handles, labels);
hLegend.ItemTokenSize = [15, 15]; % 调整图例标记大小
set(hLegend, 'EdgeColor', 'none','Location', 'southeast');

% 字体和字号
set(gca, 'FontName', 'Helvetica')
set([hXLabel, hYLabel], 'FontName','AvantGarde')
set(gca, 'FontSize', 7)
set([hXLabel, hYLabel], 'FontSize', 9)
set(gcf,'Color',[1 1 1]) % 背景颜色

%% save
figureUnits = 'centimeters';
figureUnits = 'centimeters';
figureWidth = 17;%30;%25;
figureHeight = 7;
set(gcf, 'Units', figureUnits, 'Position', [0 0 figureWidth figureHeight]); % define the new figure dimensions
resolution=500;
exportgraphics(figureHandle, fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'figures', 'BA3_261122.png'),...
    'ContentType', 'image', 'Resolution', resolution);
