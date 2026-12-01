function figureS1_AB_261111()
%% Assessing the effectiveness of bias removals for both stimulus-specific and serial dependence biases
tbl = readtable([fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'tables') filesep 'SD_ma_master_table3.csv']);
% Match the fonts and palette used in FigureAB3_LL.m.
FontName = 'Helvetica';
labelFont = 'AvantGarde';
colorNow = [89 89 89; 255 116 139; 167 212 119; 121 147 81]/255;
%% Figure S1: Stimulus-specific bias and serial dependence bias cleaning checks
% Check how cleaning went:
figureHandle = figure('Color',[1 1 1]);
tmp = tbl(abs(tbl.delta3)<=90 & tbl.thetaB<=180,:);

tmp.delta3(tmp.delta3==-90) = 90; % as 90 and -90 are the same in terms of orientation
% Orientation bias removal
rep_size = 3;
bin_size = 21;

subplot(121)
p0 = plot_mean_ci(tmp.thetaB,tmp.errorB_norm,rep_size,bin_size,colorNow(1,:),'mean');
hold on;
p1 = plot_mean_ci(tmp.thetaB,tmp.errorB_iqr_norm,rep_size,bin_size,colorNow(2,:),'mean');
p2 = plot_mean_ci(tmp.thetaB,tmp.errorB_ori_deb_norm,rep_size,bin_size,colorNow(3,:),'mean');
p3 = plot_mean_ci(tmp.thetaB,tmp.errorB_ori_deb_sd_deb_norm,rep_size,bin_size,colorNow(4,:),'mean');
ylim([-.5 .5])
xticks(0:45:180)
hXLabel = xlabel('θ(°)');
hYLabel = ylabel('Stimulus-specific bias (a.u.)');
set(gca,'Box','off','LineWidth',0.5,'TickDir','in','TickLength',[.01 .01], ...
    'XMinorTick','off','YMinorTick','off','XGrid','off','YGrid','off', ...
    'XColor',[.1 .1 .1],'YColor',[.1 .1 .1], ...
    'FontName',FontName,'FontSize',7);
set([hXLabel hYLabel],'FontName',labelFont,'FontSize',9);
pos = get(gca, 'Position');
annotation('textbox', [pos(1)-0.08, pos(2)+0.01 + pos(4), 0.05, 0.05], ...
    'String', 'A)', 'HorizontalAlignment', 'center', ...
    'FontName', FontName, 'FontSize', 9, 'EdgeColor', 'none', 'Units', 'normalized');

subplot(122)
p0 = plot_mean_ci(round(tmp.delta3),tmp.errorB_norm,rep_size,bin_size,colorNow(1,:),'mean');
hold on;
p1 = plot_mean_ci(round(tmp.delta3),tmp.errorB_iqr_norm,rep_size,bin_size,colorNow(2,:),'mean');
p2 = plot_mean_ci(round(tmp.delta3),tmp.errorB_ori_deb_norm,rep_size,bin_size,colorNow(3,:),'mean');
p3 = plot_mean_ci(round(tmp.delta3),tmp.errorB_ori_deb_sd_deb_norm,rep_size,bin_size,colorNow(4,:),'mean');
ylim([-.5 .5])
xticks(-90:45:90)
hXLabel = xlabel('Δ (°)');
hYLabel = ylabel('Serial dependence bias (a.u.)');
set(gca,'Box','off','LineWidth',0.5,'TickDir','in','TickLength',[.01 .01], ...
    'XMinorTick','off','YMinorTick','off','XGrid','off','YGrid','off', ...
    'XColor',[.1 .1 .1],'YColor',[.1 .1 .1], ...
    'FontName',FontName,'FontSize',7);
set([hXLabel hYLabel],'FontName',labelFont,'FontSize',9);
hLegend = legend([p0 p1 p2 p3],{'raw data' 'outliers removed' 'stimulus bias removed' 'serial dependence bias removed'}, 'Location', 'best');
hLegend.ItemTokenSize = [15, 15]; % 调整图例标记大小
set(hLegend,'Box','off','FontName',FontName,'FontSize',7);
pos = get(gca, 'Position');
annotation('textbox', [pos(1)-0.08, pos(2)+0.01  + pos(4), 0.05, 0.05], ...
    'String', 'B)', 'HorizontalAlignment', 'center', ...
    'FontName', FontName, 'FontSize', 9, 'EdgeColor', 'none', 'Units', 'normalized');

set(gcf,'PaperOrientation','landscape')
set(gcf, 'PaperUnits', 'normalized');
% exportgraphics(gcf,['..' filesep 'results' filesep 'figures' filesep 'SI_removalChecks.pdf'],'BackgroundColor','none')
% savefig(gcf,['..' filesep 'results' filesep 'figures' filesep 'SI_removalChecks.fig'])
%% save
figureUnits = 'centimeters';
figureWidth = 19;%30;%25;
figureHeight = 7;
set(gcf, 'Units', figureUnits, 'Position', [0 0 figureWidth figureHeight]); % define the new figure dimensions
resolution=500;
exportgraphics(figureHandle, fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'figures', 'S1_261111.png'),...
    'ContentType', 'image', 'Resolution', resolution);
end
