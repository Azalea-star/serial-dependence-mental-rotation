function figureS1_AB()
%% Assessing the effectiveness of bias removals for both stimulus-specific and serial dependence biases
tbl = readtable([fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'tables') filesep 'SD_ma_master_table3.csv']);
FontName = 'Helvetica';
%% Figure S1: Stimulus-specific bias and serial dependence bias cleaning checks
% Check how cleaning went:
figureHandle = figure('Units','normalized','position',[.05 .4 .6 .4]);
tmp = tbl(abs(tbl.delta3)<=90 & tbl.thetaB<=180,:);

tmp.delta3(tmp.delta3==-90) = 90; % as 90 and -90 are the same in terms of orientation
% Orientation bias removal
rep_size = 3;
bin_size = 21;

subplot(121)
p0 = plot_mean_ci(tmp.thetaB,tmp.errorB_norm,rep_size,bin_size,'k','mean');
hold on;
p1 = plot_mean_ci(tmp.thetaB,tmp.errorB_iqr_norm,rep_size,bin_size,'r','mean');
p2 = plot_mean_ci(tmp.thetaB,tmp.errorB_ori_deb_norm,rep_size,bin_size,'b','mean');
p3 = plot_mean_ci(tmp.thetaB,tmp.errorB_ori_deb_sd_deb_norm,rep_size,bin_size,'g','mean');
ylim([-.5 .5])
xticks(0:45:180)
xlabel('θ(°)')
ylabel('Stimulus-specific bias (a.u.)')
set(gca, 'FontSize', 9, 'LineWidth', 0.5, 'FontName', FontName);
pos = get(gca, 'Position');
annotation('textbox', [pos(1)-0.08, pos(2)+0.01 + pos(4), 0.05, 0.05], ...
    'String', 'A)', 'HorizontalAlignment', 'center', ...
    'FontName', FontName, 'FontSize', 10, 'EdgeColor', 'none', 'Units', 'normalized');

subplot(122)
p0 = plot_mean_ci(round(tmp.delta3),tmp.errorB_norm,rep_size,bin_size,'k','mean');
hold on;
p1 = plot_mean_ci(round(tmp.delta3),tmp.errorB_iqr_norm,rep_size,bin_size,'r','mean');
p2 = plot_mean_ci(round(tmp.delta3),tmp.errorB_ori_deb_norm,rep_size,bin_size,'b','mean');
p3 = plot_mean_ci(round(tmp.delta3),tmp.errorB_ori_deb_sd_deb_norm,rep_size,bin_size,'g','mean');
ylim([-.5 .5])
xticks(-90:45:90)
xlabel('Δ (°)')
ylabel('Serial dependence bias (a.u.)')
set(gca, 'FontSize', 9, 'LineWidth', 0.5, 'FontName', FontName);
hLegend = legend([p0 p1 p2 p3],{'raw data' 'outliers removed' 'stimulus bias removed' 'serial dependence bias removed'}, 'Location', 'best');
hLegend.ItemTokenSize = [15, 15]; % 调整图例标记大小
hLegend.FontSize = 6;
pos = get(gca, 'Position');
annotation('textbox', [pos(1)-0.08, pos(2)+0.01  + pos(4), 0.05, 0.05], ...
    'String', 'B)', 'HorizontalAlignment', 'center', ...
    'FontName', FontName, 'FontSize', 10, 'EdgeColor', 'none', 'Units', 'normalized');

set(gcf,'PaperOrientation','landscape')
set(gcf, 'PaperUnits', 'normalized');
% exportgraphics(gcf,['..' filesep 'results' filesep 'figures' filesep 'SI_removalChecks.pdf'],'BackgroundColor','none')
% savefig(gcf,['..' filesep 'results' filesep 'figures' filesep 'SI_removalChecks.fig'])
%% save
figureUnits = 'centimeters';
figureUnits = 'centimeters';
figureWidth = 19;%30;%25;
figureHeight = 7;
set(gcf, 'Units', figureUnits, 'Position', [0 0 figureWidth figureHeight]); % define the new figure dimensions
resolution=500;
exportgraphics(figureHandle, fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'figures', 'S1_261027.png'),...
    'ContentType', 'image', 'Resolution', resolution);
end
