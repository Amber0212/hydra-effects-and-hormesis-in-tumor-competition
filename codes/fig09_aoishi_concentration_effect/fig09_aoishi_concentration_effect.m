function result = fig09_aoishi_concentration_effect(outputDir, overrides)
% Figure 9. Aoishi paclitaxel concentration-to-effect map.
% With no output directory, the files are written to generated/ beside this script.
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(outputDir)
    outputDir = fullfile(here,'generated');
end
if ~isfolder(outputDir), mkdir(outputDir); end

if nargin < 2, overrides = struct(); end
figuresDir = fileparts(here);
fitDataDir = fullfile(figuresDir,'fig07_aoishi_paclitaxel_fit','data');
fit = readtable(fullfile(fitDataDir,'parameters.csv'));
settings = readtable(fullfile(here,'data','dose_map_settings.csv'));
observations = readmatrix(fullfile(fitDataDir,'observations.csv'));
cfg.D50 = fit.value(strcmp(fit.parameter,'D50'));
cfg.h = fit.value(strcmp(fit.parameter,'h'));
cfg.Lmax = fit.value(strcmp(fit.parameter,'Lmax'));
cfg.ellmax = fit.value(strcmp(fit.parameter,'ellmax'));
cfg.peakDose = settings.value(strcmp(settings.parameter,'peakDose'));
cfg.Dmax = settings.value(strcmp(settings.parameter,'Dmax'));
cfg.shift = settings.value(strcmp(settings.parameter,'shift'));
cfg.doseTicks = observations(:,1)';

%% 2. 绘图细节：沿用论文辅助图的配色、线型和图例顺序
cfg.figurePosition = [100 100 1000 560];
cfg.fontName = 'Times New Roman';
cfg.fontSize = 13;
cfg.legendFontSize = 12;
cfg.qColor = [31 119 180]/255;     % 蓝色实线：q(D)
cfg.LColor = [255 127 14]/255;     % 橙色虚线：L(D)
cfg.ellColor = [44 160 44]/255;    % 绿色点线：ell(D)
cfg.peakColor = [22 128 221]/255;  % 蓝色虚线：总负荷峰位参考线
cfg.qLineWidth = 2;
cfg.LLineWidth = 1.8;
cfg.ellLineWidth = 2;
cfg.peakLineWidth = 0.85;
cfg.yLimits = [-0.02 1.02];
cfg.figureVisible = 'on';
if ~usejava('desktop'), cfg.figureVisible = 'off'; end

%% 3. 导出选项；输出到脚本旁的新文件夹，不覆盖论文中的图
cfg.outputDir = outputDir;
cfg.figureStem = 'fig09_aoishi_concentration_effect';
cfg.exportPNG = false;
cfg.exportPDF = true;
cfg.exportFIG = false;
cfg.PNGResolution = 300;
cfg.closeAfterExport = true;

fields = fieldnames(overrides);
for k = 1:numel(fields)
    assert(isfield(cfg,fields{k}),'未知配置项：%s',fields{k});
    cfg.(fields{k}) = overrides.(fields{k});
end
assert(cfg.D50>0 && cfg.h>0 && cfg.Dmax>0 && cfg.shift>0);
assert(cfg.Lmax>0 && cfg.Lmax<1 && cfg.ellmax>0 && cfg.ellmax<=cfg.Lmax);
assert(cfg.peakDose>=0 && cfg.peakDose<=cfg.Dmax);

%% 4. 单调 Hill 映射
D = unique([0; logspace(-4,log10(cfg.Dmax),3000)'; ...
            cfg.doseTicks(:); cfg.peakDose]);
D = D(D<=cfg.Dmax);
q = D.^cfg.h ./ (cfg.D50^cfg.h + D.^cfg.h);
L = cfg.Lmax*q;
ell = cfg.ellmax*q;
x = log10(D+cfg.shift);

%% 5. 绘图
fig = figure('Color','w','Visible',cfg.figureVisible,...
             'Position',cfg.figurePosition);
ax = axes(fig); hold(ax,'on');
set(ax,'Position',[0.12 0.16 0.85 0.66]);
hq = plot(ax,x,q,'-','Color',cfg.qColor,'LineWidth',cfg.qLineWidth);
hL = plot(ax,x,L,'--','Color',cfg.LColor,'LineWidth',cfg.LLineWidth);
he = plot(ax,x,ell,':','Color',cfg.ellColor,'LineWidth',cfg.ellLineWidth);
hp = xline(ax,log10(cfg.peakDose+cfg.shift),'--',...
           'Color',cfg.peakColor,'LineWidth',cfg.peakLineWidth);
ticks = cfg.doseTicks(cfg.doseTicks>=0 & cfg.doseTicks<=cfg.Dmax);
set(ax,'XTick',log10(ticks+cfg.shift),...
       'XTickLabel',arrayfun(@(v)sprintf('%g',v),ticks,'UniformOutput',false),...
       'YTick',0:0.2:1,'FontName',cfg.fontName,'FontSize',cfg.fontSize,...
       'TickDir','out','LineWidth',0.8,'GridAlpha',0.13,'Layer','top');
xlim(ax,[log10(cfg.shift),log10(cfg.Dmax+cfg.shift)]);
ylim(ax,cfg.yLimits); grid(ax,'on'); box(ax,'on');
xlabel(ax,'Paclitaxel concentration $D$ ($\mu$g/mL)',...
       'Interpreter','latex');
ylabel(ax,'Dimensionless pharmacodynamic effect');
lg = legend(ax,[hq hL he hp],...
    {'Effective exposure $q(D)$',...
     'Sensitive cells effect $L(D)$',...
     'Resistant cells effect $\ell(D)$',...
     'Fitted peak Dose'},...
    'Location','northwest','Box','off',...
    'Interpreter','latex','FontName',cfg.fontName,'FontSize',cfg.legendFontSize);
% 采用自动图例高度，给两行图例留足空间。
set(lg,'Units','normalized');
drawnow;

%% 6. 导出 PDF、PNG 和可编辑 FIG
if cfg.exportPNG || cfg.exportPDF || cfg.exportFIG
    if ~exist(cfg.outputDir,'dir'), mkdir(cfg.outputDir); end
    stem = fullfile(cfg.outputDir,cfg.figureStem);
    writetable(table(D,x,q,L,ell,'VariableNames', ...
        {'dose_ug_per_mL','plot_x','q','L','ell'}),fullfile(cfg.outputDir,'effect_curve.csv'));
    if cfg.exportPNG
        exportgraphics(fig,[stem '.png'],'Resolution',cfg.PNGResolution);
    end
    if cfg.exportPDF
        exportgraphics(fig,[stem '.pdf'],'ContentType','vector');
    end
    if cfg.exportFIG, savefig(fig,[stem '.fig']); end
    fprintf('图像已保存到：%s\n',cfg.outputDir);
end
result = struct('D',D,'q',q,'L',L,'ell',ell,...
                'peakDose',cfg.peakDose,'configuration',cfg);
if cfg.closeAfterExport, close(fig); else, result.figure = fig; end
end
