function [fig, data] = fig06_hydra_hormesis_regions(outputDir, showFigure)
% Figure 6. Hydra and hormesis regions in the treatment plane.
% With no output directory, the files are written to generated/ beside this script.
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(outputDir)
    outputDir = fullfile(here,'generated');
end
if ~isfolder(outputDir), mkdir(outputDir); end

if nargin < 2, showFigure = false; end
out = outputDir;
name = mfilename;
parameters = readtable(fullfile(here,'data','parameters.csv'));
model = table2struct(parameters(:,2:end));
pA = model(1);
pB = model(2);

%% 【2 修改版式与配色】仅排版，不影响数学分类
cfg.LLim = [0 0.5];
cfg.ellLim = [0 1];  % 本图以完整 ell 区间判断双相性，保持 [0,1]
cfg.FontName = 'Times New Roman';
cfg.TickFontSize = 16;
cfg.AxisLabelSize = 23;
cfg.PanelTagSize = 20;
cfg.LegendFontSize = 15;
cfg.FigurePosition = [60 60 1500 820];
cfg.AxesA = [0.067 0.265 0.397 0.675];
cfg.AxesB = [0.567 0.265 0.397 0.675];
cfg.LegendPosition = [0.060 0.035 0.910 0.145];
cfg.HatchWeakPixels = 17;    % 数值越大，斜线越疏
cfg.HatchStrongPixels = 9;
cfg.HatchLineWidth = 0.42;
cfg.BoundaryWidth = 1.35;
cfg.NA = 900;                % 图(a)的边界采样精度
cfg.NB = 1200;               % 图(b)的射线采样精度
cfg.ExportResolution = 300;
cfg.C.negative = hexRGB('D9E9F4');
cfg.C.positive = hexRGB('F2DCE4');
cfg.C.strongBase = hexRGB('FFF0DA');
cfg.C.strongInk = hexRGB('B85B1A');
cfg.C.weakInk = hexRGB('326D9B');
cfg.C.green = hexRGB('E2EEE5');
cfg.C.outside = hexRGB('EDEDED');
cfg.C.ink = hexRGB('20303C');
cfg.C.edge = hexRGB('6B747A');

assert(pA.alpha<1 && pA.beta>1 && pA.alpha*pA.beta<1, ...
    '图(a)当前构造要求 alpha<1<beta 且 alpha*beta<1。');
assert(pB.alpha>1 && pB.beta<1 && pB.alpha*pB.beta<1, ...
    '图(b)当前构造要求 alpha>1、beta<1 且 alpha*beta<1。');
assert(isequal(cfg.ellLim,[0 1]),'完整 ell 区间应保持 [0,1]。');

% 数值计算与绘图分开，后面的文字设置不参与分类。
data.A = computeA(pA,cfg.NA);
data.B = computeB(pB,cfg.NB);
checks = validateModel(pA,pB,data);

%% 【3 修改区域文字】String=文字，Position=[L,ell]，FontSize=字号
% 多行文字用 {'第一行','第二行'}。Position 使用图中实际 L、ell 坐标。
% Rotation=90/-90 可旋转；BackgroundColor='none' 可取消白底。
% 例：textA(1).String = {'Negative hormesis','without local Hydra'};
%     textA(1).Position = [0.09 0.50];
%     textA(1).FontSize = 16;

weakRow = rowA(pA,0.55,data.A.ellU,data.A.ellStrong);
weakCenter = (weakRow.Lc+weakRow.Lb)/2;
textA(1) = labelSpec({'Negative hormesis'},[0.084 0.49],17);
textA(2) = labelSpec({'Negative','hormesis',' with','Weak Hydra'},[weakCenter 0.55],15);
% textA(2).BackgroundColor = 'white';
textA(3) = labelSpec('Strong Hydra',[0.386 0.30],17);
% textA(3).BackgroundColor = 'white';
textA(4) = labelSpec('Monotone inhibition: no hormesis',[0.20 0.971],13.5);

textB(1) = labelSpec({'Positive hormesis',' with','Strong Hydra'},[0.120 0.22],16);
% textB(1).BackgroundColor = 'white';
textB(2) = labelSpec({'Positive hormesis'},[0.315 0.66],17);
textB(3) = labelSpec('Monotonically increasing',[0.020 0.76],12.5);
textB(3).Rotation = 90;
textB(4) = labelSpec({'Below baseline','no local Hydra'},[0.445 0.165],12.5);

%% 【4 修改边界文字】这里可改边界标签及其位置，不改边界曲线
rr = rowA(pA,0.23,data.A.ellU,data.A.ellStrong);
edgeA(1) = labelSpec('$L_c(\ell)$',[rr.Lc-0.012 0.23],15);
edgeA(1).Interpreter = 'latex';
edgeA(1).HorizontalAlignment = 'right';
rr = rowA(pA,0.71,data.A.ellU,data.A.ellStrong);
edgeA(2) = labelSpec('$L_b(\ell)$',[rr.Lb+0.012 0.71],15);
edgeA(2).Interpreter = 'latex';
edgeA(2).HorizontalAlignment = 'left';

Ledge = bisectRoot(@(L) fieldValue(pB,L,0.73,'G'),0,0.4);
edgeB(1) = labelSpec('$G=0$',[Ledge+0.012 0.73],15);
edgeB(1).Interpreter = 'latex';
edgeB(1).HorizontalAlignment = 'left';
U = 1-(pB.dS+pB.lambda)/(pB.r*(1-0.455));
z = (U-data.B.N0/pB.K)/(pB.alpha-1);
s = data.B.N0/pB.K-z;
H = 1-z-pB.beta*s;
ebase = 1-((pB.dR/pB.r)*z-(pB.lambda/pB.r)*s)/(z*H);
edgeB(2) = labelSpec('$N^*=N_0$',[0.443 ebase+0.012],15);
edgeB(2).Interpreter = 'latex';
edgeB(2).HorizontalAlignment = 'right';
% for k=1:numel(edgeA), edgeA(k).BackgroundColor='white'; end
% for k=1:numel(edgeB), edgeB(k).BackgroundColor='white'; end

%% 【5 修改共享图例】底部两行四列，不再重复放两组长图例
legendText = {'Negative hormesis','Positive hormesis', ...
    'Weak Hydra','Strong Hydra', ...
    'Inhibition / below baseline','Outside coexistence', ...
    'Stationary boundary','Baseline crossing'};

visible='off'; if showFigure, visible='on'; end
fig = figure('Color','w','Units','pixels','Position',cfg.FigurePosition, ...
    'Visible',visible,'Name','L-ell Hydra and hormesis','NumberTitle','off');
axA = axes('Parent',fig,'Position',cfg.AxesA); hold(axA,'on');
axB = axes('Parent',fig,'Position',cfg.AxesB); hold(axB,'on');
setupAxes(axA,cfg,'(a)'); setupAxes(axB,cfg,'(b)');
drawnow;
drawA(axA,data.A,cfg);
drawB(axB,data.B,cfg);
placeLabels(axA,textA,cfg); placeLabels(axB,textB,cfg);
placeLabels(axA,edgeA,cfg); placeLabels(axB,edgeB,cfg);
drawSharedLegend(fig,cfg,legendText);
drawnow;

% 图面不添加 title、sgtitle、参数或 caption。
% 参数与方法写入下面生成的独立 caption 文件，便于直接插入论文。
caption = writeCaption(out,name,pA,pB,data);
data.parametersA=pA; data.parametersB=pB; data.config=cfg;
data.regionTextA=textA; data.regionTextB=textB;
data.boundaryTextA=edgeA; data.boundaryTextB=edgeB;
checks.matlab_release=version('-release');
data.checks=checks;
% 按整个图窗导出，保留四周留白，避免自动紧裁剪贴住 (a)/(b) 或底部图例。
oldUnits=get(fig,'Units');set(fig,'Units','inches');figInches=get(fig,'Position');
set(fig,'PaperUnits','inches','PaperSize',figInches(3:4), ...
    'PaperPosition',[0 0 figInches(3:4)],'PaperPositionMode','manual');
set(fig,'Units',oldUnits);
print(fig,fullfile(out,[name '.pdf']),'-dpdf','-painters');
save(fullfile(out,'region_boundaries.mat'),'data','caption');
writetable(struct2table(data.A.rows),fullfile(out,'thresholds_a.csv'));
writetable(struct2table(data.B.rows),fullfile(out,'thresholds_b.csv'));
fid=fopen(fullfile(out,'validation.json'),'w','n','UTF-8');
assert(fid>=0,'无法写入核验记录。');
fwrite(fid,jsonencode(checks),'char'); fclose(fid);
fprintf('Exported PDF and region boundary data.\n');
fprintf('图(b) L=ell：q_c=%.12f，q_b=%.12f，峰值/基线=%.12f。\n', ...
    checks.example_qc,checks.example_qb,checks.example_peak_ratio);
end

function q=eqState(p,L,e)
f=(p.dS+p.lambda)/p.r;c=p.lambda/p.r;delta=p.dR/p.r;
u=1-L;v=1-e;U=1-f./u;
A=v.*(p.alpha*p.beta-1);B=v.*(1-p.beta.*U)-delta-p.alpha*c;C=c.*U;
D=B.^2-4.*A.*C;sd=sqrt(max(D,0));
z=2.*C./(-B+sd);s=U-p.alpha.*z;
q.S=p.K.*s;q.R=p.K.*z;q.N=p.K.*(s+z);q.H=1-z-p.beta.*s;
q.NL=-p.K*f./u.^2.*(1+(1-p.alpha).*(c-v.*p.beta.*z)./sd);
q.Nell=p.K*(p.alpha-1).*z.*q.H./sd;
q.G=L.*q.NL+e.*q.Nell;
q.det=p.r^2.*u.*s.*sd;
q.trace=-p.r.*u.*s-p.r.*v.*z-p.r.*c.*s./z;
q.valid=L>=0 & L<1 & e>=0 & e<=1 & U>0 & D>0 & s>0 & z>0 & q.det>0 & q.trace<0;
end

function value=fieldValue(p,L,e,field)
q=eqState(p,L,e);value=q.(field);
end

function value=jointDerivative(p,rho,q)
ss=eqState(p,rho.*q,q);value=rho.*ss.NL+ss.Nell;
end

function [Lend,Nend]=coexistenceEnd(p,e)
delta=p.dR/p.r;f=(p.dS+p.lambda)/p.r;
z=zeros(size(e));mask=e<1;
z(mask)=max(1-delta./(1-e(mask)),0);
Lend=1-f./(1-p.alpha.*z);Nend=p.K.*z;
end

function root=bisectRoot(fun,lo,hi)
flo=fun(lo);fhi=fun(hi);
assert(isfinite(flo)&&isfinite(fhi)&&flo*fhi<=0, ...
    '根未被有效括住。参数改变后，当前分区结构可能已改变。');
for k=1:64
    mid=(lo+hi)/2;fm=fun(mid);
    if flo*fm<=0, hi=mid; else, lo=mid;flo=fm; end
end
root=(lo+hi)/2;
end

function a=computeA(p,n)
c=p.lambda/p.r;delta=p.dR/p.r;
a.ellU=1-delta-c/(p.beta-1);
assert(a.ellU>0&&a.ellU<1,'图(a)完整 U 形区间发生变化。');
a.ellStrong=bisectRoot(@(e) endMinusBaseA(p,e),0,a.ellU);
a.ell=linspace(0,1,n+1)';[a.Lend,~]=coexistenceEnd(p,a.ell);
e=[linspace(0,a.ellU,n) a.ellU]';e=unique(e);
lc=zeros(size(e));right=zeros(size(e));rows=repmat(rowA(p,0,a.ellU,a.ellStrong),numel(e),1);
for k=1:numel(e)
    rr=rowA(p,e(k),a.ellU,a.ellStrong);rows(k)=rr;
    if isnan(rr.Lc),lc(k)=rr.Lend;else,lc(k)=rr.Lc;end
    if isnan(rr.Lb),right(k)=rr.Lend;else,right(k)=rr.Lb;end
end
a.hormesisEll=e;a.Lc=lc;a.negativeRight=right;
e2=linspace(0,a.ellStrong,n+1)';left=zeros(size(e2));
for k=1:numel(e2)
    rr=rowA(p,e2(k),a.ellU,a.ellStrong);
    if isnan(rr.Lb),left(k)=rr.Lend;else,left(k)=rr.Lb;end
end
[right2,~]=coexistenceEnd(p,e2);
a.strongEll=e2;a.strongLeft=left;a.strongRight=right2;a.rows=rows;
end

function y=endMinusBaseA(p,e)
[~,ne]=coexistenceEnd(p,e);ss=eqState(p,0,e);y=ne-ss.N;
end

function rr=rowA(p,e,ellU,ellStrong)
[le,ne]=coexistenceEnd(p,e);ss=eqState(p,0,e);
rr=struct('ell',e,'Lend',le,'Nbase',ss.N,'Nend',ne,'Lc',NaN,'Lb',NaN);
assert(ss.valid&&ss.NL<0,'图(a)某行的基线或初始下降条件发生变化。');
if e<ellU-1e-13
    rr.Lc=bisectRoot(@(L) fieldValue(p,L,e,'NL'),0,le*(1-1e-12));
    if e<ellStrong-1e-13
        rr.Lb=bisectRoot(@(L) fieldValue(p,L,e,'N')-ss.N,rr.Lc,le*(1-1e-12));
    end
end
end

function [qe,ne]=jointEnd(p,rho)
f=(p.dS+p.lambda)/p.r;delta=p.dR/p.r;c=p.lambda/p.r;er=1-delta;
if rho>0&&rho*er>1-f
    qe=bisectRoot(@(q) coexistenceEnd(p,q)-rho*q,0,er);
    ne=p.K*(1-delta/(1-qe));
else
    if rho>0,qe=min(1,(1-f)/rho);else,qe=1;end
    if qe>=1-1e-13
        U=1-f/(1-rho);ne=p.K*U*(delta+c)/(delta+p.alpha*c);
    else
        ne=0;
    end
end
end

function rr=rayB(p,rho,b)
[qe,ne]=jointEnd(p,rho);
rr=struct('rho',rho,'qend',qe,'Nend',ne,'qc',NaN,'qb',NaN);
if rho>b.rhoTurn+1e-12&&rho<b.rhoInitial-1e-12
    rr.qc=bisectRoot(@(q) jointDerivative(p,rho,q),0,qe*(1-1e-11));
    if ne<b.N0-1e-12
        rr.qb=bisectRoot(@(q) fieldValue(p,rho*q,q,'N')-b.N0,rr.qc,qe*(1-1e-11));
    end
end
end

function b=computeB(p,n)
f=(p.dS+p.lambda)/p.r;c=p.lambda/p.r;delta=p.dR/p.r;
ss=eqState(p,0,0);assert(ss.valid,'图(b)未治疗共存基线不存在。');
b.N0=ss.N;b.rhoInitial=-ss.Nell/ss.NL;
b.rhoTurn=bisectRoot(@(rho) jointDerivative(p,rho,1),0,(1-f)*(1-1e-10));
b.rhoBaseline=1-f/(1-(b.N0/p.K)*(delta+p.alpha*c)/(delta+c));
rho=unique([linspace(b.rhoTurn,b.rhoInitial,n+1), ...
    logspace(log10(b.rhoTurn),log10(b.rhoInitial),round(n*0.65)),b.rhoBaseline]);
b.peak=zeros(numel(rho),2);b.outer=b.peak;b.baseline=zeros(0,2);
rows=repmat(rayB(p,rho(1),b),numel(rho),1);
for k=1:numel(rho)
    rr=rayB(p,rho(k),b);rows(k)=rr;
    if abs(rho(k)-b.rhoTurn)<1e-12
        qc=1;qp=1;
    elseif abs(rho(k)-b.rhoInitial)<1e-12
        qc=0;qp=0;
    else
        qc=rr.qc;qp=rr.qend;if ~isnan(rr.qb),qp=rr.qb;end
    end
    b.peak(k,:)=[rho(k)*qc qc];b.outer(k,:)=[rho(k)*qp qp];
    if ~isnan(rr.qb)
        b.baseline(end+1,:)=[rho(k)*rr.qb rr.qb]; %#ok<AGROW>
    elseif abs(rho(k)-b.rhoBaseline)<1e-12
        b.baseline(end+1,:)=[rho(k) 1]; %#ok<AGROW>
    end
end
b.rows=rows;b.ell=linspace(0,1,n+1)';[b.Lend,~]=coexistenceEnd(p,b.ell);
end

function setupAxes(ax,cfg,tag)
set(ax,'XLim',cfg.LLim,'YLim',cfg.ellLim,'Box','on','Layer','top', ...
    'FontName',cfg.FontName,'FontSize',cfg.TickFontSize,'LineWidth',0.9, ...
    'XTick',0:0.1:0.5,'YTick',0:0.2:1,'TickDir','out','Color',cfg.C.outside);
xlabel(ax,'$L$','Interpreter','latex','FontSize',cfg.AxisLabelSize);
ylabel(ax,'$\ell$','Interpreter','latex','FontSize',cfg.AxisLabelSize);
text(ax,0.5,1.035,tag,'Units','normalized','FontName',cfg.FontName, ...
    'FontSize',cfg.PanelTagSize,'VerticalAlignment','bottom','Clipping','off');
end

function drawA(ax,a,cfg)
fillPoly(ax,band(a.ell,0,a.Lend),cfg.C.green,cfg);
fillPoly(ax,band(a.hormesisEll,0,a.negativeRight),cfg.C.negative,cfg);
hatchPoly(ax,band(a.hormesisEll,a.Lc,a.negativeRight),cfg.C.weakInk,cfg.HatchWeakPixels,cfg);
strong=band(a.strongEll,a.strongLeft,a.strongRight);
fillPoly(ax,strong,cfg.C.strongBase,cfg);
hatchPoly(ax,strong,cfg.C.strongInk,cfg.HatchStrongPixels,cfg);
drawLine(ax,[a.Lc a.hormesisEll],cfg.C.ink,'-',cfg.BoundaryWidth);
drawLine(ax,[a.strongLeft a.strongEll],cfg.C.ink,'--',cfg.BoundaryWidth);
le=interp1(a.ell,a.Lend,a.ellU);
drawLine(ax,[0 a.ellU;le a.ellU],hexRGB('6C8172'),'-',0.6);
drawLine(ax,[a.Lend a.ell],cfg.C.edge,'-',0.8);
end

function drawB(ax,b,cfg)
fillPoly(ax,band(b.ell,0,b.Lend),cfg.C.green,cfg);
fillPoly(ax,[[0 0];b.outer],cfg.C.positive,cfg);
hatchPoly(ax,[[0 0];b.peak],cfg.C.strongInk,cfg.HatchStrongPixels,cfg);
mono=[0 0;b.rhoTurn 1;0 1];
fillPoly(ax,mono,cfg.C.strongBase,cfg);
hatchPoly(ax,mono,cfg.C.strongInk,cfg.HatchStrongPixels,cfg);
drawLine(ax,b.peak,cfg.C.ink,'-',cfg.BoundaryWidth);
drawLine(ax,b.baseline,cfg.C.ink,'--',cfg.BoundaryWidth);
drawLine(ax,[0 0;b.rhoTurn 1],hexRGB('A18D77'),':',0.7);
drawLine(ax,[b.Lend b.ell],cfg.C.edge,'-',0.8);
end

function xy=band(e,left,right)
e=e(:);left=left(:);right=right(:);
if isscalar(left),left=repmat(left,size(e));end
if isscalar(right),right=repmat(right,size(e));end
xy=[left e;flipud(right) flipud(e)];
end

function fillPoly(ax,xy,color,cfg)
xy=clipPolygon(xy,[cfg.LLim cfg.ellLim]);if size(xy,1)<3,return;end
patch(ax,'XData',xy(:,1),'YData',xy(:,2),'FaceColor',color, ...
    'EdgeColor','none','HandleVisibility','off','Clipping','on');
end

function drawLine(ax,xy,color,style,width)
plot(ax,xy(:,1),xy(:,2),'Color',color,'LineStyle',style, ...
    'LineWidth',width,'HandleVisibility','off','Clipping','on');
end

function hatchPoly(ax,xy,color,spacing,cfg)
xy=clipPolygon(xy,[cfg.LLim cfg.ellLim]);if size(xy,1)<3,return;end
drawnow;pos=getpixelposition(ax,true);
% 在屏幕像素坐标中生成 45 度斜线，再转回数据坐标；无需 hatchfill 工具箱。
screen=[(xy(:,1)-cfg.LLim(1))/diff(cfg.LLim)*pos(3), ...
    (xy(:,2)-cfg.ellLim(1))/diff(cfg.ellLim)*pos(4)];
[xx,yy]=hatchSegments(screen,spacing);
if isempty(xx),return;end
xx=cfg.LLim(1)+xx/pos(3)*diff(cfg.LLim);
yy=cfg.ellLim(1)+yy/pos(4)*diff(cfg.ellLim);
line(ax,xx,yy,'Color',color,'LineWidth',cfg.HatchLineWidth, ...
    'HandleVisibility','off','Clipping','on');
end

function [xx,yy]=hatchSegments(p,spacing)
% 奇偶配对规则支持本图的凹多边形，避免斜线跨出区域。
p=[p;p(1,:)];z=p(:,1)-p(:,2);xx=[];yy=[];
for level=(floor(min(z)/spacing)-1)*spacing:spacing:(ceil(max(z)/spacing)+1)*spacing
    a=z(1:end-1)-level;b=z(2:end)-level;
    hit=find((a<=0 & b>0)|(a>0 & b<=0));
    if isempty(hit),continue;end
    t=-a(hit)./(b(hit)-a(hit));
    points=p(hit,:)+t.*(p(hit+1,:)-p(hit,:));
    points=sortrows(points,1);
    assert(mod(size(points,1),2)==0,'斜线交点未成对。');
    for k=1:2:size(points,1)
        xx=[xx points(k,1) points(k+1,1) NaN]; %#ok<AGROW>
        yy=[yy points(k,2) points(k+1,2) NaN]; %#ok<AGROW>
    end
end
end

function p=clipPolygon(p,box)
% Sutherland-Hodgman 矩形裁剪，防止参数区域填色或斜线越出坐标框。
edges=[1 box(1) 1;1 box(2) -1;2 box(3) 1;2 box(4) -1];
for j=1:4
    if isempty(p),return;end
    axis=edges(j,1);edge=edges(j,2);direction=edges(j,3);
    result=zeros(0,2);prev=p(end,:);pin=(prev(axis)-edge)*direction>=-1e-13;
    for k=1:size(p,1)
        cur=p(k,:);cin=(cur(axis)-edge)*direction>=-1e-13;
        if cin~=pin
            t=(edge-prev(axis))/(cur(axis)-prev(axis));
            result(end+1,:)=prev+t*(cur-prev); %#ok<AGROW>
        end
        if cin,result(end+1,:)=cur;end %#ok<AGROW>
        prev=cur;pin=cin;
    end
    p=result;
end
end

function s=labelSpec(str,position,size)
s=struct('String',{str},'Position',position,'FontSize',size,'Rotation',0, ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'BackgroundColor','none','Interpreter','tex');
end

function placeLabels(ax,labels,cfg)
for k=1:numel(labels)
    t=labels(k);
    text(ax,t.Position(1),t.Position(2),t.String,'FontName',cfg.FontName, ...
        'FontSize',t.FontSize,'Color',cfg.C.ink,'Rotation',t.Rotation, ...
        'HorizontalAlignment',t.HorizontalAlignment,'VerticalAlignment',t.VerticalAlignment, ...
        'BackgroundColor',t.BackgroundColor,'Margin',1.2,'Interpreter',t.Interpreter,'Clipping','on');
end
end

function drawSharedLegend(fig,cfg,words)
ax=axes('Parent',fig,'Position',cfg.LegendPosition,'XLim',[0 1],'YLim',[0 1]);
hold(ax,'on');axis(ax,'off');
centers=[0.72 0.25];start=[0.003 0.255 0.507 0.759];
for k=1:8
    col=mod(k-1,4)+1;row=floor((k-1)/4)+1;
    x=start(col);y=centers(row);w=0.026;h=0.19;
    if k<=6
        colors={cfg.C.negative,cfg.C.positive,cfg.C.negative,cfg.C.strongBase,cfg.C.green,cfg.C.outside};
        patch(ax,[x x+w x+w x],[y-h/2 y-h/2 y+h/2 y+h/2],colors{k},'EdgeColor','none');
        if k==3||k==4
            icon=[x y-h/2;x+w y-h/2;x+w y+h/2;x y+h/2];
            local=cfg;local.LLim=[0 1];local.ellLim=[0 1];
            if k==3,ink=cfg.C.weakInk;gap=cfg.HatchWeakPixels;else,ink=cfg.C.strongInk;gap=cfg.HatchStrongPixels;end
            hatchPoly(ax,icon,ink,gap,local);
        end
    else
        style='-';if k==8,style='--';end
        line(ax,[x x+w],[y y],'Color',cfg.C.ink,'LineWidth',cfg.BoundaryWidth,'LineStyle',style);
    end
    text(ax,x+w+0.009,y,words{k},'FontName',cfg.FontName, ...
        'FontSize',cfg.LegendFontSize,'VerticalAlignment','middle','Color',cfg.C.ink,'Interpreter','none');
end
end

function checks=validateModel(pA,pB,data)
L=linspace(0.0004,0.4996,260);e=linspace(0.0004,0.9996,300);
[LL,EE]=meshgrid(L,e);maxResidual=0;maxJacError=0;
for p={pA,pB}
    pp=p{1};q=eqState(pp,LL,EE);ok=q.valid;
    S=q.S(ok);R=q.R(ok);H=q.H(ok);lc=LL(ok);ec=EE(ok);
    residual1=pp.r.*(1-lc).*S.*(1-(S+pp.alpha.*R)/pp.K)-(pp.dS+pp.lambda).*S;
    residual2=pp.r.*(1-ec).*R.*H-pp.dR.*R+pp.lambda.*S;
    maxResidual=max([maxResidual;abs(residual1);abs(residual2)]);
    al=pp.r.*(1-lc)/pp.K;ae=pp.r.*(1-ec)/pp.K;
    j11=-al.*S;j12=-pp.alpha.*al.*S;j21=pp.lambda-pp.beta.*ae.*R;
    j22=-ae.*R-pp.lambda.*S./R;detj=j11.*j22-j12.*j21;
    nl=(pp.dS+pp.lambda).*S./(1-lc).*(j22-j21)./detj;
    ne=pp.r.*R.*H.*(j11-j12)./detj;
    maxJacError=max([maxJacError;abs(nl-q.NL(ok))./(1+abs(nl));abs(ne-q.Nell(ok))./(1+abs(ne))]);
    assert(all(q.det(ok)>0)&&all(q.trace(ok)<0),'稳定性检查失败。');
end
assert(maxResidual<1e-9&&maxJacError<1e-8,'平衡方程或偏导核验失败。');
qB=eqState(pB,LL,EE);assert(all(qB.H(qB.valid)>0),'图(b)出现非抑制区域。');
% 扫描完整射线，不能把单调上升误标为 positive hormesis。
rho=unique([linspace(0,data.B.rhoInitial*1.4,421), ...
    logspace(-5,log10(data.B.rhoInitial*1.4),100), ...
    data.B.rhoTurn*[1-1e-5 1+1e-5],data.B.rhoInitial*[1-1e-5 1+1e-5]]);
u=unique([linspace(0,1-1e-9,1800),logspace(-12,-2,80),1-logspace(-9,-2,80)]);
maxTurns=0;
for rr=rho
    [qe,~]=jointEnd(pB,rr);q=qe*u;ss=eqState(pB,rr*q,q);
    assert(all(ss.valid),'某条射线的可行分支中断。');
    dd=rr*ss.NL+ss.Nell;turns=sum(dd(1:end-1).*dd(2:end)<0);
    expected=rr>data.B.rhoTurn&&rr<data.B.rhoInitial;
    assert(turns==expected,'图(b)射线形状与当前分类不一致。');
    maxTurns=max(maxTurns,turns);
end
example=rayB(pB,1,data.B);sp=eqState(pB,example.qc,example.qc);
checks=struct('max_equilibrium_residual',maxResidual,'max_independent_derivative_error',maxJacError, ...
    'rays_checked',numel(rho),'max_turns_on_tested_rays',maxTurns, ...
    'min_H_panel_b',min(qB.H(qB.valid)), ...
    'example_qc',example.qc,'example_qb',example.qb,'example_peak_ratio',sp.N/data.B.N0, ...
    'ell_strong_hydra_end_A',data.A.ellStrong,'ell_hormesis_end_A',data.A.ellU, ...
    'rho_turn_B',data.B.rhoTurn,'rho_initial_sign_B',data.B.rhoInitial, ...
    'numerical_scan_is_not_continuous_parameter_proof',true);
end

function caption=writeCaption(out,name,pA,pB,data)
%% 【6 修改 caption】修改下面的英文说明；参数由 pA、pB 自动插入
% 若只改参数，无需手动更新 caption 的参数数字。
% 已有 TeX 中生成标记之外的正文会保留；正文解释需随参数手动核对。
caption=sprintf([ ...
    'Hormesis and Hydra regions in the $(L,\\ell)$ plane. ' ...
    '(a) Horizontal variations use the row baseline $N^*(0,\\ell)$. ' ...
    '(b) Joint variations follow rays $\\ell=q$, $L=\\eta q$, with $\\eta$ fixed on each ray and baseline $N_0=N^*(0,0)$. ' ...
    'Blue and pink denote negative and positive hormesis, respectively; hatching marks weak or strong Hydra as indicated in the legend. ' ...
    'The narrow hatched sector beside the vertical axis in (b) is monotone strong Hydra without hormesis. ' ...
    'Solid curves mark stationary points along the stated directions; dashed curves mark nonzero baseline crossings. ' ...
    'Grey lies outside the selected stable positive-coexistence branch. ' ...
    'In (b), $H^*>0$ ensures direct inhibition by both components. ' ...
    'The panels use different parameter sets: $(r,K,d_S,d_R,\\lambda,\\alpha,\\beta)=' ...
    '(%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g)$ in (a) and ' ...
    '$(%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g)$ in (b).'], ...
    pA.r,pA.K,pA.dS,pA.dR,pA.lambda,pA.alpha,pA.beta, ...
    pB.r,pB.K,pB.dS,pB.dR,pB.lambda,pB.alpha,pB.beta);
fid=fopen(fullfile(out,[name '_caption.txt']),'w','n','UTF-8');
assert(fid>=0,'无法写入 caption。');fprintf(fid,'%s\n',caption);fclose(fid);
beginMarker='% BEGIN GENERATED FIGURE -- MATLAB updates only this block.';
endMarker='% END GENERATED FIGURE';
texBlock=sprintf(['%s\n\\begin{figure}[htbp]\n\\centering\n' ...
    '\\includegraphics[width=\\textwidth]{%s.pdf}\n' ...
    '\\caption{%s}\n\\label{fig:LellHydraHormesis}\n\\end{figure}\n%s'], ...
    beginMarker,name,caption,endMarker);
texPath=fullfile(out,[name '_caption.tex']);
if isfile(texPath)
    existing=fileread(texPath);
    first=strfind(existing,beginMarker);last=strfind(existing,endMarker);
    if numel(first)==1&&numel(last)==1&&last>first
        texOutput=[existing(1:first-1) texBlock existing(last+length(endMarker):end)];
    else
        % 兼容此前只含 figure 的自动生成文件，拒绝覆盖无标记的手改正文。
        assert(startsWith(strtrim(existing),'% Generated figure fragment,'), ...
            'TeX 文件缺少唯一生成标记；请保留正文并恢复 BEGIN/END GENERATED FIGURE 标记。');
        texOutput=sprintf('%% Generated figure fragment, not a standalone LaTeX document.\n%s\n',texBlock);
    end
else
    texOutput=sprintf('%% Generated figure fragment, not a standalone LaTeX document.\n%s\n',texBlock);
end
fid=fopen(texPath,'w','n','UTF-8');
assert(fid>=0,'无法写入 TeX caption。');
fprintf(fid,'%s',texOutput);fclose(fid);
end

function rgb=hexRGB(s)
rgb=sscanf(s,'%2x%2x%2x',[1 3])/255;
end
