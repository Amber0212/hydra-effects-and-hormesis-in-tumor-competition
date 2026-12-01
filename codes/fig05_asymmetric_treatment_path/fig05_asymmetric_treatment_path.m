function fig05_asymmetric_treatment_path(outputDir)
% Figure 5. Asymmetric joint treatment along L = rho q and ell = q.
% With no output directory, the files are written to generated/ beside this script.
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(outputDir)
    outputDir = fullfile(here,'generated');
end
if ~isfolder(outputDir), mkdir(outputDir); end

parameters = readtable(fullfile(here,'data','parameters.csv'));
P = parameters{:,4:end};
% 中文编辑区：颜色、线型、宽度和输出清晰度。
cfg.colors = [0 114 178;213 94 0]/255;
cfg.styles = {'-','--'}; cfg.lineWidth=1.45; cfg.resolution=600;
cfg.stationaryMarker='o';cfg.baselineMarker='d';cfg.endpointMarker='^';
cfg.showInset=true;
cfg.showDomainEndpoints=true; % 主图横轴：q_-=0，各稳定分支的真实 q_+
cfg.tickFontSize=10;cfg.titleFontSize=11;cfg.labelFontSize=11;
cfg.xlabelY=-.11;            % 横轴 q 标签的上下位置，越接近0越靠近图像
cfg.showGrid=true;cfg.gridAlpha=.1;
% 两个数依次对应主图(a)、(b)；间距越小，网格越密。
cfg.xStep=[.2 .2];
cfg.yStepN=[.1 .04];       % 实际总肿瘤量图的纵向刻度间距
cfg.yStepRatio=[.2 .01];   % 归一化图的纵向刻度间距
out=outputDir;
C=cell(1,4);
for k=1:4,C{k}=calculate(P(k,:),k);end
ratio=false;
f=figure('Color','w','Units','inches','Position',[1 1 11 330/72]);
set(f,'PaperPositionMode','auto');
axa=axes(f,'Position',[62/792 55/330 298/792 242/330]);hold(axa,'on');
if ratio,ya=[0 1.4];ta=regular_ticks(ya,cfg.yStepRatio(1));
else,ya=[0 .65];ta=regular_ticks(ya,cfg.yStepN(1));end
setup_axes(axa,[0 1],ya,regular_ticks([0 1],cfg.xStep(1)),ta,'(a)',ratio,false,cfg);
render_cases(axa,C(1:2),cfg,ratio,false);
if cfg.showDomainEndpoints,label_path_endpoints(axa,C(1:2),cfg);end
axb=axes(f,'Position',[451/792 55/330 298/792 242/330]);hold(axb,'on');
if ratio,yb=[.975 1.035];tb=regular_ticks(yb,cfg.yStepRatio(2));
else,yb=[1.40 1.54];tb=regular_ticks(yb,cfg.yStepN(2));end
setup_axes(axb,[0 1],yb,regular_ticks([0 1],cfg.xStep(2)),tb,'(b)',ratio,false,cfg);
render_cases(axb,C(3:4),cfg,ratio,false);
if cfg.showDomainEndpoints,label_path_endpoints(axb,C(3:4),cfg);end
if cfg.showInset
 if ratio,pos=[480/792 91/330 150/792 52/330];yi=[.975 1.03];ti=[.98 1 1.02];
 else,pos=[480/792 166/330 135/792 45/330];yi=[1.40 1.54];ti=[1.42 1.48 1.54];end
 ai=axes(f,'Position',pos);hold(ai,'on');
 setup_axes(ai,[.95 1],yi,[.950 .975 1],ti,'',ratio,true,cfg);
 render_cases(ai,C(3:4),cfg,ratio,true);
end
stem='fig05_asymmetric_treatment_path';
exportgraphics(f,fullfile(out,[stem '.pdf']),'ContentType','vector');
T=table((1:4)',P(:,8),cellfun(@(z)z.N0,C)',cellfun(@(z)z.qc(1),C)',...
 cellfun(@(z)z.qc(2),C)',cellfun(@(z)z.Nc(1)/z.N0,C)',cellfun(@(z)z.Nc(2)/z.N0,C)',...
 'VariableNames',{'Case','rho','N0','q1','q2','N1_over_N0','N2_over_N0'});
writetable(T,fullfile(out,'stationary_thresholds.csv'));disp(T);
curves = cell(size(C));
crossings = cell(size(C));
for k = 1:numel(C)
    current = C{k};
    n = numel(current.q);
    curves{k} = [repmat(k,n,1),current.q(:),current.N(:), ...
        current.N(:)/current.N0,[zeros(n-1,1);1]];
    crossings{k} = [repmat(k,numel(current.qb),1),current.qb(:), ...
        repmat(current.N0,numel(current.qb),1)];
end
writetable(array2table(vertcat(curves{:}),'VariableNames', ...
    {'Case','q','N_star','N_over_N0','is_endpoint_limit'}), ...
    fullfile(out,'burden_curves.csv'));
writetable(array2table(vertcat(crossings{:}),'VariableNames', ...
    {'Case','q_b','N_baseline'}),fullfile(out,'baseline_intersections.csv'));
end

function c=calculate(p,k)
r=p(1);f=(p(3)+p(5))/r;rho=p(8);bound=min(1,(1-f)/rho);
u=unique([linspace(0,1-1e-9,18000) 1-logspace(-10,-2,1500)]);
q=bound*u;z=state(p,q);ok=cumprod(double(z.valid))>0;
assert(ok(1),'基线不存在于稳定正共存分支。');
first=find(~ok,1);
if isempty(first),qe=bound;
else
 a=q(first-1);b=q(first);
 for it=1:65,m=(a+b)/2;v=state(p,m);if v.valid,a=m;else,b=m;end,end
 qe=(a+b)/2;
end
q=qe*unique([linspace(0,1-1e-8,14000) 1-logspace(-10,-2,1500)]);
z=state(p,q);ok=cumprod(double(z.valid))>0;q=q(ok);z=state(p,q);n0=z.N(1);
qc=roots_bracketed(q,z.derivative,@(x) path_derivative(p,x));
qb=roots_bracketed(q,z.N-n0,@(x) burden(p,x)-n0);
assert(numel(qc)==2,'调参后驻点数量改变。');nc=arrayfun(@(x)burden(p,x),qc);
if k<=2,assert(z.derivative(1)<0);else,assert(z.derivative(1)>0);end
if k==1,assert(nc(2)<n0 && isempty(qb));end
if k==2,assert(nc(2)>n0 && numel(qb)==2);end
if k==3,assert(nc(2)>n0 && isempty(qb));end
if k==4,assert(nc(2)<n0 && numel(qb)==2);end
if abs(qe-1)<1e-8 && rho<1
 U=1-f/(1-rho);ne=p(2)*U*(p(4)+p(5))/(p(4)+p(6)*p(5));
elseif abs(qe-bound)<1e-8 && bound<1,ne=0;
else,ne=burden(p,qe*(1-1e-10));end
S=z.S;R=z.R;K=p(2);a=p(6);b=p(7);
res1=r*(1-rho*q).*S.*(1-(S+a*R)/K)-(p(3)+p(5))*S;
res2=r*(1-q).*R.*z.H-p(4)*R+p(5)*S;
assert(max(abs([res1 res2]))<1e-8,'平衡残差超标。');
assert(all(z.det>0 & z.trace<0 & S>0 & R>0),'稳定性或正性不满足。');
c=struct('p',p,'q',[q qe],'N',[z.N ne],'N0',n0,'qc',qc,'Nc',nc,'qb',qb,'qe',qe,'Ne',ne);
end

function z=state(p,q)
r=p(1);K=p(2);ds=p(3);dr=p(4);la=p(5);a=p(6);b=p(7);rho=p(8);
f=(ds+la)/r;c=la/r;delta=dr/r;u=1-rho*q;v=1-q;U=1-f./u;
A=v*(a*b-1);B=v.*(1-b*U)-delta-a*c;C=c*U;D=B.^2-4*A.*C;sd=sqrt(max(D,0));
R=2*C./(-B+sd);S=U-a*R;N=S+R;H=1-R-b*S;Up=-f*rho./u.^2;
Pq=-(a*b-1)*R.^2+(-(1-b*U)-v*b.*Up).*R+c*Up;
dn=K*(Up+(1-a)*Pq./sd);detJ=r*r*u.*S.*sd;tr=-r*u.*S-r*v.*R-r*c*S./R;
valid=q>=0 & q<1 & u>0 & U>0 & D>0 & S>0 & R>0 & detJ>0 & tr<0;
z=struct('S',K*S,'R',K*R,'N',K*N,'H',H,'derivative',dn,'det',detJ,'trace',tr,'valid',valid);
end
function y=burden(p,q),z=state(p,q);y=z.N;end
function y=path_derivative(p,q),z=state(p,q);y=z.derivative;end
function roots=roots_bracketed(q,y,fun)
idx=find(y(1:end-1).*y(2:end)<0);roots=zeros(1,numel(idx));
for j=1:numel(idx),roots(j)=fzero(fun,[q(idx(j)) q(idx(j)+1)],optimset('TolX',1e-13));end
end

function setup_axes(ax,xl,yl,xt,yt,letter,ratio,inset,cfg)
if ~inset
 % 为端点刻度文字和 y=0 处的三角标记留少量边距。
 xl=xl+[-.012 .035]*diff(xl);
 if yl(1)==0,yl(1)=yl(1)-.035*diff(yl);end
end
set(ax,'FontName','Times New Roman','FontSize',cfg.tickFontSize,...
 'FontWeight','normal','LineWidth',.65,'Box','on',...
 'TickLabelInterpreter','latex','TickDir','out','TickLength',[.012 .012],...
 'XLim',xl,'YLim',yl,'XTick',xt,'YTick',yt,'Color',[.99 .995 1],...
 'GridColor',[.6 .65 .7],'GridAlpha',cfg.gridAlpha);
if cfg.showGrid,grid(ax,'on');else,grid(ax,'off');end
if inset
 set(ax,'FontSize',8,'TickLength',[.018 .018]);xtickformat(ax,'%.3f');
 if ratio,ytickformat(ax,'%.2f');else,ytickformat(ax,'%.3f');end
else
 xlab=xlabel(ax,'$q$','Interpreter','latex','FontSize',cfg.labelFontSize);
 set(xlab,'Units','normalized','Position',[.5 cfg.xlabelY 0]);
 if ratio
  ylabel(ax,'$N^*(q)/N^*(0)$','Interpreter','latex','FontSize',cfg.labelFontSize);
  ytickformat(ax,'%.2f');
 else
  ylabel(ax,'$N^*(q)$','Interpreter','latex','FontSize',cfg.labelFontSize);
 end
 % 与4.1/4.2一致：(a)(b)居中、11号、正常字重，不再左对齐。
 th=title(ax,letter,'FontName','Times New Roman','FontSize',cfg.titleFontSize,...
  'FontWeight','normal','Interpreter','tex');
 set(th,'Units','normalized','Position',[.5 1.035 0],'HorizontalAlignment','center');
end
end

function render_cases(ax,C,cfg,ratio,inset)
common=ratio || all(cellfun(@(c)abs(c.N0-C{1}.N0)<1e-12,C));
if common
 if ratio,base=1;else,base=C{1}.N0;end
 yline(ax,base,'-.','Color',[.47 .47 .47],'LineWidth',.8);
else
 for j=1:2,yline(ax,C{j}.N0,'-.','Color',cfg.colors(j,:),'LineWidth',.65);end
end
for j=1:2
 c=C{j};col=cfg.colors(j,:);if ratio,scale=c.N0;else,scale=1;end
 base=c.N0/scale;
 plot(ax,c.q,c.N/scale,'Color',col,'LineStyle',cfg.styles{j},'LineWidth',cfg.lineWidth);
 for k=1:2
  if c.qc(k)>=ax.XLim(1) && c.qc(k)<=ax.XLim(2)
   plot(ax,c.qc(k),c.Nc(k)/scale,cfg.stationaryMarker,'MarkerFaceColor','w','MarkerEdgeColor',col,'MarkerSize',5,'LineWidth',.8);
  end
 end
 for x=c.qb
  if x>=ax.XLim(1) && x<=ax.XLim(2)
   plot(ax,x,base,cfg.baselineMarker,'MarkerFaceColor','w','MarkerEdgeColor',col,'MarkerSize',5,'LineWidth',.8);
  end
 end
 if ~inset && c.qe<1-1e-8
  plot(ax,c.qe,c.Ne/scale,cfg.endpointMarker,'MarkerFaceColor','w','MarkerEdgeColor',col,'MarkerSize',5,'LineWidth',.8);
 end
end
end

function label_path_endpoints(ax,C,cfg)
% q_+由calculate返回的qe确定，不能把显示范围的右边缘误当成分支终点。
rightEnds=cellfun(@(c)c.qe,C);
limits=xlim(ax);yrange=ylim(ax);width=diff(limits);height=diff(yrange);
common=max(rightEnds)-min(rightEnds)<1e-8;
ticks=unique([get(ax,'XTick') 0]);
if common,ticks=unique([ticks mean(rightEnds)]);end
labels=arrayfun(@(v)sprintf('$%g$',v),ticks,'UniformOutput',false);
for n=1:numel(ticks)
 if abs(ticks(n))<1e-12
  labels{n}='$q_-=0$';
 elseif common && abs(ticks(n)-mean(rightEnds))<1e-8
  if abs(ticks(n)-1)<1e-8,labels{n}='$q_+=1$';else,labels{n}='$q_+$';end
 elseif any(abs(ticks(n)-rightEnds)<.065*width)
  labels{n}='';
 end
end
set(ax,'XTick',ticks,'XTickLabel',labels,'TickLabelInterpreter','latex');
if common,return;end
align=repmat({'center'},1,numel(C));offset=zeros(1,numel(C));
[sortedEnds,order]=sort(rightEnds);
for n=1:numel(order)-1
 if sortedEnds(n+1)-sortedEnds(n)<.09*width
  align{order(n)}='right';offset(order(n))=-.006;
  align{order(n+1)}='left';offset(order(n+1))=.006;
 end
end
for j=1:numel(C)
 x=rightEnds(j);if x<limits(1)||x>limits(2),continue;end
 xn=(x-limits(1))/width;col=cfg.colors(j,:);
 line(ax,[x x],yrange(1)+[0 -.016]*height,'Color',col,'LineWidth',.9,...
  'Clipping','off','HandleVisibility','off');
 text(ax,xn+offset(j),-.042,'$q_+$','Units','normalized','Interpreter','latex',...
  'Color',col,'FontSize',cfg.tickFontSize,'HorizontalAlignment',align{j},...
  'VerticalAlignment','top','Clipping','off','HandleVisibility','off');
end
end

function ticks=regular_ticks(limits,step)
assert(isscalar(step) && isfinite(step) && step>0,'网格间距必须为正数。');
ticks=ceil(limits(1)/step)*step:step:floor(limits(2)/step)*step;
ticks(abs(ticks)<1e-12)=0;
end
