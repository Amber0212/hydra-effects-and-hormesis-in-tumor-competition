function fig02_equilibria_fixed_ell(outputDir, u)
% Figure 2. Stable equilibrium burden as L varies at fixed ell.
% With no output directory, the files are written to generated/ beside this script.
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(outputDir)
    outputDir = fullfile(here,'generated');
end
if ~isfolder(outputDir), mkdir(outputDir); end

if nargin < 2, u = struct; end
out = outputDir;
parameters = readtable(fullfile(here,'data','parameters.csv'));
P = parameters{:,4:end};
family = double(char(parameters.panel))' - double('a') + 1;

% ===== 2. 颜色、线型与标记编辑区 =====

% cfg.colors=[0 .447 .698; .337 .706 .914; 0 .620 .451; .835 .369 0; .800 .475 .655; .902 .624 0];

cfg.colors = [
    1.000 0.408 0.165;   % ① 橙红色（原图左）
    0.463 0.675 0.184;   % ② 草绿色（原图左）
    0.000 0.447 0.741;   % ③ 蓝色（原图右）
    0.494 0.184 0.557;   % ④ 紫色（原图右）
    0.929 0.694 0.125;   % ⑤ 金黄色（原图右）
    0.129 0.588 0.588;   % ⑥ 青绿色（新增）
];

cfg.coexistenceStyle='-';  % 稳定共存：实线

cfg.resistantStyle='--';   % 稳定耐药单种群：虚线

cfg.tumourFreeStyle=':';   % 肿瘤消失响应：点线

cfg.lineWidth=1.5;

cfg.stationaryMarker='o'; % 驻点：空心圆

cfg.transitionMarker='^'; % 平衡类型转换：三角形

cfg.crossingMarker='d';   % 基线交点：空心菱形，仅标注非零L

cfg.markerSize=5;

% ===== 3. 显示开关：保留子图图例，补充端点标注和统一线型图例 =====

cfg.showStationary=true;

cfg.showTransitions=true;

cfg.showBaselineCrossings=true;

cfg.showFixedBaselines=true;       % 本组N*(0,ell_bar)，点划线

cfg.showUntreatedBaseline=true;    % 每个子图仅Set I的N*(0,0)，灰色点线

cfg.showLegend=true;              % 子图图例：最终落点或 alpha*beta 的关系

cfg.showDomainEndpoints=true;     % 与横轴数值刻度同排：L_-=0 及彩色 L_+

cfg.showStyleLegend=true;         % 图底部：实线、虚线、点线、点划线的含义

cfg.endpointFontSize=10;

cfg.exportFigures=true;

cfg.figureSize=[900 800];          % 端点与刻度同排，底部保留统一线型图例
% ===== 各子图网格间距（a、b、c、d）=====
cfg.xStep = [0.1, 0.15, 0.1, 0.1]; 
cfg.yStep = [0.05, 0.2, 0.1, 0.1];

% 可用u.parameter={'a',1,'dS',0.60}单独修改某条曲线。

if isfield(u,'parameter')

 names={'r','K','dS','dR','lambda','alpha','beta','ell_bar'};

 updates=u.parameter;

 if size(updates,2)~=4, error('u.parameter必须是四列cell：子图、序号、参数名、数值。'); end

 for j=1:size(updates,1)

  panel=find(strcmpi(char(updates{j,1}),{'a','b','c','d'}),1);

  col=find(strcmp(char(updates{j,3}),names),1);

  if isempty(panel)||isempty(col), error('子图或参数名不正确。'); end

  indices=find(family==panel); number=updates{j,2};

  if ~isscalar(number)||number~=fix(number)||number<1||number>numel(indices), error('曲线序号不正确。'); end

  P(indices(number),col)=updates{j,4};

 end

end

fields=fieldnames(u);

for j=1:numel(fields)

 name=fields{j};

 if strcmp(name,'parameter'), continue; end

 if ~isfield(cfg,name), error('未知显示设置：%s',name); end

 cfg.(name)=u.(name);

end

assert(size(cfg.colors,1)>=6 && size(cfg.colors,2)==3,'颜色表应至少为6行3列。');

cases=cell(1,size(P,1)); summary=zeros(size(P,1),13); data=[];

for k=1:size(P,1)

 setNumber=sum(family(1:k)==family(k));

 p=P(k,:); [~,rp]=endpoints(p); assert(rp>0 && rp<1,'无有效内部平衡区间。');

 L=rp*(1-cos(linspace(0,pi-.001,2001)))/2;

 z=equilibrium(L,p); z0=equilibrium(0,p); zp=equilibrium(rp,p);

 % 从L=0画起前，必须先通过完整分支的正性和稳定性检查。

 assert(all(z.S>0 & z.R>0 & z.D>0 & z.det>0 & z.trace<0), ...
  '参数组%d不满足完整稳定内部平衡分支要求。',k);

 residual=max([max(abs(z.f1)),max(abs(z.f2))]); assert(residual<2e-11);

 lc=zerosOnGrid(L,z.T,@(v) score(v,p));

 lb=zerosOnGrid(L,z.N-z0.N,@(v) burden(v,p)-z0.N);

 if family(k)==1

  assert(all(z.T>0) && isempty(lc) && isempty(lb),'(a)参数组%d已不属于全程单增。',k);

 elseif family(k)==2

  assert(all(z.T<0) && isempty(lc) && isempty(lb),'(b)参数组%d已不属于全程单减。',k);

 else

  product=p(6)*p(7);

  if setNumber==1, assert(product<1-1e-10,'alpha*beta关系已改变。');

  elseif setNumber==2, assert(abs(product-1)<1e-10,'此组应满足alpha*beta=1。');

  else, assert(product>1+1e-10,'此组应满足alpha*beta>1。');end

  assert(numel(lc)==1 && z.T(1)<0 && z.T(end)>0,'水螅参数组%d已不属于先减后增。',k);

  if family(k)==3, assert(isempty(lb) && all(z.N(2:end)<z0.N),'原弱水螅组已改变分类。');

  else, assert(numel(lb)==1 && lc<lb && lb<rp,'原强水螅组已改变分类。'); end

 end

 r=p(1);K=p(2);F=p(3)+p(5);growth=r*(1-p(8));

 tailSpan=min(.12*rp,.8*(1-rp));Lt=rp+tailSpan*linspace(1e-6,1,151);

 if growth>p(4)

  Nt=K*(1-p(4)/growth);sty=cfg.resistantStyle;

  eig1=r*(1-Lt).*(1-p(6)*Nt/K)-F; eig2=-(growth-p(4));

 else

  Nt=0;sty=cfg.tumourFreeStyle; eig1=r*(1-Lt)-F; eig2=growth-p(4);

 end

 assert(all(eig1<0) && eig2<0,'边界延续不稳定。');

 if family(k)==3, assert(Nt<=z0.N+1e-10); end

 if family(k)==1 || (family(k)==4 && setNumber>=2), assert(abs(zp.N-Nt)<1e-9,'该曲线不再连续接到边界平衡。'); end

 q=linspace(.08*rp,.92*rp,80); h=rp*1e-5;

 zz=equilibrium(q,p);za=equilibrium(q+h,p);zb=equilibrium(q-h,p);

 derivativeError=max(abs(zz.derivative-(za.N-zb.N)/(2*h))./(1+abs(zz.derivative)));

 assert(derivativeError<1e-6);

 for b=lb

  atb=equilibrium(b,p);assert(abs(atb.N-z0.N)<1e-10);

  a=r*(1-p(8))/K;rb=p(5)*z0.N/(a*z0.R*(p(7)-1));

  assert(abs(atb.R-rb)<1e-9 && atb.S>0 && atb.det>0);

 end

 p00=p;p00(8)=0;z00=equilibrium(0,p00);

 cases{k}=struct('p',p,'family',family(k),'number',setNumber,'L',L,'z',z, ...
  'left',0,'right',rp,'N0',z0.N,'N00',z00.N,'Np',zp.N,'Nt',Nt,'Lt',Lt, ...
  'sty',sty,'lc',lc,'lb',lb,'crossings',[0 lb]);

 if isempty(lc),cv=NaN;else,cv=lc;end

 if isempty(lb),bv=NaN;else,bv=lb;end

 summary(k,:)=[family(k),setNumber,0,rp,z0.N,z00.N,zp.N,Nt,cv,bv,residual,derivativeError,z.T(1)];

 data=[data;k*ones(numel(L),1),L(:),z.S(:),z.R(:),z.N(:),z.N(:)/z0.N,z.derivative(:),z.det(:),z.trace(:)]; %#ok<AGROW>

end

render(cases,cfg,out,false); % 图1：实际L、实际N


writetable(array2table([P summary],'VariableNames',{'r','K','dS','dR','lambda','alpha','beta','ell_bar', ...
 'Panel','SetNumber','I_minus','I_plus','N_baseline','N_untreated','N_end','N_boundary','L_c','L_b', ...
 'MaxResidual','DerivativeError','T_initial'}),fullfile(out,'equilibrium_summary.csv'));
 
writetable(array2table(data,'VariableNames',{'Case','L','S_star','R_star','N_star','N_ratio','dN_dL','det_J','trace_J'}), ...
 fullfile(out,'coexistence_curves.csv'));

tail = cell(numel(cases),1);
for k = 1:numel(cases)
    current = cases{k};
    n = numel(current.Lt);
    tail{k} = [repmat(k,n,1),current.Lt(:),repmat(current.Nt,n,1), ...
        repmat(current.Nt/current.N0,n,1),repmat(2+(current.Nt==0),n,1)];
end
writetable(array2table(vertcat(tail{:}),'VariableNames', ...
    {'Case','L','N_star','N_ratio','EquilibriumType'}), ...
    fullfile(out,'boundary_curves.csv'));

fid=fopen(fullfile(out,'baseline_intersections.csv'),'w');

fprintf(fid,'Panel,SetNumber,L,N_baseline\n');

for k=1:numel(cases)

 c=cases{k};for b=c.crossings,fprintf(fid,'%d,%d,%.12g,%.12g\n',c.family,c.number,b,c.N0);end

end

fclose(fid);

fprintf('All %d complete stable branches passed positivity, stability, derivative and classification checks.\n',numel(cases));

end

function v=score(L,p)

z=equilibrium(L,p);v=z.T;

end

function v=burden(L,p)

z=equilibrium(L,p);v=z.N;

end

function rootsFound=zerosOnGrid(L,v,fun)

idx=find(v(1:end-1).*v(2:end)<0);rootsFound=zeros(1,numel(idx));

for j=1:numel(idx),rootsFound(j)=fzero(fun,[L(idx(j)) L(idx(j)+1)]);end

end

function render(cases,cfg,out,ratio)

fig=figure('Color','w','Visible','on','Units','pixels','Position',[40 60 cfg.figureSize]);
% grid on 

stem='fig02_equilibria_fixed_ell';

set(fig,'Name',stem,'NumberTitle','off');panelLabels={'(a)','(b)','(c)','(d)'};roman={'I','II','III','IV','V','VI'};

positions=[.10 .60 .38 .34;
    .59 .60 .38 .34;
    .10 .14 .38 .34; 
    .59 .14 .38 .34];

for f=1:4

 ax=axes(fig,'Position',positions(f,:));hold(ax,'on');
 set(ax,'Color',[.99 .995 1]);  % 子图内部：很淡的蓝色背景
 grid(ax,'on');                % 显示网格线
 set(ax,'GridColor',[.6 .65 .7],'GridAlpha',0.1);%GridAlpha 越小，网格线越淡
 

% grid on 

 set(ax,'FontName','Times New Roman','FontSize',10,'LineWidth',.65,'Box','on');

 th=title(ax,panelLabels{f},'FontSize',11,'FontWeight','normal');

 set(th,'Units','normalized','Position',[0.5 1.035 0],'HorizontalAlignment','center');

 indices=find(cellfun(@(c)c.family==f,cases));ys=[];xs=[];handles=gobjects(numel(indices),1);
 panelColors=zeros(numel(indices),3);
 leftEnds=zeros(1,numel(indices));rightEnds=zeros(1,numel(indices));

 for j=1:numel(indices)

  % c=cases{indices(j)};
  % if f==2
  %     colorIndex=j+1;
  % if f==3
  %     colorIndex=j+3;
  % if f==4
  %      colorIndex=j+3;
  % end

c=cases{indices(j)};

if f==3 || f==4
    colorIndex=j+3;       % 图(c)(d)：紫、黄、青绿
elseif f==2 && j==1
    colorIndex=3;         % 图(b)原橙红色那条：改为蓝色
else
    colorIndex=j;
end

  color=cfg.colors(colorIndex,:);if ratio,scale=c.N0;else,scale=1;end
  panelColors(j,:)=color;leftEnds(j)=c.left;rightEnds(j)=c.right;

  if cfg.showFixedBaselines && ~ratio,yline(ax,c.N0,'-.','Color',color,'LineWidth',1);end

  handles(j)=plot(ax,c.L,c.z.N/scale,cfg.coexistenceStyle,'Color',color,'LineWidth',cfg.lineWidth);

  if f<=2                     % 图(a)(b)：最终平衡类型
    if c.Nt>0
        label=['ends at $E_R$'];
    else
        label=['ends at $E_0$'];
    end
else                        % 图(c)(d)：alpha*beta 与 1 的关系
    ab=c.p(6)*c.p(7);
    if abs(ab-1)<1e-10
        relation='=';
    elseif ab<1
        relation='<';
    else
        relation='>';
    end
    label=[' $\alpha\beta' relation '1$'];
end
set(handles(j),'DisplayName',label);

  plot(ax,c.Lt,(c.Nt/scale)*ones(size(c.Lt)),c.sty,'Color',color,'LineWidth',cfg.lineWidth);


  if cfg.showStationary && ~isempty(c.lc)

   zc=equilibrium(c.lc,c.p);plot(ax,c.lc,zc.N/scale,cfg.stationaryMarker, ...
    'MarkerFaceColor','w','MarkerEdgeColor',color,'MarkerSize',cfg.markerSize,'LineWidth',1.1);

text(ax,c.lc+0.004*c.right,zc.N/scale - 0.008*zc.N/scale ,'$L_c$', ...
    'Interpreter','latex','Color',color,'FontSize',10, ...
    'HorizontalAlignment','left','VerticalAlignment','top');


  end

  




  if cfg.showTransitions

   plot(ax,c.right,c.Np/scale,cfg.transitionMarker,'Color',color,'MarkerFaceColor',color,'MarkerSize',cfg.markerSize);

   if abs(c.Np-c.Nt)>1e-7,plot(ax,c.right,c.Nt/scale,cfg.transitionMarker,'Color',color,'MarkerFaceColor',color,'MarkerSize',cfg.markerSize);end

  end

  if cfg.showBaselineCrossings && ~isempty(c.lb)
   % 仅标注非零交点；c.crossings 保留 L=0，供 CSV 输出。
   plot(ax,c.lb,(c.N0/scale)*ones(size(c.lb)),cfg.crossingMarker, ...
    'MarkerFaceColor','w','MarkerEdgeColor',color,'MarkerSize',cfg.markerSize,'LineWidth',1.1,'Clipping','off');

text(ax,c.lb-0.08*c.right,c.N0/scale,'$L_b$', ...
    'Interpreter','latex','Color',color,'FontSize',10, ...
    'HorizontalAlignment','left','VerticalAlignment','bottom');
  end

  ys=[ys c.z.N/scale c.N0/scale c.Np/scale c.Nt/scale];xs=[xs c.Lt]; %#ok<AGROW>

 end

 if cfg.showFixedBaselines && ratio,yline(ax,1,'-.','Color',[.25 .25 .25],'LineWidth',.8);end
 % 
 % if cfg.showUntreatedBaseline
 % 
 %  rep=cases{indices(1)};if ratio,scale=rep.N0;else,scale=1;end
 % 
 %  yline(ax,rep.N00/scale,':','Color',[.6 .6 .6],'LineWidth',1.5);ys=[ys rep.N00/scale];
 % 
 % end

 span=max(ys)-min(ys);ylim(ax,[min(ys)-.08*span max(ys)+.09*span]);

 xmax=max(xs);xlim(ax,[-.012*xmax 1.035*xmax]);
% ===== 当前子图独立设置刻度与网格 =====
dx = cfg.xStep(f);
if ratio
    dyList = [0.05, 0.2, 0.2, 0.2]; % 归一化图 (a)-(d)
else
    dyList = [0.05, 0.2, 0.1, 0.1]; % 实际N图 (a)-(d)
end
dy = dyList(f);

xl = xlim(ax);
yl = ylim(ax);

ax.XTick = ceil(xl(1)/dx)*dx : dx : floor(xl(2)/dx)*dx;
ax.YTick = ceil(yl(1)/dy)*dy : dy : floor(yl(2)/dy)*dy;

 xlab=xlabel(ax,'$L$','Interpreter','latex','FontSize',11);
 if cfg.showDomainEndpoints
  labelDomainEndpoints(ax,leftEnds,rightEnds,panelColors,cfg);
  set(xlab,'Units','normalized','Position',[.5 -.18 0]);
 end

 if f==1 || f==3

  if ratio,ylabel(ax,'$N^*/N^*(0,\bar\ell)$','Interpreter','latex','FontSize',11);

  else,ylabel(ax,'$N^*$','Interpreter','latex','FontSize',11);end

 end

 % if cfg.showLegend,legend(ax,handles,roman(1:numel(indices)),'Box','off','Location','best','FontSize',9);end

if cfg.showLegend
    % legend(ax,handles,'Interpreter','latex', ...
    %     'Box','off','Location','best','FontSize',9);

     lg=legend(ax,handles,'Interpreter','latex', ...
        'Box','off','Location','best','FontSize',10);
    lg.ItemTokenSize=[12 10];  % 缩短图例线段
end

end

if cfg.showStyleLegend
 addStyleLegend(fig,cfg);
end

% 没有总标题。底部图例统一解释线型；端点也应在论文图注中定义。
paperHeight=7.6*cfg.figureSize(2)/cfg.figureSize(1);
set(fig,'PaperUnits','inches','PaperPosition',[0 0 7.6 paperHeight],'PaperSize',[7.6 paperHeight]);

drawnow;
if cfg.exportFigures
 print(fig,fullfile(out,[stem '.pdf']),'-dpdf','-painters');
end

end


function labelDomainEndpoints(ax,leftEnds,rightEnds,colors,cfg)
% 端点直接融入横轴刻度行：保留数值刻度，用彩色 L_+ 标注真实端点。
% 清空与端点文字过近的数值标签，避免两层、三层文字堆叠。
limits=xlim(ax);yrange=ylim(ax);width=diff(limits);height=diff(yrange);
assert(max(abs(leftEnds-leftEnds(1)))<1e-12,'左端点不同，需要逐条标注 L_-。');
ticks=unique([get(ax,'XTick') leftEnds(1)]);
tickLabels=arrayfun(@(v)sprintf('$%g$',v),ticks,'UniformOutput',false);
for n=1:numel(ticks)
 if abs(ticks(n)-leftEnds(1))<1e-12
  if abs(leftEnds(1))<1e-12
   tickLabels{n}='$L_-=0$';
  else
   tickLabels{n}='$L_-$';
  end
 elseif any(abs(ticks(n)-rightEnds)<.08*width)
  tickLabels{n}='';
 end
end
set(ax,'XTick',ticks,'XTickLabel',tickLabels,'TickLabelInterpreter','latex');
for j=1:numel(rightEnds)
 xn=(rightEnds(j)-limits(1))/width;
 line(ax,[rightEnds(j) rightEnds(j)],yrange(1)+[0 -.016]*height, ...
  'Color',colors(j,:),'LineWidth',.9,'Clipping','off','HandleVisibility','off');
 text(ax,xn,-.042,'$L_+$','Units','normalized','Interpreter','latex', ...
  'FontSize',cfg.endpointFontSize,'Color',colors(j,:), ...
  'HorizontalAlignment','center','VerticalAlignment','top','Clipping','off', ...
  'HandleVisibility','off');
end
end

% function addStyleLegend(fig,cfg)
% % 独立的图例轴：线型代表平衡类型，颜色继续代表各参数组。
% keyAx=axes(fig,'Position',[.10 .018 .87 .035],'Visible','off');
% hold(keyAx,'on');
% h=gobjects(4,1);
% styles={cfg.coexistenceStyle,cfg.resistantStyle,cfg.tumourFreeStyle,'-.'};
% labels={'Stable interior','$E_R$','$E_0$','Baseline'};
% for j=1:4
%  h(j)=plot(keyAx,NaN,NaN,'LineStyle',styles{j},'Color',[.2 .2 .2], ...
%   'LineWidth',cfg.lineWidth);
% end
% lg=legend(keyAx,h,labels,'Interpreter','latex','Orientation','horizontal', ...
%  'NumColumns',4,'Box','off','FontSize',10);
% lg.Units='normalized';lg.Position=[.13 .018 .80 .045];
% lg.ItemTokenSize=[24 10];
% end

function z=equilibrium(L,p)

r=p(1); K=p(2); ds=p(3); dr=p(4); la=p(5); al=p(6); be=p(7); el=p(8);

U=K*(1-(ds+la)./(r*(1-L))); a=r*(1-el)/K;

A=a*(1-al*be); B=a*be*U-r*(1-el)+dr+al*la; C=-la*U; D=B.^2-4*A*C;

if abs(A)<1e-13, R=-C./B; else, R=2*C./(-B-sqrt(max(D,0))); end

S=U-al*R; j11=-r*(1-L).*S/K; j12=al*j11; j21=la-a*be*R; j22=-a*R-la*S./R;

detJ=j11.*j22-j12.*j21; T=a*(be-1)*R.^2-la*(S+R);

z=struct('S',S,'R',R,'N',S+R,'T',T,'det',detJ,'trace',j11+j22,'D',D, ...
 'derivative',(ds+la)*S.*T./((1-L).*R.*detJ), ...
 'f1',r*S.*(1-(S+al*R)/K).*(1-L)-(ds+la)*S, ...
 'f2',r*R.*(1-(R+be*S)/K)*(1-el)-dr*R+la*S);

end

function [L1,right]=endpoints(p)

r=p(1); K=p(2); ds=p(3); dr=p(4); la=p(5); al=p(6); be=p(7); el=p(8);

F=ds+la; a=r*(1-el)/K; U0=K*(1-F/r); RR=K-dr/a; L0=1-F/r;

den=r*(1-al*RR/K); if den>0, L1=1-F/den; else, L1=-Inf; end

co=[(a*be)^2,2*a*be*(-r*(1-el)+dr+al*la)+4*a*(1-al*be)*la, ...
 (-r*(1-el)+dr+al*la)^2]; folds=[];

if abs(al*be-1)>1e-10

 us=roots(co);

 for j=1:numel(us)

  if abs(imag(us(j)))<1e-10 && real(us(j))>0 && real(us(j))<U0

   u=real(us(j)); rf=-(a*be*u-r*(1-el)+dr+al*la)/(2*a*(1-al*be)); sf=u-al*rf;

   if rf>0 && sf>0, folds(end+1)=1-F/(r*(1-u/K)); end %#ok<AGROW>

  end

 end

end

right=min([L0 folds]); if isempty(folds) && RR>0 && L1>0 && L1<right, right=L1; end

end
