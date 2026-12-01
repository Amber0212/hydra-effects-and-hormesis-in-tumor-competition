function fig04_symmetric_treatment_path(outputDir, user)
% Figure 4. Symmetric joint treatment along L = ell = q.
% With no output directory, the files are written to generated/ beside this script.
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(outputDir)
    outputDir = fullfile(here,'generated');
end
if ~isfolder(outputDir), mkdir(outputDir); end

if nargin < 2, user = struct; end
parameters = readtable(fullfile(here,'data','parameters.csv'));
keys = 'abcdef';
cfg.P = cell(1,numel(keys));
for i = 1:numel(keys)
    cfg.P{i} = parameters{strcmp(parameters.panel,keys(i)),3:end};
end
cfg.parameter={}; % 命令修改指定参数：{'子图字母',曲线序号,'参数名',新值}

%% ==================== 编辑区 B：曲线颜色 ====================
% 每行 [R G B] 取值 0～1；依次对应 I、II、III、IV、V、VI。
% 默认每张四条曲线，使用前四种颜色；新增曲线时继续使用第五、六种。
cfg.colors=[...
 1.000 0.408 0.165; ... % 橙红色
 0.463 0.675 0.184; ... % 草绿色
 0.000 0.447 0.741; ... % 蓝色
 0.494 0.184 0.557; ... % 紫色
 0.929 0.694 0.125; ... % 金黄色
 0.129 0.588 0.588];    % 青绿色
cfg.panelColors=cell(1,6); % 仅改某张：cfg.panelColors{5}=[...四行RGB...];

%% ==================== 编辑区 C：线型、线宽、标记 ====================
% MATLAB 线型：'-' 实线，'--' 虚线，':' 点线，'-.' 点划线。
% 这些变量直接控制绘图；每张子图仅显示曲线图例。
cfg.coexistenceStyle='-';  % 稳定共存
cfg.resistantStyle='--';   % 稳定耐药单种群
cfg.tumourFreeStyle=':';   % 肿瘤消失响应段
cfg.baselineStyle=':';     % 未治疗水平基线
cfg.lineWidth=1.9;         % 共存曲线线宽
cfg.boundaryWidth=1.55;    % 边界平衡线宽
cfg.baselineWidth=1.2;
cfg.baselineColor=[];     % []：基线与对应曲线同色；指定 RGB 可统一覆盖
cfg.showStationary=true; % 显示内部驻点的圆圈
cfg.stationaryMarker='o'; % 默认空心圆，表示内部极大/极小值
cfg.changeMarker='^';     % 默认三角形，表示平衡类型转换
cfg.stationarySize=5.7;
cfg.changeSize=5.0;
cfg.showBaselineCrossings=true; % 标注穿过 baseline 的非零交点 q_b
cfg.baselineCrossingMarker='d';  % 空心菱形，与驻点和类型转换区分
cfg.baselineCrossingSize=5.4;
cfg.showPointLabels=true; % 圆圈标注 q_c，菱形标注 q_b；文字与曲线同色
cfg.pointLabelFontSize=10;
cfg.legendLocations={'northwest','northeast','southwest','northeast','northwest','northeast'};

%% ==================== 编辑区 D：显示与自动检查 ====================
cfg.samples=1601;
cfg.tailFraction=.08;     % 端点后的边界响应长度，不裁掉共存区间
cfg.matchReboundY=false;  % 图 d/e 各自按实际数据取 y 范围，突出图 d 的变化
cfg.yLimits=cell(1,6);    % 手动范围，如 cfg.yLimits{3}=[.72 1.10];
cfg.layout=[2 3];         % [行数 列数]；改成 [3 2] 可恢复原布局
cfg.figureSize=[12.8 8.4];% 输出图纸大小，英寸；2行×3列
cfg.checkMode='skip';     % 'skip' 报告并跳过错误组；'raise' 立即报错
cfg.outDir=outputDir;

%% ==================== 下面为计算区，一般无需修改 ====================
names=fieldnames(user);
for j=1:numel(names)
 assert(isfield(cfg,names{j}),['未知设置字段：' names{j}]); cfg.(names{j})=user.(names{j});
end
keys='abcdef'; paramNames={'r','K','dS','dR','lambda','alpha','beta'};
if ~isempty(cfg.parameter)
 assert(iscell(cfg.parameter) && size(cfg.parameter,2)==4,'parameter 必须为 N×4 单元格数组。');
 for j=1:size(cfg.parameter,1)
  f=find(keys==char(cfg.parameter{j,1}),1); k=cfg.parameter{j,2};
  col=find(strcmp(paramNames,cfg.parameter{j,3}),1);
  assert(~isempty(f) && ~isempty(col),'请检查子图字母或参数名。');
  assert(k>=1 && k<=size(cfg.P{f},1) && k==floor(k),'曲线编号超出该组参数行数。');
  cfg.P{f}(k,col)=cfg.parameter{j,4};
 end
end
if ~isfolder(cfg.outDir), mkdir(cfg.outDir); end
groups=repmat({{}},1,6); checks=[]; allP=[]; panels={}; sets={}; data=[]; rejected={};
for f=1:6
 rows=cfg.P{f}; assert(size(rows,2)==7,'参数表必须有七列。');
 for j=1:size(rows,1)
  try
   c=makeCase(keys(f),j,rows(j,:),cfg); groups{f}{end+1}=c;
   if isempty(c.qc), cv=NaN; else, cv=c.qc; end
   if isempty(c.qb), bv=NaN; else, bv=c.qb; end
   checks(end+1,:)=[c.qp,c.N0,c.Ne/c.N0,c.Gamma,c.Qprod,cv,bv,c.err]; %#ok<AGROW>
   allP(end+1,:)=c.p; panels{end+1,1}=keys(f); sets{end+1,1}=c.set; %#ok<AGROW>
   n=numel(c.q); t=numel(c.qt);
   data=[data; f*ones(n,1),j*ones(n,1),ones(n,1),c.q(:),c.z.S(:),c.z.R(:),c.z.N(:), ...
       c.z.Phi(:),c.z.derivative(:),c.z.det(:),c.z.trace(:); ...
       f*ones(t,1),j*ones(t,1),(2+~c.ER(:)),c.qt(:),zeros(t,1),c.Nt(:),c.Nt(:), ...
       NaN(t,1),c.dt(:),c.detTail(:),c.traceTail(:)]; %#ok<AGROW>
   fprintf('子图 %s / %s：q+=%.10g, qc=%.10g, qb=%.10g，检查通过。\n',keys(f),c.set,c.qp,cv,bv);
  catch ex
   message=sprintf('子图 %s / 曲线 %d：%s',keys(f),j,ex.message);
   if strcmp(cfg.checkMode,'raise'), error('%s',message); end
   warning('%s；跳过该组，其余曲线继续。',message); rejected{end+1}=message; %#ok<AGROW>
  end
 end
end
assert(~isempty(checks),'所有参数组均无效，未生成图像。');
render(groups,cfg,'fig04_symmetric_treatment_path');
summary=array2table([allP checks],'VariableNames',{'r','K','dS','dR','lambda','alpha','beta', ...
 'q_plus','N0','N_plus_over_N0','Gamma0','Qproduct','q_c','q_b','DerivativeError'});
summary.Panel=panels; summary.Set=sets;
writetable(summary,fullfile(cfg.outDir,'equilibrium_summary.csv'));
writetable(array2table(data,'VariableNames',{'PanelNumber','SetNumber','EquilibriumType', ...
 'q','S_star','R_star','N_star','Phi','dN_dq','det_J','trace_J'}), ...
 fullfile(cfg.outDir,'burden_curves.csv'));
% EquilibriumType: 1=稳定共存，2=稳定耐药单种群，3=稳定肿瘤消失。
save(fullfile(cfg.outDir,'equilibrium_diagnostics.mat'),'cfg','groups','rejected');
fprintf('已绘制 %d 组有效曲线，跳过 %d 组。图窗保持打开。\n',size(checks,1),numel(rejected));
end

function c=makeCase(panel,index,p,cfg)
assert(numel(p)==7 && all(p>0),'参数必须是七个正数。');
r=p(1); K=p(2); dr=p(4); F=p(3)+p(5); al=p(6); be=p(7);
assert(F<r,'需要 F=dS+lambda<r。');
[qp,kind]=endpoints(p); assert(qp>0 && qp<1,'共存分支端点超出 (0,1)。');
q=qp*(1-cos(linspace(.001,pi-.001,cfg.samples)))/2;
z=equilibrium(q,p); z0=equilibrium(0,p); ze=equilibrium(qp,p);
assert(z0.S>0 && z0.R>0 && z0.det>0 && z0.trace<0,'未治疗点没有稳定正共存平衡。');
assert(all(z.S>0 & z.R>0 & z.D>0 & z.det>0 & z.trace<0),'完整分支的正性或稳定性检查失败。');
assert(max(abs(z.f1))<2e-11 && max(abs(z.f2))<2e-11,'平衡方程残差过大。');
[Gamma,Q0,Qp,qbf,qroots,e1,e2]=theoremValues(p,qp);
assert(abs(al*be-1)>1e-7 && abs(e1*e2)>1e-12,'参数处于定理排除的退化情形。');
assert(abs(z0.N-K)>1e-6 && abs((al*be-1)*z0.N-K*(al+be-2))>1e-8,'显式基线阈值公式退化。');
qc=zerosOnGrid(q,z.Phi,@(u) score(u,p)); qb=zerosOnGrid(q,z.N-z0.N,@(u) burden(u,p)-z0.N);
actual='不属于四类非退化情形'; switches=sum(z.Phi(1:end-1).*z.Phi(2:end)<0);
if Gamma>0 && Q0*Qp>0 && all(z.Phi>0), actual='a';
elseif Gamma>0 && Q0*Qp<0 && switches==1 && z.Phi(1)>0 && z.Phi(end)<0
 if strcmp(kind,'tumour-free'), actual='b'; elseif strcmp(kind,'resistant-only'), actual='c'; else, actual='max-fold'; end
elseif Gamma<0 && Q0*Qp<0 && switches==1 && z.Phi(1)<0 && z.Phi(end)>0
 if isempty(qb), actual='d'; else, actual='e'; end
elseif Gamma<0 && Q0*Qp>0 && all(z.Phi<0), actual='f';
end
assert(strcmp(actual,panel),sprintf('实际分类为 %s，不属于子图 %s。',actual,panel));
if any(panel=='bc')
 assert(numel(qc)==1 && numel(qb)<=1,'极大值或基线交点数量不符合定理。');
elseif panel=='d'
 assert(numel(qc)==1 && isempty(qb) && all(z.N<z0.N),'弱反弹必须在完整共存区间上低于基线。');
elseif panel=='e'
 assert(numel(qc)==1 && numel(qb)==1,'强反弹必须有一次非零基线交点。');
else
 assert(isempty(qc) && isempty(qb),'单调组不应有内部驻点或非零基线交点。');
end
retained=[];
for root=qroots(:)'
 if root>0 && root<qp
  zz=equilibrium(root,p);
  if zz.S>0 && zz.R>0 && zz.D>0 && zz.det>0 && abs(zz.Phi)<1e-7
   retained(end+1)=root; %#ok<AGROW>
  end
 end
end
assert(numel(retained)==numel(qc),'Q 的稳定可行根与内部驻点不一致。');
if ~isempty(qc), assert(abs(retained-qc)<1e-9,'驻点根不一致。'); end
if ~isempty(qb)
 assert(qc<qb && qb<qp && abs(qb-qbf)<1e-9,'显式基线交点不一致。');
 U=K*(1-F/(r*(1-qb))); Sb=(U-al*z0.N)/(1-al); Rb=(z0.N-U)/(1-al);
 theta=p(5)*(Sb+al*Rb)+r*(1-qb)*(1-al*be)*Rb^2/K; zb=equilibrium(qb,p);
 assert(min(al,1)*z0.N<U && U<max(al,1)*z0.N && Sb>0 && Rb>0 && theta>0, ...
     '交点正性或 Theta_q 稳定性检查失败。');
 assert(abs(Sb-zb.S)<1e-9 && abs(Rb-zb.R)<1e-9,'显式交点状态不一致。');
end
h=qp*1e-5; ck=linspace(.07*qp,.93*qp,100); za=equilibrium(ck,p);
z1=equilibrium(ck+h,p); z2=equilibrium(ck-h,p);
err=max(abs(za.derivative-(z1.N-z2.N)/(2*h))./(1+abs(za.derivative)));
assert(err<2e-6,'解析导数与中心差分不一致。');
if ~isempty(qc)
 z1=equilibrium(qc+h,p); z2=equilibrium(qc-h,p); prime=(z1.Phi-z2.Phi)/(2*h);
 if any(panel=='de'), assert(prime>0,'驻点不是极小值。'); else, assert(prime<0,'驻点不是极大值。'); end
end
after=equilibrium(qp+max(qp*1e-7,1e-9),p);
assert(~(after.S>0 && after.R>0 && after.D>0 && after.det>0),'q+ 没有终止稳定正分支。');
qend=min([qp+cfg.tailFraction*qp,qp+.15*(1-qp),1-1e-8]);
qtest=qp+min((qend-qp)/100,1e-7); gt=r*(1-qtest);
if gt>dr && gt*(1-al)+al*dr-F<0
 tailKind='resistant-only';
 if al>1 && dr>F, qi=1-(F-al*dr)/(r*(1-al)); qend=min(qend,qi-1e-8); end
 Nboundary=K*(1-dr/(r*(1-qp)));
elseif gt<F && gt<dr, tailKind='tumour-free'; Nboundary=0;
else, error('共存分支丧失后没有稳定边界延续。');
end
qt=linspace(qp+max((qend-qp)*1e-7,1e-10),qend,181); g=r*(1-qt);
if strcmp(tailKind,'resistant-only'), Nt=max(K*(1-dr./g),0); else, Nt=zeros(size(qt)); end
ER=Nt>0; te1=zeros(size(g)); te2=te1;
te1(ER)=g(ER)*(1-al)+al*dr-F; te2(ER)=-(g(ER)-dr);
te1(~ER)=g(~ER)-F; te2(~ER)=g(~ER)-dr;
assert(all(te1<0 & te2<0),'显示的边界响应包含不稳定平衡。');
assert(max(abs(g.*Nt.*(1-Nt/K)-dr*Nt))<1e-11,'边界平衡方程残差过大。');
dt=zeros(size(qt)); dt(ER)=-K*dr./(r*(1-qt(ER)).^2);
roman={'I','II','III','IV','V','VI','VII','VIII'};
if index<=numel(roman), setName=roman{index}; else, setName=num2str(index); end
if any(panel=='abd')
 label=sprintf('\\alpha = %.3g',al);
elseif any(panel=='ce')
 label=sprintf('\\alpha\\beta = %.3f',al*be);
else
 if al*be<1, label=[' \alpha\beta<1']; else, label=['\alpha\beta>1']; end
end
f=find('abcdef'==panel,1); colors=cfg.colors;
if ~isempty(cfg.panelColors{f}), colors=cfg.panelColors{f}; end
color=colors(mod(index-1,size(colors,1))+1,:);
c=struct('q',q,'z',z,'p',p,'qp',qp,'N0',z0.N,'Ne',ze.N,'qc',qc,'qb',qb,'qt',qt,'Nt',Nt, ...
 'ER',ER,'Nboundary',Nboundary,'label',label,'color',color,'set',setName,'Gamma',Gamma,'Qprod',Q0*Qp, ...
 'err',err,'dt',dt,'detTail',te1.*te2,'traceTail',te1+te2);
end

function v=burden(q,p)
z=equilibrium(q,p); v=z.N;
end
function v=score(q,p)
z=equilibrium(q,p); v=z.Phi;
end
function z=equilibrium(q,p)
r=p(1); K=p(2); ds=p(3); dr=p(4); la=p(5); al=p(6); be=p(7);
g=r*(1-q); F=ds+la; U=K*(1-F./g); a=g/K;
A=a*(1-al*be); B=g*(be-1)+dr+al*la-be*F; C=-la*U; D=B.^2-4*A.*C;
if abs(1-al*be)<1e-12, R=-C./B;
else
 R=zeros(size(q)); pos=B>=0; sd=sqrt(max(D,0));
 R(pos)=-2*C(pos)./(B(pos)+sd(pos)); R(~pos)=(-B(~pos)+sd(~pos))./(2*A(~pos));
end
S=U-al*R; N=S+R; j11=-g.*S/K; j12=al*j11; j21=la-a*be.*R; j22=-a.*R-la*S./R;
detJ=j11.*j22-j12.*j21; T=a*(be-1).*R.^2-la*N; H=1-(R+be*S)/K;
Phi=F*T./((1-q).*R)+r*a.*R*(al-1).*H;
z=struct('S',S,'R',R,'N',N,'D',D,'det',detJ,'trace',j11+j22,'Phi',Phi, ...
 'derivative',S.*Phi./detJ,'f1',g.*S.*(1-(S+al*R)/K)-F*S, ...
 'f2',g.*R.*(1-(R+be*S)/K)-dr*R+la*S);
end
function [qp,kind]=endpoints(p)
r=p(1); K=p(2); F=p(3)+p(5); dr=p(4); la=p(5); al=p(6); be=p(7);
q0=1-F/r; values=[]; kinds={}; b0=dr+al*la-be*F;
co=[(be-1)^2,2*(be-1)*b0+4*la*(1-al*be),b0^2-4*la*(1-al*be)*F];
if abs(1-al*be)>1e-12
 rootsG=roots(co);
 for j=1:numel(rootsG)
  if abs(imag(rootsG(j)))<1e-9
   g=real(rootsG(j)); q=1-g/r;
   if q>0 && q<q0
    R=-K*(g*(be-1)+b0)/(2*g*(1-al*be)); S=K*(1-F/g)-al*R;
    if R>1e-8 && S>1e-8, values(end+1)=q; kinds{end+1}='fold'; end %#ok<AGROW>
   end
  end
 end
end
if abs(1-al)>1e-12
 g=(F-al*dr)/(1-al); q=1-g/r;
 if g>dr && q>0 && q<q0
  z=equilibrium(q,p);
  if abs(z.S)<1e-7 && z.D>1e-10, values(end+1)=q; kinds{end+1}='resistant-only'; end %#ok<AGROW>
 end
end
if F<=dr, values(end+1)=q0; kinds{end+1}='tumour-free'; end
assert(~isempty(values)); [qp,j]=min(values); kind=kinds{j};
end
function [Gamma,Q0,Qp,qb,qroots,e1,e2]=theoremValues(p,qp)
r=p(1); K=p(2); F=p(3)+p(5); dr=p(4); la=p(5); al=p(6); be=p(7); z0=equilibrium(0,p);
e1=F*(be-1)+la*(al-1);
e2=F*(be-1)^2+dr*(al-1)*(be-1)-la*(al-1)^2;
e3=F*(be-1)+(al-1)*(dr+la);
e4=(be-1)*(dr-F*be-al*la)-2*la*(al-1);
e5=(F*be-al*la-dr)^2+4*F*la*(al*be-1);
co=[r^2*e1*e2,2*F*r*e3*e4,F*e3*e5]; Q0=polyval(co,1); Qp=polyval(co,1-qp); rr=roots(co); qroots=1-real(rr(abs(imag(rr))<1e-9));
Gamma=(1-al)*((be*F-dr-al*la)*z0.R/K+la*(1-2*F/r))-F/r*sqrt(z0.D);
n=z0.N/K; qb=1+F*e3/(r^2*(1-n)*((al*be-1)*n-al-be+2));
end
function values=zerosOnGrid(q,y,fun)
idx=find(y(1:end-1).*y(2:end)<0); values=zeros(1,numel(idx));
for j=1:numel(idx), values(j)=fzero(fun,[q(idx(j)) q(idx(j)+1)]); end
end
function render(groups,cfg,stem)
assert(numel(cfg.layout)==2 && all(cfg.layout>=1) && all(cfg.layout==floor(cfg.layout)) && prod(cfg.layout)==6, ...
 'layout 必须为两项正整数，且行数×列数=6。');
nrows=cfg.layout(1); ncols=cfg.layout(2);
fig=figure('Color','w','Visible','on','Units','pixels','Position',[30 30 100*cfg.figureSize]);
set(fig,'Name',stem,'NumberTitle','off');
panelLabels={'(a)','(b)','(c)','(d)','(e)','(f)'};
conditions={'$\Gamma_0>0,\quad\mathcal{Q}(0)\mathcal{Q}(q_+)>0$', ...
 '$\Gamma_0>0,\quad\mathcal{Q}(0)\mathcal{Q}(q_+)<0$', ...
 '$\Gamma_0>0,\quad\mathcal{Q}(0)\mathcal{Q}(q_+)<0$', ...
 '$\Gamma_0<0,\quad\mathcal{Q}(0)\mathcal{Q}(q_+)<0$', ...
 '$\Gamma_0<0,\quad\mathcal{Q}(0)\mathcal{Q}(q_+)<0$', ...
 '$\Gamma_0<0,\quad\mathcal{Q}(0)\mathcal{Q}(q_+)>0$'};
rebound=[];
for f=[4 5]
 for j=1:numel(groups{f})
  c=groups{f}{j}; rebound=[rebound c.N0 c.z.N c.Ne c.Nt c.Nboundary]; %#ok<AGROW>
 end
end
% 图例位于子图内；取消底部符号说明后，将空间留给绘图区。
leftMargin=.065; rightEdge=.975; topEdge=.915; bottomMargin=.10;
gapX=.075; gapY=.16;
aw=(rightEdge-leftMargin-(ncols-1)*gapX)/ncols;
ah=(topEdge-bottomMargin-(nrows-1)*gapY)/nrows;
for f=1:6
 col=mod(f-1,ncols); row=floor((f-1)/ncols);
 left=leftMargin+col*(aw+gapX); bottom=topEdge-ah-row*(ah+gapY);
 ax=axes(fig,'Position',[left,bottom,aw,ah]); hold(ax,'on');
 set(ax,'FontName','Times New Roman','FontSize',10.5,'Box','off','LineWidth',.8);
 set(ax,'Color',[.99 .995 1]); % 子图内部：很淡的蓝色背景
 grid(ax,'on');
 set(ax,'GridColor',[.6 .65 .7],'GridAlpha',0.15);
 tt=title(ax,panelLabels{f},'FontSize',11,'FontWeight','normal','Interpreter','tex');
 tt.Units='normalized'; tt.Position=[.5 1.055 0]; tt.HorizontalAlignment='center';
 conditionString=conditions{f};
 if any(f==[1 2 4]) && ~isempty(groups{f})
  betaValues=cellfun(@(c) c.p(7),groups{f});
  assert(max(abs(betaValues-betaValues(1)))<=1e-12*max(1,abs(betaValues(1))), ...
   '图 a/b/d 的 beta 必须相同，才能在分类条件旁统一标注。');
  conditionString=[conditionString(1:end-1) sprintf(',\\quad\\beta=%.6g$',betaValues(1))];
 end
 condition=text(ax,.035,.97,conditionString,'Units','normalized','Interpreter','latex', ...
  'FontSize',10.7,'Color',[.20 .20 .20],'VerticalAlignment','top','Tag','Classification');
 % 各曲线的未治疗值 N0 不同，分别绘制实际基线。
 for j=1:numel(groups{f})
  c=groups{f}{j};
  baselineColor=c.color; if ~isempty(cfg.baselineColor), baselineColor=cfg.baselineColor; end
  yline(ax,c.N0,cfg.baselineStyle,'Color',baselineColor, ...
   'LineWidth',cfg.baselineWidth,'HandleVisibility','off');
 end
 handles=gobjects(0); values=[]; xs=[];
 points=struct('q',{},'N',{},'label',{},'color',{});
 for j=1:numel(groups{f})
  c=groups{f}{j}; color=c.color; x=[0 c.q c.qp]; y=[c.N0 c.z.N c.Ne];
  handles(end+1)=plot(ax,x,y,'LineStyle',cfg.coexistenceStyle,'Color',color,'LineWidth',cfg.lineWidth,'DisplayName',c.label); %#ok<AGROW>
  xe=c.qp; ye=c.Ne;
  plot(ax,xe,ye,'LineStyle','none','Marker',cfg.changeMarker,'Color',color,'MarkerFaceColor',color,'MarkerSize',cfg.changeSize);
  if cfg.showStationary && ~isempty(c.qc)
   zc=equilibrium(c.qc,c.p); plot(ax,c.qc,zc.N,'LineStyle','none','Marker',cfg.stationaryMarker, ...
    'MarkerEdgeColor',color,'MarkerFaceColor','w','MarkerSize',cfg.stationarySize,'LineWidth',1.25);
   points(end+1)=struct('q',c.qc,'N',zc.N,'label','$q_c$','color',color); %#ok<AGROW>
  end
  % 非零基线交点为 (q_b,N0)，与该曲线的实际未治疗基线对应。
  if cfg.showBaselineCrossings && ~isempty(c.qb)
   plot(ax,c.qb,c.N0,'LineStyle','none','Marker',cfg.baselineCrossingMarker, ...
    'MarkerEdgeColor',color,'MarkerFaceColor','w','MarkerSize',cfg.baselineCrossingSize,'LineWidth',1.25);
   points(end+1)=struct('q',c.qb,'N',c.N0,'label','$q_b$','color',color); %#ok<AGROW>
  end
  xt=c.qt; yt=c.Nt;
  masks={c.ER,~c.ER}; styles={cfg.resistantStyle,cfg.tumourFreeStyle};
  for jtail=1:2
   mask=masks{jtail}; if any(mask), plot(ax,xt(mask),yt(mask),'LineStyle',styles{jtail},'Color',color,'LineWidth',cfg.boundaryWidth); end
  end
  if abs(c.Nboundary-ye)>1e-5*max(abs(c.N0),eps)
   plot(ax,xe,c.Nboundary,'LineStyle','none','Marker',cfg.changeMarker,'Color',color,'MarkerFaceColor',color,'MarkerSize',cfg.changeSize);
  end
  if any(c.ER) && any(~c.ER)
   qe=1-c.p(4)/c.p(1); plot(ax,qe,0,'LineStyle','none','Marker',cfg.changeMarker, ...
    'Color',color,'MarkerFaceColor',color,'MarkerSize',cfg.changeSize);
  end
  values=[values y yt c.Nboundary]; xs=[xs x xt]; %#ok<AGROW>
 end
 if cfg.matchReboundY && any(f==[4 5]), limits=plotBounds(rebound); else, limits=plotBounds(values); end
 if ~isempty(cfg.yLimits{f}), limits=cfg.yLimits{f}; end
 ylim(ax,limits);
 if isempty(xs), hi=1; else, hi=max(xs); end
 xlim(ax,[-.015*hi 1.045*hi]); xlabel(ax,'$q$','Interpreter','latex','FontSize',12);
 xl=ax.XLabel; xl.Units='normalized'; xl.Position=[.5 -.13 0];
 if col==0, ylabel(ax,'$N^*(q)$','Interpreter','latex','FontSize',13); end
 lg=[];
 if ~isempty(handles)
  lg=legend(ax,handles,'NumColumns',2,'Box','off','Interpreter','tex','FontSize',9.5, ...
   'Location',cfg.legendLocations{f},'AutoUpdate','off');
  lg.ItemTokenSize=[17 10];
  if f==1, lg.NumColumns=1; end % 图 a 左上方空白处纵向排放，避免遮住递增曲线
  drawnow;
  % 图例保持在轴内，并为顶部分类条件留出间距。
  lg.Units='normalized'; pos=lg.Position;
  pos(2)=max(bottom+.025*ah,min(pos(2),bottom+.90*ah-pos(4)));
  lg.Position=pos;
 else, text(ax,.5,.5,'No admissible parameter sets','Units','normalized','HorizontalAlignment','center');
 end
 if cfg.showPointLabels && ~isempty(points), labelPoints(ax,points,cfg,lg,condition); end
end
drawnow; set(fig,'PaperUnits','inches','PaperPosition',[0 0 cfg.figureSize],'PaperSize',cfg.figureSize);
print(fig,fullfile(cfg.outDir,[stem '.pdf']),'-dpdf','-painters');
end
function labelPoints(ax,points,cfg,lg,condition)
% 使用实际数据坐标标注；自动选择近邻空位，尽量避开曲线、标记和图例。
xl=xlim(ax); yl=ylim(ax); sx=diff(xl); sy=diff(yl);
reserved=condition.Extent;
if ~isempty(lg)
 ap=ax.Position; lp=lg.Position;
 reserved(end+1,:)=[(lp(1)-ap(1))/ap(3),(lp(2)-ap(2))/ap(4),lp(3)/ap(3),lp(4)/ap(4)];
end
centers=[([points.q]'-xl(1))/sx,([points.N]'-yl(1))/sy];
markerBoxes=[centers-[.013 .018],repmat([.026 .036],numel(points),1)];
curvePoints=[]; lines=findall(ax,'Type','line');
for k=1:numel(lines)
 xx=lines(k).XData; yy=lines(k).YData;
 if numel(xx)<2, continue; end
 ids=unique(round(linspace(1,numel(xx),min(120,numel(xx)))));
 xx=xx(ids); yy=yy(ids);
 curvePoints=[curvePoints; (xx(:)-xl(1))/sx,(yy(:)-yl(1))/sy]; %#ok<AGROW>
end
baselines=findall(ax,'Type','constantline');
for k=1:numel(baselines)
 curvePoints=[curvePoints; linspace(0,1,120)',repmat((baselines(k).Value-yl(1))/sy,120,1)]; %#ok<AGROW>
end
for j=1:numel(points)
 p=points(j);
 h=text(ax,p.q,p.N,p.label,'Interpreter','latex','Color',p.color, ...
  'FontSize',cfg.pointLabelFontSize,'HorizontalAlignment','left','VerticalAlignment','bottom','Tag','CriticalPointLabel');
 e=h.Extent; w=e(3)/sx; ht=e(4)/sy;
 % 优先右下方，再尝试其他方向；邻近驻点或交点可错开放置。
 offsets=[.016 -.024-ht; .016 .024; -.016-w -.024-ht; -.016-w .024; ...
  .030 -.045-ht; .030 .045; -.030-w -.045-ht; -.030-w .045; ...
  -.5*w -.065-ht; -.5*w .065];
 bestScore=Inf; bestBox=[];
 for k=1:size(offsets,1)
  box=[centers(j,:)+offsets(k,:),w,ht];
  if box(1)<.008 || box(2)<.008 || box(1)+w>.992 || box(2)+ht>.89, continue; end
  obstacles=[reserved;markerBoxes];
  overlap=max(0,min(box(1)+w,obstacles(:,1)+obstacles(:,3))-max(box(1),obstacles(:,1))) .* ...
   max(0,min(box(2)+ht,obstacles(:,2)+obstacles(:,4))-max(box(2),obstacles(:,2)));
  onCurve=curvePoints(:,1)>box(1) & curvePoints(:,1)<box(1)+w & ...
   curvePoints(:,2)>box(2) & curvePoints(:,2)<box(2)+ht;
  score=1000*sum(overlap>0)+sum(onCurve)+.03*k;
  if score<bestScore, bestScore=score; bestBox=box; end
 end
 if isempty(bestBox)
  bestBox=[max(.008,min(.992-w,centers(j,1)+.016)),max(.008,min(.89-ht,centers(j,2)-ht-.024)),w,ht];
 end
 h.Position=[xl(1)+bestBox(1)*sx,yl(1)+bestBox(2)*sy,0];
 reserved(end+1,:)=bestBox+[-.004 -.004 .008 .008]; %#ok<AGROW>
end
end
function limits=plotBounds(values)
if isempty(values), limits=[0 1]; return; end
lo=min(values); hi=max(values); span=max(hi-lo,.05);
limits=[max(-.07,lo-.10*span),hi+.30*span];
end
