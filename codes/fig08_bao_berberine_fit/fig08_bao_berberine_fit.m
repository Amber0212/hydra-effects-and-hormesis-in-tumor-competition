function result = fig08_bao_berberine_fit(outputDir, mode, overrides)
% Figure 8. Stable-coexistence fit to the Bao berberine response.
% With no output directory, the files are written to generated/ beside this script.
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(outputDir)
    outputDir = fullfile(here,'generated');
end
if ~isfolder(outputDir), mkdir(outputDir); end

if nargin < 2 || isempty(mode), mode = 'reproduce'; end
if nargin < 3, overrides = struct(); end
mode = validatestring(mode, {'reproduce','refit','plotrefit','check','smoke'});
%% ===== 1. 最常调整的选项：约束、参数、搜索次数 =====
cfg.minFraction = 0.05;             % S/(S+R)、R/(S+R) 的最低要求
cfg.fractionSafety = 1e-4;          % 搜索时的数值安全余量
cfg.minInitialSensitiveFraction = 0;% 未处理 S 占比；0 表示不另加先验
cfg.minH = 1e-7;                   % H=1-R-beta*S，保证 R 分量直接受抑制
cfg.invasionMargin = 1e-6;
cfg.alphaBounds = [0.01 2.5];
cfg.betaBounds = [0.2 10];
cfg.rateBounds = [0.001 0.9];
cfg.treatmentBounds = [0.01 0.98];
cfg.D50Bounds = [0.2 300];          % 单位跟随对应数据集
cfg.hBounds = [0.3 5];
cfg.productCap = 0.998999;          % 限制 alpha*beta<1，排除多稳态切支
cfg.seeds = [23 76 517 2025];
cfg.populationMultiplier = 18;
cfg.maxGenerations = 1800;
cfg.localMaxIterations = 700;
cfg.constraintGridSize = 129;
cfg.auditGridSize = 12001;
cfg.includeSavedWarmStart = true;   % 新搜索保留一个已知可行的初始候选

% 本组已完成的参数；绘图设置在下一节。
parameterTable = readtable(fullfile(here,'data','parameters.csv'));
assert(all(parameterTable.value(1:2)==1),'The empirical fit assumes r=K=1.');
cfg.parameters = parameterTable.value(3:end)';

%% ===== 2. 绘图选项：沿用原来的颜色、线型和横轴 =====
cfg.figurePosition = [80 80 1120 650];
cfg.fontName = 'Times New Roman';
cfg.fontSize = 12;
cfg.legendFontSize = 10;
cfg.totalColor = [213 94 0]/255;     % 原图橙色总响应
cfg.dataColor = [0 114 178]/255;     % 原图蓝色实验点
cfg.SColor = [179 143 0]/255;        % 原图金色 S 虚线
cfg.RColor = [170 68 153]/255;       % 原图紫色 R 点线
cfg.baselineColor = [0.45 0.45 0.45];
cfg.peakColor = [21 130 77]/255;
cfg.totalLineWidth = 2.5;
cfg.SLineWidth = 1.4;
cfg.RLineWidth = 1.8;
cfg.dataMarkerArea = 32;
cfg.showComponents = true;
cfg.showMetrics = true;
cfg.legendLocation = 'northeast';
cfg.yLimits = [0 165];
cfg.metricsPosition = [0.985 0.97];
cfg.metricsHorizontalAlignment = 'right';
cfg.peakTextOffset = [-0.04 10];
cfg.peakLabelStyle = 'dose_and_response';
cfg.peakTextHorizontalAlignment = 'center';
cfg.baselineTextOffset = [0.035 7];
cfg.baselineTextHorizontalAlignment = 'left';
cfg.showPeakGuide = false;
cfg.showBaselineReturnText = true;
cfg.fitLabel = 'Fitting Tumor burden N^*';
cfg.xLabel = 'Berberine concentration D (\mu g/ml)';
cfg.yLabel = 'Normalized Response (% of untreated control)';
cfg.titleText = 'Bao et al. (2015), Fig. 1C: MDA-MB-468, 72 h';
cfg.figureStem = 'fig08_bao_berberine_fit';
cfg.figureVisible = 'on';
if ~usejava('desktop'), cfg.figureVisible = 'off'; end
cfg.exportFigures = true;
cfg.exportPNG = false;
cfg.exportPDF = true;
cfg.exportFIG = false;              % 可在 MATLAB 中用 openfig 继续编辑
cfg.PNGResolution = 300;
cfg.closeAfterExport = true;
cfg.exportDoseMaps = false;        % 若还需更新 q(D)、L(D)、ell(D)，改为 true
cfg.outputDir = outputDir;

% 例如：fit_Bao_coexistence('refit',struct('minFraction',0.01))
fields = fieldnames(overrides);
for k=1:numel(fields)
    assert(isfield(cfg,fields{k}), '未知配置项：%s',fields{k});
    cfg.(fields{k}) = overrides.(fields{k});
end
assert(cfg.minFraction>0 && cfg.minFraction<0.5);
assert(cfg.alphaBounds(2)*cfg.betaBounds(1)<cfg.productCap, ...
 '扩大 alpha 上界时，也需相应降低 beta 下界，满足其乘积小于 productCap。');
if strcmp(mode,'check'), cfg.exportFigures=false; end
if strcmp(mode,'smoke')
    cfg.seeds=23; cfg.maxGenerations=5; cfg.localMaxIterations=6;
    cfg.exportFigures=false;
end
if ~exist(cfg.outputDir,'dir'), mkdir(cfg.outputDir); end

ds=make_dataset(cfg); p=cfg.parameters; history=struct([]);
if strcmp(mode,'plotrefit')
    path=fullfile(cfg.outputDir,'fitted_parameters.json');
    assert(exist(path,'file')==2,'尚无本组重新拟合结果，请先运行 refit：%s',path);
    p=parameter_vector(jsondecode(fileread(path)));
end
if any(strcmp(mode,{'refit','smoke'}))
    [p,history]=refit_dataset(ds,p,cfg);
end
rec=audit_fit(ds,p,cfg);
rec.mode=mode;rec.parameters=parameter_struct(p);rec.search_history=history;
writejson(fullfile(cfg.outputDir,'fit_diagnostics.json'),rec);
writejson(fullfile(cfg.outputDir,'fitted_parameters.json'),parameter_struct(p));
write_tables(ds,p,rec,cfg);
if cfg.exportFigures
    plot_fit(ds,p,rec,cfg);
    if cfg.exportDoseMaps,plot_dose_map(ds,p,rec,cfg);end
end
result=rec;
summary=table({ds.id},rec.nNonzero,rec.RMSE,rec.R2,rec.peakDose,rec.peakPercent,...
    rec.minS,rec.minR,rec.minSFraction,rec.minRFraction,...
    rec.maxRealEigenvalue,rec.maxEquationResidual,'VariableNames',...
    {'dataset','n_nonzero','RMSE_pp','R2','peak_dose','peak_percent','min_S','min_R',...
      'min_S_fraction','min_R_fraction','max_real_eigenvalue','max_equation_residual'});
writetable(summary,fullfile(cfg.outputDir,'fit_summary.csv'));
writejson(fullfile(cfg.outputDir,'run_configuration.json'),cfg);
fprintf('%s: RMSE=%.9f pp, R2=%.9f, peak=%.9g %s / %.6f%%\n',...
    ds.id,rec.RMSE,rec.R2,rec.peakDose,ds.unit,rec.peakPercent);
fprintf('全区间最小 S/N=%.6f%%, R/N=%.6f%%; max Re(eig J)=%.6g\n',...
    100*rec.minSFraction,100*rec.minRFraction,rec.maxRealEigenvalue);
fprintf('结果已保存到：%s\n',cfg.outputDir);
end

function ds=make_dataset(cfg)
% 数字化标记读数；不通过插值增加实验点。
ds.id='Bao';
observations = readmatrix(fullfile(fileparts(mfilename('fullpath')),'data','observations.csv'));
ds.D = observations(:,1);
ds.raw = observations(:,2);
ds.Y=100-ds.raw;
ds.unit='uM'; ds.shift=.08;
ds.source='Bao et al. (2015), Fig. 1C; MDA-MB-468, BER, 72-h WST-1';
ds.doi='10.1371/journal.pone.0139298';
ds.parameters=cfg.parameters;
assert(ds.D(1)==0 && ds.Y(1)==100 && all(diff(ds.D)>0));
ds.Dmax=ds.D(end);
end

function [S,R,H]=state_q(q,p)
% 可同时计算 M 个参数向量与 N 个 q；p 是 Mx9，q 可为 1xN 或 MxN。
if isvector(p), p=p(:)'; end
a=p(:,1); b=p(:,2); c=p(:,3)+p(:,5); dr=p(:,4); lam=p(:,5);
x=1-p(:,6).*q; y=1-p(:,7).*q;
U=1-c./x;
A=y.*(a.*b-1); B=y.*(1-b.*U)-dr-a.*lam; C=lam.*U;
discriminant=B.^2-4*A.*C;
root=sqrt(max(discriminant,0));
R=zeros(size(B)); pos=B>=0;
R(pos)=(-B(pos)-root(pos))./(2*A(pos));
R(~pos)=2*C(~pos)./(-B(~pos)+root(~pos));
S=U-a.*R; H=1-R-b.*S;
% 这里不置零、不切到边界支。不可行参数由目标函数/核验明确排除。
end


function q=hill_q(D,p)
q=zeros(size(D)); pos=D>0;
q(pos)=1./(1+exp(-p(9)*(log(D(pos))-log(p(8)))));
end


function [Y,S,R,q]=response(D,p)
q=hill_q(D(:)',p); [S,R]=state_q(q,p);
[s0,r0]=state_q(0,p); Y=100*(S+R)/(s0+r0);
Y=Y(:); S=S(:); R=R(:); q=q(:);
end


function [P,cap]=decode_z(Z,ds,cfg)
if isvector(Z),Z=Z(:)';end
a=Z(:,1); bmax=min(cfg.betaBounds(2),cfg.productCap./a);
b=cfg.betaBounds(1)+(bmax-cfg.betaBounds(1)).*Z(:,2);
drlo=max(cfg.rateBounds(1),1-1./a+1e-4);
dr=drlo+(cfg.rateBounds(2)-drlo).*Z(:,5);
lm=Z(:,6); em=cfg.treatmentBounds(1)+(lm-cfg.treatmentBounds(1)).*Z(:,7);
d50=exp(Z(:,8)); h=Z(:,9);
qmax=1./(1+exp(-h.*(log(ds.Dmax)-log(d50))));
rbmax=max(1-dr./(1-em.*qmax),0);
cap=min([repmat(.999,size(a)),1-a.*(1-dr),...
    (1-lm.*qmax).*(1-a.*rbmax)],[],2)-cfg.invasionMargin;
cmin=2*cfg.rateBounds(1);
c=cmin+max(cap-cmin,1e-12).*Z(:,3);
lo=max(cfg.rateBounds(1),c-cfg.rateBounds(2));
hi=min(cfg.rateBounds(2),c-cfg.rateBounds(1));
lam=lo+(hi-lo).*Z(:,4);
P=[a b c-lam dr lam lm em d50 h];
end


function z=encode_p(p,ds,cfg)
a=p(1); drlo=max(cfg.rateBounds(1),1-1/a+1e-4);
bmax=min(cfg.betaBounds(2),cfg.productCap/a);
qmax=hill_q(ds.Dmax,p); rb=max(1-p(4)/(1-p(7)*qmax),0);
cap=min([.999,1-a*(1-p(4)),(1-p(6)*qmax)*(1-a*rb)])-cfg.invasionMargin;
c=p(3)+p(5); lo=max(cfg.rateBounds(1),c-cfg.rateBounds(2));
hi=min(cfg.rateBounds(2),c-cfg.rateBounds(1));
z=[a,(p(2)-cfg.betaBounds(1))/(bmax-cfg.betaBounds(1)),...
 (c-2*cfg.rateBounds(1))/(cap-2*cfg.rateBounds(1)),...
 (p(5)-lo)/max(hi-lo,eps),(p(4)-drlo)/(cfg.rateBounds(2)-drlo),p(6),...
 (p(7)-cfg.treatmentBounds(1))/max(p(6)-cfg.treatmentBounds(1),eps),log(p(8)),p(9)];
end


function bounds=z_bounds(cfg)
bounds=[cfg.alphaBounds;0 1;0 1;0 1;0 1;cfg.treatmentBounds;0 1;...
    log(cfg.D50Bounds);cfg.hBounds];
end


function [pred,sf,rf,H,cap]=evaluate_z(Z,ds,cfg,nGrid)
if nargin<4,nGrid=cfg.constraintGridSize;end
[P,cap]=decode_z(Z,ds,cfg);
qd=1./(1+exp(-P(:,9).*(log(max(ds.D',realmin))-log(P(:,8)))));
qd(:,1)=0; q=[qd,qd(:,end).*linspace(0,1,nGrid)];
[S,R,H]=state_q(q,P); N=S+R;
pred=100*N(:,1:numel(ds.D))./max(N(:,1),1e-12);
sf=S./max(N,1e-12); rf=R./max(N,1e-12);
end


function score=objective_z(Z,ds,cfg)
[pred,sf,rf,H,cap]=evaluate_z(Z,ds,cfg);
e=pred(:,2:end)-ds.Y(2:end)';
floor=cfg.minFraction+cfg.fractionSafety;
penalty=sum(min(sf-floor,0).^2,2)+sum(min(rf-floor,0).^2,2)+...
 sum(min(H-cfg.minH,0).^2,2)+min(cap-2*cfg.rateBounds(1),0).^2+...
 min(sf(:,1)-cfg.minInitialSensitiveFraction,0).^2;
score=sum(e.^2,2)+1e8*penalty;
score(~isfinite(score))=1e30;
end


function score=sse_z(z,ds,cfg)
pred=evaluate_z(z,ds,cfg); e=pred(2:end)-ds.Y(2:end)'; score=sum(e.^2);
end


function [c,ceq]=constraint_z(z,ds,cfg)
[~,sf,rf,H,cap]=evaluate_z(z,ds,cfg);
floor=cfg.minFraction+cfg.fractionSafety;
c=[floor-sf(:);floor-rf(:);cfg.minH-H(:);...
 2*cfg.rateBounds(1)-cap;cfg.minInitialSensitiveFraction-sf(1)]; ceq=[];
end


function okay=valid_candidate(p,ds,cfg)
qmax=hill_q(ds.Dmax,p); q=linspace(0,qmax,3001);
[s,r,H]=state_q(q,p); fractions=[s./(s+r),r./(s+r)];
rb=max(1-p(4)./(1-p(7)*[0 qmax]),0);
eta=(1-p(6)*[0 qmax]).*(1-p(1)*rb)-p(3)-p(5);
okay=all(isfinite([s r H])) && all(s>0) && all(r>0) &&...
 min(fractions)>=cfg.minFraction-1e-8 && min(H)>=cfg.minH &&...
 min(eta)>0 && p(1)*p(2)<1 && p(7)<=p(6) &&...
 s(1)/(s(1)+r(1))>=cfg.minInitialSensitiveFraction-1e-8;
end


function [p,history]=refit_dataset(ds,p,cfg)
bounds=z_bounds(cfg); history=struct([]); bestSSE=Inf;
if valid_candidate(p,ds,cfg)
    pred=response(ds.D,p); bestSSE=sum((pred(2:end)-ds.Y(2:end)).^2);
end
haveFmincon=license('test','Optimization_Toolbox') && exist('fmincon','file')==2;
for k=1:numel(cfg.seeds)
    rng(cfg.seeds(k),'twister'); initial=[];
    if cfg.includeSavedWarmStart && isfinite(bestSSE),initial=encode_p(p,ds,cfg);end
    [z,deScore,generations]=de_search(@(v)objective_z(v,ds,cfg),bounds,cfg,initial);
    candidates=z; localFlag=NaN; localMessage='';
    if haveFmincon
        opt=optimoptions('fmincon','Algorithm','sqp','Display','off',...
          'MaxIterations',cfg.localMaxIterations,'MaxFunctionEvaluations',20000,...
          'ConstraintTolerance',1e-10,'OptimalityTolerance',1e-9,'StepTolerance',1e-12);
        [zl,~,localFlag,info]=fmincon(@(v)sse_z(v,ds,cfg),z,[],[],[],[],...
            bounds(:,1)',bounds(:,2)',@(v)constraint_z(v,ds,cfg),opt);
        candidates=[candidates;zl]; localMessage=info.message;
    else
        lo=bounds(:,1)'; hi=bounds(:,2)'; u=(z-lo)./(hi-lo);
        t=log(max(1e-9,u)./max(1e-9,1-u));
        opt=optimset('Display','off','MaxIter',cfg.localMaxIterations,...
            'MaxFunEvals',15000,'TolX',1e-10,'TolFun',1e-9);
        [tl,~,localFlag,info]=fminsearch(@(t)objective_z(lo+(hi-lo)./(1+exp(-t)),ds,cfg),t,opt);
        candidates=[candidates;lo+(hi-lo)./(1+exp(-tl))]; localMessage=info.message;
    end
    for j=1:size(candidates,1)
        pp=decode_z(candidates(j,:),ds,cfg);
        if valid_candidate(pp,ds,cfg)
            yy=response(ds.D,pp); sse=sum((yy(2:end)-ds.Y(2:end)).^2);
            if sse<bestSSE,bestSSE=sse;p=pp;end
        end
    end
    entry=struct('seed',cfg.seeds(k),'DE_generations',generations,...
      'DE_penalized_score',deScore,'local_exitflag',localFlag,...
      'local_message',localMessage,'best_feasible_SSE',bestSSE,...
      'best_feasible_parameters',parameter_struct(p));
    if isempty(history),history=entry;else,history(end+1)=entry;end %#ok<AGROW>
    fprintf('%s seed %d: best feasible SSE=%.9g\n',ds.id,cfg.seeds(k),bestSSE);
end
assert(isfinite(bestSSE),'未找到满足当前共存约束的参数；请增加搜索次数或调整参数范围。');
end


function [best,bestScore,gen]=de_search(fun,bounds,cfg,initial)
% 向量化 DE/rand/1/bin；基础 MATLAB 可运行。
n=size(bounds,1); np=cfg.populationMultiplier*n;
lo=bounds(:,1)'; hi=bounds(:,2)'; pop=lo+rand(np,n).*(hi-lo);
if ~isempty(initial)
    pop(1,:)=min(hi,max(lo,initial));
    nWarm=min(12,np); pop(2:nWarm,:)=min(hi,max(lo,...
        initial+.025*randn(nWarm-1,n).*(hi-lo)));
end
scores=fun(pop); self=(1:np)'; F=.8; CR=.9;
for gen=1:cfg.maxGenerations
    r1=randi(np,np,1);bad=r1==self;
    while any(bad),r1(bad)=randi(np,nnz(bad),1);bad=r1==self;end
    r2=randi(np,np,1);bad=r2==self|r2==r1;
    while any(bad),r2(bad)=randi(np,nnz(bad),1);bad=r2==self|r2==r1;end
    r3=randi(np,np,1);bad=r3==self|r3==r1|r3==r2;
    while any(bad),r3(bad)=randi(np,nnz(bad),1);bad=r3==self|r3==r1|r3==r2;end
    mutant=min(hi,max(lo,pop(r1,:)+F*(pop(r2,:)-pop(r3,:))));
    cross=rand(np,n)<CR;cross(sub2ind([np n],self,randi(n,np,1)))=true;
    trial=pop;trial(cross)=mutant(cross); ts=fun(trial); accept=ts<=scores;
    pop(accept,:)=trial(accept,:);scores(accept)=ts(accept);
    if gen>200 && std(scores)<1e-9+1e-9*abs(mean(scores)),break;end
end
[bestScore,i]=min(scores);best=pop(i,:);
end


function rec=audit_fit(ds,p,cfg)
qmax=hill_q(ds.Dmax,p);
q=unique([linspace(0,qmax,cfg.auditGridSize),hill_q(ds.D',p)]);
[s,r,H]=state_q(q,p); n0=s(1)+r(1); yy=100*(s+r)/n0;
x=1-p(6)*q; y=1-p(7)*q;
f1=x.*s.*(1-s-p(1)*r)-(p(3)+p(5))*s;
f2=y.*r.*(1-r-p(2)*s)-p(4)*r+p(5)*s;
j11=x.*(1-2*s-p(1)*r)-p(3)-p(5);j12=-p(1)*x.*s;
j21=p(5)-p(2)*y.*r;j22=y.*(1-2*r-p(2)*s)-p(4);
tr=j11+j22;detJ=j11.*j22-j12.*j21;
eigmax=(tr+sqrt(max(tr.^2-4*detJ,0)))/2;
rb=max(1-p(4)./(1-p(7)*[0 qmax]),0);
eta=(1-p(6)*[0 qmax]).*(1-p(1)*rb)-p(3)-p(5);
[sfMin,sfQ]=refine_minimum(@(z)component_fraction(z,p,1),q,s./(s+r));
[rfMin,rfQ]=refine_minimum(@(z)component_fraction(z,p,2),q,r./(s+r));
[negativePeak,qPeak]=refine_minimum(@(z)-total_at_q(z,p),q,-yy);
qReturns=[];v=yy-100;
for k=find(v(2:end-1).*v(3:end)<0)+1
    qReturns(end+1)=fzero(@(z)total_at_q(z,p)-100,q(k:k+1)); %#ok<AGROW>
end
pred=response(ds.D,p);e=pred(2:end)-ds.Y(2:end);
% 独立 roots 求根核验，避免只用同一条闭式公式自我验证。
maxIndependentDifference=0;
for z=unique([linspace(0,qmax,257),hill_q(ds.D',p)])
    xx=1-p(6)*z;zz=1-p(7)*z;U=1-(p(3)+p(5))/xx;
    rootsR=roots([zz*(p(1)*p(2)-1),zz*(1-p(2)*U)-p(4)-p(1)*p(5),p(5)*U]);
    good=abs(imag(rootsR))<1e-10 & real(rootsR)>0 & U-p(1)*real(rootsR)>0;
    assert(nnz(good)==1,'独立求根未找到唯一正共存平衡。');
    ri=real(rootsR(good));si=U-p(1)*ri;[sc,rc]=state_q(z,p);
    maxIndependentDifference=max(maxIndependentDifference,max(abs([si-sc,ri-rc])));
end
rec=struct('dataset',ds.id,'source',ds.source,'doi',ds.doi,'r',1,'K',1,...
 'doseRange',[0 ds.Dmax],'doseUnit',ds.unit,'nNonzero',numel(e),...
 'SSE',sum(e.^2),'RMSE',sqrt(mean(e.^2)),...
 'R2',1-sum(e.^2)/sum((ds.Y(2:end)-mean(ds.Y(2:end))).^2),...
 'peakDose',dose_from_q(qPeak,p),'peakPercent',-negativePeak,...
 'peakType','smooth positive-coexistence equilibrium',...
 'baselineReturnDoses',dose_from_q(qReturns,p),...
 'minS',min(s),'minR',min(r),'minSFraction',sfMin,'minRFraction',rfMin,...
 'minSFractionDose',dose_from_q(sfQ,p),'minRFractionDose',dose_from_q(rfQ,p),...
 'initialSFraction',s(1)/n0,'untreatedTotal',n0,'S_at_maxDose',s(end),...
 'R_at_maxDose',r(end),'minH',min(H),'maxRealEigenvalue',max(eigmax),...
 'maxEquationResidual',max(abs([f1 f2])),'maxIndependentRootDifference',maxIndependentDifference,...
 'S_invasionRateEndpoints',eta,'allObservedPredictions',pred,...
 'requestedMinimumFraction',cfg.minFraction);
assert(p(1)*p(2)<1 && p(7)<=p(6) && all(eta>0),...
 '不满足整个剂量区间的正共存可行条件。');
assert(all(s>0) && all(r>0) && sfMin>=cfg.minFraction-1e-8 && rfMin>=cfg.minFraction-1e-8,...
 '组分占比低于当前要求；请使用 refit 重新搜索。');
assert(rec.initialSFraction>=cfg.minInitialSensitiveFraction-1e-8);
assert(rec.maxEquationResidual<1e-9 && rec.maxRealEigenvalue<0 && rec.minH>0);
assert(maxIndependentDifference<1e-9);
% 连续区间保证：eta(q) 在 R-only 正分支上为凹函数；若该边界变为0，
% 后一段 eta=1-Lmax*q-dS-lambda 单调下降。因此两端 eta>0 足以保证
% alpha*beta<1 子域内全程存在唯一正共存平衡，且 trace<0、det>0。
end


function z=component_fraction(q,p,which)
[s,r]=state_q(q,p);if which==1,z=s/(s+r);else,z=r/(s+r);end
end

function z=total_at_q(q,p)
[s,r]=state_q(q,p);[s0,r0]=state_q(0,p);z=100*(s+r)/(s0+r0);
end

function D=dose_from_q(q,p)
D=p(8)*(q./(1-q)).^(1/p(9));
end

function [value,location]=refine_minimum(fun,q,y)
candidateQ=[q(1) q(end)];candidateY=[y(1) y(end)];
idx=find(y(2:end-1)<y(1:end-2) & y(2:end-1)<y(3:end))+1;
for k=idx
    [qq,vv]=fminbnd(fun,q(k-1),q(k+1),optimset('TolX',1e-13,'Display','off'));
    candidateQ(end+1)=qq;candidateY(end+1)=vv; %#ok<AGROW>
end
[value,k]=min(candidateY);location=candidateQ(k);
end


function write_tables(ds,p,rec,cfg)
[pred,S,R,q]=response(ds.D,p);
T=table(ds.D,ds.raw,ds.Y,pred,pred-ds.Y,S,R,S./(S+R),R./(S+R),q,p(6)*q,p(7)*q,...
 'VariableNames',{'dose','digitized_raw','observed_percent','fitted_percent',...
 'residual_pp','S_star','R_star','S_fraction','R_fraction','q','L','ell'});
writetable(T,fullfile(cfg.outputDir,'pointwise_fit.csv'));
qg=linspace(0,hill_q(ds.Dmax,p),cfg.auditGridSize)';dg=dose_from_q(qg,p);
[Y,ss,rr]=response(dg,p);
writetable(table(dg,ss,rr,Y,'VariableNames',{'dose','S_star','R_star','total_percent'}),...
 fullfile(cfg.outputDir,'equilibrium_grid.csv'));
names={'alpha';'beta';'dS';'dR';'lambda';'Lmax';'ellmax';'D50';'h'};
writetable(table(names,p(:),'VariableNames',{'parameter','value'}),...
 fullfile(cfg.outputDir,'fitted_parameters.csv'));
end


function plot_fit(ds,p,rec,cfg)
D=unique([0;logspace(-7,log10(ds.Dmax),2200)';ds.D;rec.peakDose;rec.baselineReturnDoses(:)]);
[Y,S,R]=response(D,p);[s0,r0]=state_q(0,p);N0=s0+r0;
xx=log10(D+ds.shift);
writetable(table(D,xx,Y,100*S/N0,100*R/N0,'VariableNames', ...
    {'dose','plot_x','N_percent','S_percent','R_percent'}), ...
    fullfile(cfg.outputDir,'fitted_curve.csv'));
fig=figure('Visible',cfg.figureVisible,'Color','w','Position',cfg.figurePosition);
ax=axes(fig);hold(ax,'on');
plot(ax,xx,Y,'Color',cfg.totalColor,'LineWidth',cfg.totalLineWidth,'DisplayName',cfg.fitLabel);
scatter(ax,log10(ds.D+ds.shift),ds.Y,cfg.dataMarkerArea,cfg.dataColor,'filled',...
 'DisplayName','Experimental Data');
if cfg.showComponents
    plot(ax,xx,100*S/N0,'--','Color',cfg.SColor,'LineWidth',cfg.SLineWidth,...
        'DisplayName','Fitting Sensitive cells S^* ');
    plot(ax,xx,100*R/N0,':','Color',cfg.RColor,'LineWidth',cfg.RLineWidth,...
        'DisplayName','Fitting Resistant cells R^* ');
end
yline(ax,100,'-.','Color',cfg.baselineColor,'LineWidth',1,'DisplayName','Untreated baseline');
xp=log10(rec.peakDose+ds.shift);
plot(ax,xp,rec.peakPercent,'d','MarkerSize',7,'MarkerFaceColor',cfg.peakColor,...
 'MarkerEdgeColor',cfg.peakColor,'HandleVisibility','off');
offset=cfg.peakTextOffset;
if strcmp(cfg.peakLabelStyle,'dose')
    label=sprintf('D_{peak} = %.2f',rec.peakDose);
else
    label=sprintf('D_{peak} = %.2f ',rec.peakDose);
        % label=sprintf('D_{peak} = %.2f \\muM\nResponse = %.2f%%',rec.peakDose,rec.peakPercent);

end
text(ax,xp+offset(1),rec.peakPercent+offset(2),label,...
 'HorizontalAlignment',cfg.peakTextHorizontalAlignment,...
 'FontName',cfg.fontName,'FontSize',cfg.fontSize);
xlabel(ax,cfg.xLabel);ylabel(ax,cfg.yLabel);
% if ~isempty(cfg.titleText),title(ax,cfg.titleText);end
if cfg.showPeakGuide,xline(ax,xp,'--','Color',[.4 .4 .4],'HandleVisibility','off');end
for db=rec.baselineReturnDoses(:)'
    xb=log10(db+ds.shift);
    plot(ax,xb,100,'s','MarkerSize',6,'MarkerFaceColor',cfg.dataColor,...
       'MarkerEdgeColor',cfg.dataColor,'HandleVisibility','off');
    if cfg.showBaselineReturnText
        offset=cfg.baselineTextOffset;
        text(ax,xb+offset(1),100+offset(2),sprintf('D_b = %.2f',db),...
           'HorizontalAlignment',cfg.baselineTextHorizontalAlignment,...
           'FontName',cfg.fontName,'FontSize',cfg.fontSize);
    end
end
% if cfg.showMetrics
%     pos=cfg.metricsPosition;
%     text(ax,pos(1),pos(2),sprintf('RMSE = %.2f percentage points\nR^2 = %.4f',rec.RMSE,rec.R2),...
%       'Units','normalized','HorizontalAlignment',cfg.metricsHorizontalAlignment,...
%       'VerticalAlignment','top','FontName',cfg.fontName,'FontSize',cfg.fontSize);
% end
set(ax,'XTick',log10(ds.D+ds.shift),'XTickLabel',arrayfun(@(v)sprintf('%g',v),ds.D,'UniformOutput',false),...
 'FontName',cfg.fontName,'FontSize',cfg.fontSize,'TickDir','in','LineWidth',.8);
xlim(ax,[log10(ds.shift)-.04,log10(ds.Dmax+ds.shift)+.04]);ylim(ax,cfg.yLimits);
grid(ax,'on');box(ax,'on');set(ax,'GridAlpha',.13,'XMinorTick','off','YMinorTick','off');
legend(ax,'Location',cfg.legendLocation,'Box','off','FontSize',cfg.legendFontSize,'Color','none');
save_figure(fig,cfg.figureStem,cfg);
end

function plot_dose_map(ds,p,rec,cfg)
D=unique([0;logspace(-7,log10(ds.Dmax),1500)';ds.D;rec.peakDose]);q=hill_q(D,p);
fig=figure('Visible',cfg.figureVisible,'Color','w','Position',cfg.figurePosition);
ax=axes(fig);hold(ax,'on');xx=log10(D+ds.shift);
plot(ax,xx,q,'Color',[.2 .2 .2],'LineWidth',2,'DisplayName','q(D)');
plot(ax,xx,p(6)*q,'Color',cfg.totalColor,'LineWidth',2,'DisplayName','L(D)');
plot(ax,xx,p(7)*q,'Color',cfg.dataColor,'LineWidth',2,'DisplayName','ell(D)');
xline(ax,log10(rec.peakDose+ds.shift),'--','Color',cfg.peakColor,...
 'DisplayName','Response maximum (not a branch transition)');
set(ax,'XTick',log10(ds.D+ds.shift),'XTickLabel',arrayfun(@(v)sprintf('%g',v),ds.D,'UniformOutput',false),...
 'FontName',cfg.fontName,'FontSize',cfg.fontSize,'TickDir','in');
xlim(ax,[log10(ds.shift),log10(ds.Dmax+ds.shift)]);ylim(ax,[0 1]);
xlabel(ax,['Concentration D (' ds.unit '; shifted log scale)']);ylabel(ax,'Effective treatment');
grid(ax,'on');box(ax,'on');set(ax,'GridAlpha',.13);legend(ax,'Location','northwest','Box','off');
save_figure(fig,[ds.id '_dose_map'],cfg);
end


function save_figure(fig,stem,cfg)
drawnow;
if cfg.exportPNG,exportgraphics(fig,fullfile(cfg.outputDir,[stem '.png']),'Resolution',cfg.PNGResolution);end
if cfg.exportPDF,exportgraphics(fig,fullfile(cfg.outputDir,[stem '.pdf']),'ContentType','vector');end
if cfg.exportFIG,savefig(fig,fullfile(cfg.outputDir,[stem '.fig']));end
if cfg.closeAfterExport,close(fig);end
end

function s=parameter_struct(p)
names={'alpha','beta','dS','dR','lambda','Lmax','ellmax','D50','h'};
s=cell2struct(num2cell(p),names,2);
end

function p=parameter_vector(s)
p=[s.alpha,s.beta,s.dS,s.dR,s.lambda,s.Lmax,s.ellmax,s.D50,s.h];
end

function writejson(path,value)
fid=fopen(path,'w');assert(fid>=0,'无法写入：%s',path);cleanup=onCleanup(@()fclose(fid));
fprintf(fid,'%s',jsonencode(value,'PrettyPrint',true));
end
