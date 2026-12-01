function fig03_equilibria_fixed_L(outputDir)
% Figure 3. Stable equilibrium burden as ell varies at fixed L.
% With no output directory, the files are written to generated/ beside this script.
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(outputDir)
    outputDir = fullfile(here,'generated');
end
if ~isfolder(outputDir), mkdir(outputDir); end

out = outputDir;
name = mfilename;
mode = 'fixedL';
upper = 1;  % ell_+=1 is excluded; the right-hand endpoint is a limit.
nrows = 2;

% ===== Display settings: same typography as Section 4.1 =====
cfg.fontName = 'Times New Roman';
cfg.tickFontSize = 10;
cfg.titleFontSize = 11;
cfg.labelFontSize = 11;
cfg.legendFontSize = 10;
cfg.showBaselines = true;       % Coloured dash-dotted N^*(L,0) lines
cfg.showDomainEndpoints = true; % ell_-=0 and ell_+=1 replace numerical ticks
cfg.showEndpointLimits = true;  % Open circles at ell=1 (not admissible states)
cfg.xStep = [0.2 0.2 0.2 0.2];  % Grid/tick spacing for panels (a)--(d)
cfg.yStep = [0.05 0.1 0.1 0.1];
cfg.figureSize = [900 800];
positions=[.10 .60 .38 .34;
    .59 .60 .38 .34;
    .10 .14 .38 .34; 
    .59 .14 .38 .34];


parameters = readtable(fullfile(here,'data','parameters.csv'));
PP = parameters{:,3:end};

labels = arrayfun(@(a)sprintf('alpha = %.3g',a),parameters.alpha,'UniformOutput',false);
panels = double(char(parameters.panel))' - double('a') + 1;

% Left column: colors 1--3; right column: colors 4--6.
colors = [
    1.000 0.408 0.165;   % Orange-red
    0.463 0.675 0.184;   % Grass green
    0.000 0.447 0.741;   % Blue
    0.494 0.184 0.557;   % Purple
    0.929 0.694 0.125;   % Golden yellow
    0.129 0.588 0.588    % Teal
];

% Compute only the twelve curves in the four retained panels.
data = cell(size(PP, 1), 1);
rows = {};
for j = 1:size(PP, 1)
    d = compute(PP(j, :), mode, upper);
    data{j} = d;
    for k = 1:numel(d.x)
        rows(end + 1, :) = [{panels(j) - 1, labels{j}}, ...
            num2cell([d.x(k), d.v(k, :), d.N00, d.Nstart])];
    end
end
headers = {'panel', 'curve', 'x', 'S', 'R', 'N', 'H', 'NL', ...
           'Nell', 'branch', 'det', 'trace', 'residual', 'T', ...
           'N00', 'Nstart'};
writecell([headers; rows], fullfile(out, 'burden_curves.csv'));
limits = cellfun(@(value)value.Nright,data);
writetable(table(panels(:)-1,labels(:),limits,'VariableNames', ...
    {'panel','curve','N_at_ell_1_limit'}),fullfile(out,'endpoint_limits.csv'));

f = figure('Visible', 'on', 'Color', 'w', ...
           'Position', [40 60 cfg.figureSize]);

notes = {'$H^*>0,\ \alpha<1$', '$H^*>0,\ \alpha>1$', ...
         '$H^*<0,\ \alpha<1$', '$H^*<0,\ \alpha>1$'};

for panel = 1:nrows*2
    ax = axes(f, 'Position', positions(panel,:));
    hold(ax, 'on');
    box(ax, 'on');
    grid(ax, 'on');
    set(ax, 'FontName', cfg.fontName, 'FontSize', cfg.tickFontSize, ...
        'FontWeight', 'normal', 'LineWidth', .65, ...
        'TickLabelInterpreter', 'latex', 'Color', [.99 .995 1], ...
        'GridColor', [.6 .65 .7], 'GridAlpha', .1);
    th = title(ax, ['(' char(96 + panel) ')'], ...
        'FontName', cfg.fontName, 'FontSize', cfg.titleFontSize, ...
        'FontWeight', 'normal', 'Interpreter', 'tex');
    set(th, 'Units', 'normalized', 'Position', [.5 1.035 0], ...
        'HorizontalAlignment', 'center');

    ids = find(panels == panel);
    ys = [];
    for id = ids
        d = data{id};
        ys = [ys; d.v(:, 3); d.Nstart; d.Nright]; % Absolute N and endpoint limit
    end
    lo = min(ys);
    hi = max(ys);
    span = max(hi - lo, .04);
    ylim(ax, [lo - .12*span, hi + .50*span]);
    xlim(ax, [-.012*upper 1.035*upper]);

    for j = 1:numel(ids)
        id = ids(j);
        d = data{id};
        % colorIndex = j + 3*mod(panel - 1, 2);
        % curveColor = colors(colorIndex, :);
        if ismember(panel, [2 3])    % (b)、(c)：递增，使用前三色
            colorIndex = j;
        else                       % (a)、(d)：递减，使用后三色
            colorIndex = j + 3;
        end
        curveColor = colors(colorIndex, :);

        if cfg.showBaselines
            yline(ax, d.Nstart, '-.', 'Color', curveColor, 'LineWidth', 1, ...
                'HandleVisibility', 'off');
        end

        for branch = [1 2 0]
            yy = d.v(:, 3);     % No normalization by K or N00
            yy(d.v(:, 7) ~= branch) = NaN;
            if ~any(isfinite(yy))
                continue;
            end
            style = '-';
            hv = 'on';
            if branch == 2
                style = '--';
                hv = 'off';
            elseif branch == 0
                style = ':';
                hv = 'off';
            end
            plot(ax, d.x, yy, 'Color', curveColor, 'LineWidth', 1.5, ...
                 'LineStyle', style, 'DisplayName', mathlabel(labels{id}), ...
                 'HandleVisibility', hv);
        end

        if cfg.showEndpointLimits
            plot(ax, d.right, d.Nright, 'o', 'MarkerFaceColor', 'w', ...
                'MarkerEdgeColor', curveColor, 'MarkerSize', 5, ...
                'LineWidth', 1.1, 'HandleVisibility', 'off');
        end

        if ~isempty(d.minima)
            plot(ax, d.minima(:, 1), d.minima(:, 2), 'o', ...
                 'MarkerFaceColor', 'w', 'Color', curveColor, ...
                 'MarkerSize', 6, 'HandleVisibility', 'off');
        end
        if ~isempty(d.transitions)
            plot(ax, d.transitions(:, 1), d.transitions(:, 2), '^', ...
                 'MarkerFaceColor', 'w', 'Color', curveColor, ...
                 'MarkerSize', 6, 'HandleVisibility', 'off');
        end
    end

    % Independent, regular tick/grid spacing in each panel (as in Fig. 4.1).
    xl = xlim(ax); yl = ylim(ax);
    dx = cfg.xStep(panel); dy = cfg.yStep(panel);
    ax.XTick = ceil(xl(1)/dx)*dx : dx : floor(xl(2)/dx)*dx;
    ax.YTick = ceil(yl(1)/dy)*dy : dy : floor(yl(2)/dy)*dy;
    if cfg.showDomainEndpoints
        labelEllEndpoints(ax, data{ids(1)}.left, data{ids(1)}.right);
    end
    xlab = xlabel(ax, '$\ell$', 'Interpreter', 'latex', ...
        'FontSize', cfg.labelFontSize);
    set(xlab, 'Units', 'normalized', 'Position', [.5 -.10 0]);
    ylabel(ax, '$N^*$', 'Interpreter', 'latex', 'FontSize', cfg.labelFontSize);
    % legend(ax, 'Location', 'northeast', 'Box', 'off', 'Interpreter', 'latex');
    lg = legend(ax,'Location','northeast','Box','off','Interpreter','latex','FontSize',cfg.legendFontSize);
    lg.ItemTokenSize = [12 10];
    text(ax, .025, .94, notes{panel}, 'Units', 'normalized', ...
         'Interpreter', 'latex', 'FontSize', cfg.tickFontSize);
end

drawnow;
exportgraphics(f, fullfile(out, [name '.pdf']), 'ContentType', 'vector');
% % close(f);
disp([name ': ' num2str(size(PP, 1)) ' curves, checks passed.']);
end

function [U,A,B,C,D]=coeff(p)
r=p(1);K=p(2);ds=p(3);dr=p(4);la=p(5);L=p(6);e=p(7);a=p(8);b=p(9);
U=K*(1-(ds+la)/(r*(1-L)));A=r*(1-e)/K*(a*b-1);B=r*(1-e)*(1-b*U/K)-dr-a*la;C=la*U;D=B^2-4*A*C;
end
function z=state(p)
r=p(1);K=p(2);ds=p(3);dr=p(4);la=p(5);L=p(6);e=p(7);a=p(8);b=p(9);[U,A,B,C,D]=coeff(p);aL=r*(1-L)/K;ae=r*(1-e)/K;rr=[];
if U>0
 if abs(A)<1e-12
  if abs(B)>1e-14,rr=-C/B;end
 elseif D>=0
  sb=1;if B<0,sb=-1;end;q=-.5*(B+sb*sqrt(D));if abs(q)>1e-15,rr=sort([q/A C/q]);else,rr=-B/(2*A);end
 end
 for R=rr
  S=U-a*R;if S<=1e-10 || R<=1e-10,continue;end
  J=[-aL*S,-a*aL*S;la-b*ae*R,-ae*R-la*S/R];dd=det(J);tr=trace(J);if dd<=1e-12 || tr>=0,continue;end
  H=1-(R+b*S)/K;N=S+R;T=ae*(b-1)*R^2-la*N;NL=(ds+la)*S*T/((1-L)*R*dd);Ne=r*aL*S*R*(a-1)*H/dd;
  res=max(abs([r*(1-L)*S*(1-(S+a*R)/K)-(ds+la)*S,r*(1-e)*R*H-dr*R+la*S]));z=[S R N H NL Ne 1 dd tr res T];return
 end
end
RR=max(K*(1-dr/(r*(1-e))),0);eta=r*(1-L)*(1-a*RR/K)-ds-la;
if RR>0 && eta<=1e-9,z=[0 RR RR 1-RR/K 0 -K*dr/(r*(1-e)^2) 2 NaN NaN 0 NaN];return;end
if RR==0 && r*(1-L)<=ds+la+1e-9,z=[0 0 0 1 0 0 0 NaN NaN 0 NaN];return;end
error('No selected stable state');
end
function z=at(p,x,mode)
if strcmp(mode,'fixedell'),p(6)=x;else,p(7)=x;end;z=state(p);
end
function v=component(p,x,mode,j)
z=at(p,x,mode);v=z(j);
end
function c=bisect(fun,a,b)
fa=fun(a);fb=fun(b);if abs(fa)<1e-14,c=a;return;end;if abs(fb)<1e-14,c=b;return;end;assert(fa*fb<0);
for k=1:65,c=(a+b)/2;if fun(c)*fa>0,a=c;fa=fun(c);else,b=c;end,end;c=(a+b)/2;
end
function d=compute(p,mode,upper)
x=linspace(0,upper,1601)';
% ell=1 is outside the model's parameter domain; sample up to 1-1e-8.
if strcmp(mode,'fixedL') && upper==1,x(end)=1-1e-8;end
v=zeros(numel(x),11);for i=1:numel(x),v(i,:)=at(p,x(i),mode);end
% These endpoint labels are certified for the supplied full interior branches.
assert(strcmp(mode,'fixedL') && upper==1, ...
 'This Section 4.2 endpoint layout requires mode=fixedL and upper=1.');
assert(all(v(:,7)==1),'Parameters no longer give an interior branch from ell=0 to ell=1.');
pLimit=p;pLimit(7)=1;zRight=state(pLimit); % One-sided limiting equilibrium
assert(zRight(7)==1 && zRight(1)>0 && zRight(2)>0 && zRight(8)>0 && zRight(9)<0);
left=0;right=1;Nright=zRight(3);
% At ell=1: S=d_R U/(d_R+alpha*lambda), R=lambda U/(d_R+alpha*lambda).
U=p(2)*(1-(p(3)+p(5))/(p(1)*(1-p(6))));
assert(abs(Nright-U*(p(4)+p(5))/(p(4)+p(8)*p(5)))<1e-10);
Nstart=v(1,3);
if strcmp(mode,'fixedell'),jj=5;else,jj=6;end
p00=p;p00(6:7)=0;s00=state(p00);N00=s00(3);mins=[];crossings=[];transitions=[];
for i=1:numel(x)-1
 if v(i,7)==1 && v(i+1,7)==1 && v(i,jj)*v(i+1,jj)<0 && max(abs(v(i:i+1,jj)))>1e-9
  t=bisect(@(q)component(p,q,mode,jj),x(i),x(i+1));mins(end+1,:)=[t,component(p,t,mode,3)];
 end
 if i>1 && (v(i,3)-Nstart)*(v(i+1,3)-Nstart)<0
  t=bisect(@(q)component(p,q,mode,3)-Nstart,x(i),x(i+1));crossings(end+1,:)=[t Nstart];
 end
 if strcmp(mode,'fixedell') && v(i,7)==1 && v(i+1,7)==2
  RR=p(2)*(1-p(4)/(p(1)*(1-p(7))));t=1-(p(3)+p(5))/(p(1)*(1-p(8)*RR/p(2)));transitions(end+1,:)=[t RR];
 end
end
errors=[];
for q=linspace(.001,upper-.001,101)
 h=1e-6;z=at(p,q,mode);lo=at(p,q-h,mode);hi=at(p,q+h,mode);
 if z(7)==1 && lo(7)==1 && hi(7)==1,fd=(hi(3)-lo(3))/(2*h);errors(end+1)=abs(fd-z(jj))/(1+abs(fd));end
end
assert(max(errors)<1e-6);assert(max(v(:,10))<1e-8);
d=struct('x',x,'v',v,'N00',N00,'Nstart',Nstart,'left',left,'right',right,'Nright',Nright,'minima',mins,'crossings',crossings,'transitions',transitions);
end

function label=mathlabel(label)
label=strrep(label,'alpha',[char(92) 'alpha']);label=strrep(label,'beta',[char(92) 'beta']);label=strrep(label,'ell',[char(92) 'ell']);label=strrep(label,'dS','d_S');label=['$' label '$'];
end

function labelEllEndpoints(ax,left,right)
% Common endpoints in the tick row; no extra annotation row is needed.
ticks=unique([get(ax,'XTick') left right]);
labels=arrayfun(@(v)sprintf('$%g$',v),ticks,'UniformOutput',false);
for j=1:numel(ticks)
    if abs(ticks(j)-left)<1e-12
        labels{j}='$\ell_-=0$';
    elseif abs(ticks(j)-right)<1e-12
        labels{j}='$\ell_+=1$';
    end
end
set(ax,'XTick',ticks,'XTickLabel',labels,'TickLabelInterpreter','latex');
end
