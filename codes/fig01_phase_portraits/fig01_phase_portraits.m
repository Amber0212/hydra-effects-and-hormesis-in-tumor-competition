function fig01_phase_portraits(outputDir)
% Figure 1. Phase portraits of the sensitive and resistant populations.
% With no output directory, the files are written to generated/ beside this script.
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(outputDir)
    outputDir = fullfile(here,'generated');
end
if ~isfolder(outputDir), mkdir(outputDir); end

out = outputDir;
name = mfilename;
parameters = readtable(fullfile(here,'data','parameters.csv'));
initialConditions = readtable(fullfile(here,'data','initial_conditions.csv'));
PP = parameters{:,2:end};
titles={'(a)','(b)','(c)','(d)','(e)','(f)'};
f = newfig('',2,3);
for i = 1:6
    ax = panel(titles{i},[0 1],[0 1]);
    initial = initialConditions(strcmp(initialConditions.panel,string(parameters.panel(i))),:);
    phase(ax,PP(i,:),initial.T(1),out,i,[initial.S0 initial.R0],initial.RK4_step(1));
end
finish(f,out,name);
audit(out,'equilibria',titles,PP);
end

function [U,A,B,C,D]=coeff(p)
r=p(1);K=p(2);ds=p(3);dr=p(4);la=p(5);L=p(6);l=p(7);a=p(8);b=p(9);
U=K*(1-(ds+la)/(r*(1-L)));A=r*(1-l)/K*(a*b-1);B=r*(1-l)*(1-b*U/K)-dr-a*la;C=la*U;D=B^2-4*A*C;
end
function z=rhs(y,p)
S=y(:,1);R=y(:,2);r=p(1);K=p(2);ds=p(3);dr=p(4);la=p(5);L=p(6);l=p(7);a=p(8);b=p(9);
z=[r*(1-L)*S.*(1-(S+a*R)/K)-(ds+la)*S,r*(1-l)*R.*(1-(R+b*S)/K)-dr*R+la*S];
end
function J=jac(z,p)
S=z(1);R=z(2);r=p(1);K=p(2);ds=p(3);dr=p(4);la=p(5);L=p(6);l=p(7);a=p(8);b=p(9);
J=[r*(1-L)*(1-(2*S+a*R)/K)-ds-la,-r*(1-L)*a*S/K;la-r*(1-l)*b*R/K,r*(1-l)*(1-(2*R+b*S)/K)-dr];
end
function rr=proots(p)
[~,A,B,C,D]=coeff(p);
if abs(A)<1e-12
 if abs(B)<1e-12,rr=[];else,rr=-C/B;end
elseif D < -1e-12,rr=[];
else
 sb=1;if B<0,sb=-1;end;q=-.5*(B+sb*sqrt(max(0,D)));
 if abs(q)>1e-15,rr=sort(unique([q/A C/q]));else,rr=-B/(2*A);end
end
end
function [Z,N]=equilibria(p)
Z=[0 0];N={'E0'};RR=p(2)*(1-p(4)/(p(1)*(1-p(7))));
if RR>1e-10,Z(end+1,:)=[0 RR];N{end+1}='ER';end
[U,A,B,~,~]=coeff(p);
if U>0
 for R=proots(p)
  if R>1e-9 && U-p(8)*R>1e-9
   if abs(A)<1e-12,n='E1';elseif 2*A*R+B< -1e-9,n='E2';elseif 2*A*R+B>1e-9,n='E3';else,n='SN';end
   Z(end+1,:)=[U-p(8)*R R];N{end+1}=n;
  end
 end
end
end
function st=status(z,p)
e=real(eig(jac(z,p)));
if max(e)<-1e-8,st='stable';elseif min(e)<-1e-8 && max(e)>1e-8,st='saddle';elseif min(abs(e))<1e-8,st='nonhyperbolic';else,st='unstable';end
end
function [tt,zz]=rk(z,p,T,h)
if nargin<4,h=.04;end
n=ceil(abs(T)/h);dt=T/n;stride=max(1,floor(n/1500));zz=zeros(floor(n/stride)+2,size(z,1),2);tt=zeros(size(zz,1),1);zz(1,:,:)=reshape(z,[1,size(z)]);k=1;
for i=1:n
 k1=rhs(z,p);k2=rhs(z+dt*k1/2,p);k3=rhs(z+dt*k2/2,p);k4=rhs(z+dt*k3,p);z=z+dt*(k1+2*k2+2*k3+k4)/6;
 if mod(i,stride)==0 || i==n,k=k+1;zz(k,:,:)=reshape(z,[1,size(z)]);tt(k)=i*dt;end
end
tt=tt(1:k);zz=zz(1:k,:,:);
end
function f=newfig(name,rows,cols)
f=figure('Visible','on','Color','w','Position',[100 100 1150 30+350*rows]);
tiledlayout(f,rows,cols,'TileSpacing','compact','Padding','compact');
end
function ax=panel(titletext,xl,yl,xlab,ylab)
if nargin<4,xlab='S';ylab='R';end
ax=nexttile;hold(ax,'on');box(ax,'on');grid(ax,'on');xlim(ax,xl);ylim(ax,yl);xlabel(ax,xlab);ylabel(ax,ylab);title(ax,titletext,'Interpreter','none');set(ax,'FontSize',11,'Color',[.98 .99 1]);
end
function phase(ax,p,T,out,panelNumber,initial,step)
if nargin<3,T=180;end
xl=xlim(ax);yl=ylim(ax);mx=xl(2);my=yl(2);[S,R]=meshgrid(linspace(max(0,xl(1)),mx,16),linspace(max(0,yl(1)),my,16));v=rhs([S(:),R(:)],p);nv=sqrt((v(:,1)/mx).^2+(v(:,2)/my).^2)+eps;quiver(ax,S(:),R(:),v(:,1)./nv*.03,v(:,2)./nv*.03,0,'Color',[.72 .76 .8],'LineWidth',.5);
[U,~,~,~,~]=coeff(p);RR=linspace(0,my,600);plot(ax,U-p(8)*RR,RR,'--','Color',[.84 .57 .09],'LineWidth',1.6);
SS=linspace(0,mx,600);aR=p(1)*(1-p(7))/p(2);g=p(1)*(1-p(7))*(1-p(9)*SS/p(2))-p(4);RR=(g+sqrt(g.^2+4*aR*p(5)*SS))/(2*aR);plot(ax,SS,RR,'--','Color',[.51 .35 .67],'LineWidth',1.6);
[t,z]=rk(initial,p,T,step);
tag = char('a' + panelNumber - 1);
stem = fullfile(out,['panel_' tag '_']);
trajectory = repelem((1:size(initial,1))',numel(t));
time = repmat(t,size(initial,1),1);
sPath = reshape(z(:,:,1),[],1);
rPath = reshape(z(:,:,2),[],1);
writetable(table(trajectory,time,sPath,rPath,'VariableNames', ...
    {'trajectory','time','S','R'}),[stem 'trajectories.csv']);
writetable(table(S(:),R(:),v(:,1),v(:,2),v(:,1)./nv*.03,v(:,2)./nv*.03, ...
    'VariableNames',{'S','R','dS_dt','dR_dt','arrow_S','arrow_R'}),[stem 'vector_field.csv']);
rGrid = linspace(0,my,600)';
writetable(table(U-p(8)*rGrid,rGrid,SS(:),RR(:),'VariableNames', ...
    {'S_on_sensitive_nullcline','R_on_sensitive_nullcline', ...
     'S_on_resistant_nullcline','R_on_resistant_nullcline'}),[stem 'nullclines.csv']);
for j=1:size(initial,1),plot(ax,z(:,j,1),z(:,j,2),'Color',[.09 .41 .67],'LineWidth',1.2);end
[Z,N]=equilibria(p);
for j=1:size(Z,1)
 st=status(Z(j,:),p);c=[.81 .27 .27];fc='w';if strcmp(st,'stable'),c=[.09 .52 .42];fc=c;end
 plot(ax,Z(j,1),Z(j,2),'o','Color',c,'MarkerFaceColor',fc,'MarkerSize',6,'LineWidth',1.2);text(ax,Z(j,1)+mx*.02,Z(j,2)+my*.025,N{j},'Color',c,'FontSize',10,'Clipping','on');
end
end
function finish(f,out,name)
exportgraphics(f,fullfile(out,[name '.pdf']),'ContentType','vector');
% close(f);
fprintf('%s completed\n',name);
end
function audit(out,name,titles,PP)
rows={};
for k=1:size(PP,1)
 p=PP(k,:);[Z,N]=equilibria(p);[~,A,B,~,~]=coeff(p);
 for j=1:size(Z,1)
  z=Z(j,:);J=jac(z,p);ev=eig(J);err=max(abs(rhs(z,p)));identity=NaN;
  if ~ismember(N{j},{'E0','ER'}),identity=abs(det(J)+p(1)*(1-p(6))/p(2)*z(1)*(2*A*z(2)+B));assert(identity<1e-8 && err<1e-8);end
  rows(end+1,:)=[titles(k),num2cell(p),N(j),num2cell(z),{status(z,p)},num2cell([trace(J),det(J),real(ev(1)),imag(ev(1)),real(ev(2)),imag(ev(2)),err,identity])];
 end
end
headers={'case','r','K','dS','dR','lambda','L','ell','alpha','beta','equilibrium','S','R','status','trace','det','eig1_real','eig1_imag','eig2_real','eig2_imag','residual','det_identity_error'};
writecell([headers;rows],fullfile(out,[name '.csv']));
end
