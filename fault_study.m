function fault_study(cfg, x, rf, kind, outputDir, showFigure)
%GRIDGUARD End-to-end fault and distance protection study.
% fault_study() runs the illustrative example.
% fault_study(grid_config(),0.4,0.05,'BCG','results',false)
% saves PNG and CSV without displaying a window.
if nargin<1 || isempty(cfg), cfg=grid_config(); end
if nargin<2 || isempty(x), x=0.65; end
if nargin<3 || isempty(rf), rf=0.02; end
if nargin<4 || isempty(kind), kind='AG'; end
if nargin<5 || isempty(outputDir), outputDir='results'; end
if nargin<6, showFigure=true; end
selected=fault_case(cfg,kind,x,rf);
types={'AG','BC','BCG','ABC'};
ph=zeros(4,3); seq=zeros(4,3); residual=zeros(4,1);
fprintf('\nGridGuard | %.0f kV | %.0f MVA | %.0f Hz\n',cfg.Vbase/1e3,cfg.Sbase/1e6,cfg.frequency);
fprintf('Fault at %.1f%% of line; Rf=%.3f pu; RMS current in kA\n',100*x,rf);
fprintf('Type       IA       IB       IC      3I0\n');
for k=1:4
    o=fault_case(cfg,types{k},x,rf);
    ph(k,:)=abs(o.Ika).'; seq(k,:)=abs(o.Iseqka).'; residual(k)=o.residualKA;
    fprintf('%-4s %8.3f %8.3f %8.3f %8.3f\n',types{k},ph(k,:),residual(k));
end
positions=linspace(0,1,101); resistances=linspace(0,max(0.15,rf),61);
scan=fault_sweep(cfg,positions,resistances);
curve=fault_sweep(cfg,positions,unique([0 rf 0.10]));
if ~exist(outputDir,'dir'), mkdir(outputDir); end
fault_export(scan,fullfile(outputDir,'fault_sweep.csv'));
vis='off'; if showFigure, vis='on'; end
fig=figure('Name','GridGuard | fault and distance relay study','Color','w', ...
    'Position',[60 60 1440 820],'Visible',vis);
colors=[0.09 0.45 0.70;0.90 0.39 0.18;0.15 0.65 0.52];
subplot(2,3,1); b=bar(ph); for k=1:3, set(b(k),'FaceColor',colors(k,:)); end
set(gca,'XTick',1:4,'XTickLabel',types); ylabel('RMS kA'); title('01 | Phase fault currents'); legend('A','B','C'); grid on;
subplot(2,3,2); b=bar(seq); for k=1:3, set(b(k),'FaceColor',colors(k,:)); end
set(gca,'XTick',1:4,'XTickLabel',types); ylabel('RMS kA'); title('02 | Sequence currents'); legend('I0','I1','I2'); grid on;
subplot(2,3,3); t=linspace(0,3/cfg.frequency,601);
w=sqrt(2)*real(selected.Ika*exp(2i*pi*cfg.frequency*t)); hold on;
for k=1:3, plot(1000*t,w(k,:),'Color',colors(k,:),'LineWidth',1.4); end
xlabel('Time (ms)'); ylabel('Instantaneous kA'); title(['03 | ' upper(kind) ' steady-state current']); legend('A','B','C'); grid on;
subplot(2,3,4); hold on;
ir=find(curve.resistances==rf,1);
for k=1:4, plot(100*positions,curve.maxPhaseKA(ir,:,k),'LineWidth',1.5); end
xlabel('Fault location (%)'); ylabel('Maximum phase RMS kA'); title('04 | Fault current vs. location'); legend(types{:}); grid on;
subplot(2,3,5); hold on;
c=cfg.zone1*cfg.Zline(2)/2; theta=linspace(0,2*pi,401);
plot(real(c+abs(c)*exp(1i*theta)),imag(c+abs(c)*exp(1i*theta)),'k--','LineWidth',1.3,'DisplayName','Zone 1 mho');
for k=1:numel(curve.resistances)
    z=curve.zapp(k,:); plot(real(z),imag(z),'LineWidth',1.6,'DisplayName',sprintf('Rf=%.3f pu',curve.resistances(k)));
end
ag=fault_case(cfg,'AG',x,rf); plot(real(ag.Zapp),imag(ag.Zapp),'ko','MarkerFaceColor','k','DisplayName','Selected AG');
xlabel('R (pu)'); ylabel('X (pu)'); title('05 | AG distance relay R-X'); axis equal; grid on; legend('show','Location','best');
subplot(2,3,6); imagesc(100*positions,resistances,double(scan.pickup)); axis xy;
colormap([0.86 0.89 0.92;0.14 0.65 0.52]); caxis([0 1]); hold on;
plot(100*[cfg.zone1 cfg.zone1],[min(resistances) max(resistances)],'k--','LineWidth',1.4);
plot(100*x,rf,'ko','MarkerFaceColor','w'); xlabel('Fault location (%)'); ylabel('Rf (pu)');
title('06 | AG ideal mho pickup (green)');
cb=colorbar;
if exist('OCTAVE_VERSION','builtin')
    set(cb,'YTick',[0 1],'YTickLabel',{'Outside','Inside'});
else
    set(cb,'Ticks',[0 1],'TickLabels',{'Outside','Inside'});
end
% Octave also accepts print with the figure handle and a PNG device.
print(fig,fullfile(outputDir,'fault_dashboard.png'),'-dpng','-r150');
if ~showFigure, close(fig); end
fprintf('AG relay Zapp = %.4f %+.4fj pu | ideal mho pickup: %d\n',real(ag.Zapp),imag(ag.Zapp),ag.pickup);
fprintf('Saved CSV and PNG to %s\n',outputDir);
end
