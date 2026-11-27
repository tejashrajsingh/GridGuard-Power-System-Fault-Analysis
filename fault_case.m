function out = fault_case(cfg, kind, x, rf)
%FAULT_CASE Solve a shunt fault using phase-domain branch constraints.
% x: per-unit distance from sending-end relay (0..1).
% rf: fault resistance (pu); ABC uses per-phase resistance; BCG shared ground.
% Currents are RMS phasors flowing from the source toward the fault.
if ~isscalar(x) || ~isreal(x) || ~isfinite(x) || x<0 || x>1
    error('GridGuard:Location','Fault position must be real and in [0,1].');
end
if ~isscalar(rf) || ~isreal(rf) || ~isfinite(rf) || rf<0
    error('GridGuard:Resistance','Fault resistance must be nonnegative.');
end
if cfg.Sbase<=0 || cfg.Vbase<=0 || cfg.frequency<=0 || ...
        cfg.zone1<=0 || cfg.zone1>1 || numel(cfg.Zs)~=3 || numel(cfg.Zline)~=3 || ...
        abs(cfg.Zline(2))==0
    error('GridGuard:Config','Invalid model configuration.');
end
a=exp(2i*pi/3); A=[1 1 1;1 a^2 a;1 a a^2];
switch upper(kind)
    case 'AG', C=[1;0;0]; R=rf;
    case 'BC', C=[0;1;-1]; R=rf;
    case 'BCG', C=[0 0;1 0;0 1]; R=rf*ones(2);
    case 'ABC', C=eye(3); R=rf*eye(3);
    otherwise, error('GridGuard:FaultType','Use AG, BC, BCG or ABC.');
end
Zs=A*diag(cfg.Zs(:))/A;
Z=A*diag(cfg.Zs(:)+x*cfg.Zline(:))/A;
Vopen=A*[0;cfg.E1;0];
Ib=(C.'*Z*C+R)\(C.'*Vopen);
I=C*Ib; Vf=Vopen-Z*I; Vr=Vopen-Zs*I;
Iseq=A\I; Ibase=cfg.Sbase/(sqrt(3)*cfg.Vbase)/1000;
out.kind=upper(kind); out.x=x; out.rf=rf;
out.Iabc=I; out.Iseq=Iseq; out.Vfault=Vf; out.Vrelay=Vr;
out.Ika=I*Ibase; out.Iseqka=Iseq*Ibase;
out.residualKA=abs(sum(I))*Ibase;
out.maxPhaseKA=max(abs(out.Ika)); % max phase RMS, not instantaneous peak
out.boundaryError=norm(C.'*Vf-R*Ib,inf);
out.Zapp=NaN; out.mhoMargin=NaN; out.pickup=false;
if strcmp(out.kind,'AG')
    k0=(cfg.Zline(1)-cfg.Zline(2))/(3*cfg.Zline(2));
    den=I(1)+k0*sum(I);
    if abs(den)>1e-12
        out.Zapp=Vr(1)/den;
        center=cfg.zone1*cfg.Zline(2)/2;
        out.mhoMargin=abs(center)-abs(out.Zapp-center);
        out.pickup=out.mhoMargin>=-1e-10;
    end
end
end
