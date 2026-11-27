function test_fault_study()
% Compare phase-domain solver against independent sequence-network equations.
cfg=grid_config(); types={'AG','BC','BCG','ABC'}; n=0;
for x=[0 0.1 0.4 0.65 0.8 1]
    for rf=[0 0.005 0.02 0.10 0.30]
        for k=1:4
            o=fault_case(cfg,types{k},x,rf);
            expected=sequence_reference(cfg,types{k},x,rf);
            assert(norm(o.Iseq-expected,inf)<1e-9);
            assert(o.boundaryError<1e-9);
            assert(all(isfinite(o.Ika)));
            if strcmp(types{k},'AG') && rf==0
                assert(abs(o.Zapp-x*cfg.Zline(2))<1e-9);
                assert(o.pickup==(x<=cfg.zone1));
            elseif strcmp(types{k},'BC') || strcmp(types{k},'ABC')
                assert(o.residualKA<1e-9);
            end
            n=n+1;
        end
    end
end
% The base current is the three-phase base divided by sqrt(3)*V_LL.
o=fault_case(cfg,'ABC',0.5,0);
assert(abs(o.maxPhaseKA-abs(cfg.E1/(cfg.Zs(2)+0.5*cfg.Zline(2)))*cfg.Sbase/(sqrt(3)*cfg.Vbase)/1000)<1e-9);
% Verify a non-default voltage, base and sequence impedances.
cfg2=cfg; cfg2.Vbase=132e3; cfg2.Sbase=50e6; cfg2.E1=1.04*exp(0.1i);
cfg2.Zs=[0.08+0.32i;0.02+0.16i;0.03+0.19i];
cfg2.Zline=[0.15+0.71i;0.06+0.39i;0.04+0.33i];
for k=1:4
    o=fault_case(cfg2,types{k},0.7,0.03);
    assert(norm(o.Iseq-sequence_reference(cfg2,types{k},0.7,0.03),inf)<1e-9);
end
% Sweep dimensions, zone boundary and CSV export.
s=fault_sweep(cfg,[0 0.4 0.8 1],[0 0.02]);
assert(isequal(size(s.maxPhaseKA),[2 4 4]));
assert(isequal(s.pickup(1,:),logical([1 1 1 0])));
file=[tempname '.csv']; fault_export(s,file);
fid=fopen(file,'r'); count=0; while ischar(fgetl(fid)), count=count+1; end
fclose(fid); delete(file); assert(count==1+2*4*4);
% Invalid inputs must fail.
failed=false; try, fault_case(cfg,'AG',1.1,0); catch, failed=true; end; assert(failed);
failed=false; try, fault_case(cfg,'AG',0.5,-1); catch, failed=true; end; assert(failed);
failed=false; try, fault_case(cfg,'ZZ',0.5,0); catch, failed=true; end; assert(failed);
fprintf('PASS: %d baseline fault cases, 4 custom cases, sweep, CSV and input checks.\n',n);
end

function I=sequence_reference(cfg,kind,x,rf)
Z=cfg.Zs+x*cfg.Zline; z0=Z(1); z1=Z(2); z2=Z(3); e=cfg.E1;
switch kind
    case 'AG', q=e/(z0+z1+z2+3*rf); I=[q;q;q];
    case 'BC', q=e/(z1+z2+rf); I=[0;q;-q];
    case 'BCG'
        g=z0+3*rf; q=e/(z1+z2*g/(z2+g));
        I=[-q*z2/(z2+g);q;-q*g/(z2+g)];
    case 'ABC', I=[0;e/(z1+rf);0];
end
end
