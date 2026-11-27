function scan = fault_sweep(cfg, positions, resistances)
% Sweep all four fault types; arrays indexed [resistance, position, type].
scan.positions=positions(:).'; scan.resistances=resistances(:).';
scan.types={'AG','BC','BCG','ABC'};
nr=numel(resistances); nx=numel(positions);
scan.maxPhaseKA=zeros(nr,nx,4); scan.residualKA=zeros(nr,nx,4);
scan.zapp=complex(zeros(nr,nx)); scan.margin=zeros(nr,nx);
scan.pickup=false(nr,nx);
for ir=1:nr
    for ix=1:nx
        for k=1:4
            o=fault_case(cfg,scan.types{k},positions(ix),resistances(ir));
            scan.maxPhaseKA(ir,ix,k)=o.maxPhaseKA;
            scan.residualKA(ir,ix,k)=o.residualKA;
            if k==1
                scan.zapp(ir,ix)=o.Zapp;
                scan.margin(ir,ix)=o.mhoMargin;
                scan.pickup(ir,ix)=o.pickup;
            end
        end
    end
end
end
