function fault_export(scan, filename)
% Portable CSV export (MATLAB and GNU Octave).
fid=fopen(filename,'w');
if fid<0, error('GridGuard:Export','Unable to open output CSV.'); end
cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'fault,position_pu,rf_pu,max_phase_rms_kA,residual_rms_kA,zapp_r_pu,zapp_x_pu,mho_margin_pu,ideal_pickup\n');
for ir=1:numel(scan.resistances)
    for ix=1:numel(scan.positions)
        for k=1:4
            fprintf(fid,'%s,%.8g,%.8g,%.8g,%.8g',scan.types{k}, ...
                scan.positions(ix),scan.resistances(ir), ...
                scan.maxPhaseKA(ir,ix,k),scan.residualKA(ir,ix,k));
            if k==1
                z=scan.zapp(ir,ix);
                fprintf(fid,',%.8g,%.8g,%.8g,%d\n',real(z),imag(z), ...
                    scan.margin(ir,ix),scan.pickup(ir,ix));
            else
                fprintf(fid,',,,,\n');
            end
        end
    end
end
end
