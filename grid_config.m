function cfg = grid_config()
% Illustrative 220 kV radial transmission line; all impedances in pu.
cfg.Sbase = 100e6;              % three-phase VA
cfg.Vbase = 220e3;              % line-line RMS V
cfg.frequency = 50;            % Hz
cfg.Zs = [0.04+0.22i; 0.015+0.12i; 0.015+0.12i];
cfg.Zline = [0.12+0.65i; 0.04+0.35i; 0.04+0.35i];
cfg.E1 = 1;                    % prefault positive-sequence voltage (pu)
cfg.zone1 = 0.8;                % fraction of full line impedance
end
