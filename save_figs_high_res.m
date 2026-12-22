%% Save High-res GUI figures for tutorial
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).


%% Normal figures

figRoot = fullfile(fileparts(mfilename('fullpath')), 'figures_new2');
cd(fullfile(figRoot, 'subject_level'))
saveas(gcf, 'fig_rcmfe_ica_dipole.fig');
print(gcf, 'fig_rcmfe_ica_dipole.png', '-dpng', '-r300');


%% GUI figures (for Matlab 2025 or later)

cd(figRoot)
saveas(gcf, 'fig1c.fig');
exportapp(gcf,'fig1c.png')

