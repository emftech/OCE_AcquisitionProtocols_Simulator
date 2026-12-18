function d = AcqSim_DisplayYDir()
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer (batch layer written with Claude Code)
% Date of creation (DD/MM/YY): 30-11-2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Y-axis direction of every en-face map and video of the batch layer.
% "reverse" = thesis orientation: x to the right, y pointing DOWN, so the
% ellipse at (+2, +2) mm appears bottom right as in the thesis figures (the
% thesis plotted ndgrid maps untransposed in 'ij' mode). Axis labels stay
% correct (horizontal = x, vertical = y). Set "normal" for y up.
% Only the display changes: media, masks, sampling and metrics use the same
% (x, y) frame either way.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
d = 'reverse';
end
