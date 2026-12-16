% startup.m: MATLAB/OCTAVE STARTUP FILE

% For Matlab: to be stored in MATLAB directory (typically $HOME/Documents/MATLAB)
% For Octave: to be stored as the hidden resource file $HOME/.octaverc

addpath('~/bin'); % Add a directory to search path (NB: ~ stands for $HOME)

if ismatlabshell
addpath('~/bin/Octave-to-Matlab')
% Path to MATLAB translations of some OCTAVE functions not built in MATLAB
end

if isoctaveshell
addpath('~/bin/Matlab-to-Octave')
% Path to OCTAVE translations of some MATLAB functions not built in OCTAVE
end