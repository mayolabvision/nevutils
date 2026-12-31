function T = getRFmovieFlashes(trial, stimOnTime, frameTimes)
%GETRFMOVIEFLASHES  One row per RF flash shown on an rfMapping_movie trial.
%
%   T = getRFmovieFlashes(trial, stimOnTime)
%   T = getRFmovieFlashes(trial, stimOnTime, frameTimes)
%
%   trial : struct for ONE trial with the fields runex and the ex file
%           logged for it:
%       rfXpos, rfYpos, rfDotRad, rfColor, bgColor, frameCount, isiFrames,
%       flashesPerMovie, nRepeats, rfSeed, rfPixScale   (set parameters)
%       suffix or rfMovie   movie index
%       rfFramesShown, rfFrameRate   (end-of-trial struct)
%   stimOnTime : time of the trial's STIM_ON code (output uses the same clock)
%   frameTimes : optional photodiode time of each frame (frame 0 = the
%                diode's white flash); if given, used instead of the
%                nominal frame rate
%
%   T columns: flash, pos, x, y, pass, onsetFrame, onset, offset, complete.
%   Only flashes that started are included. x, y are pixels from screen
%   center (+y up). pos is the position index (x varies fastest).
%
%   Needs rfMovieSchedule.m (in nevutils) on the path.
%
% 2026/12/21 KKN

if nargin < 3, frameTimes = []; end

S = rfMovieSchedule(trial);
if isfield(trial,'rfMovie'), k = asNum(trial.rfMovie); else, k = asNum(trial.suffix); end
fr = asNum(trial.rfFrameRate);
framesShown = asNum(trial.rfFramesShown);
fc = S.params.frameCount;

pos = S.moviePos{k}(:);
n = numel(pos);
onF = S.onsetFrame{k}(:);
offF = min(onF + fc, framesShown);
started = onF < framesShown;
complete = onF + fc <= framesShown;

if isempty(frameTimes)
    onset = stimOnTime + onF/fr;
    offset = stimOnTime + offF/fr;
else
    frameTimes = frameTimes(:); nft = numel(frameTimes);
    onset = frameTimes(min(onF, nft-1) + 1);
    offset = nan(n,1); ok = offF < nft;
    offset(ok) = frameTimes(offF(ok)+1);
    offset(~ok) = frameTimes(end) + 1/fr;
end

T = table((1:n)', pos, S.posX(pos)', S.posY(pos)', S.moviePass{k}(:), onF, onset, offset, complete, ...
    'VariableNames',{'flash','pos','x','y','pass','onsetFrame','onset','offset','complete'});
T = T(started,:);
end

function v = asNum(v)
if ischar(v) || isstring(v), v = str2num(char(v)); end %#ok<ST2NM>
v = double(v(:)');
end
