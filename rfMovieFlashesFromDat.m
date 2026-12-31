function [F, info] = rfMovieFlashesFromDat(dat, varargin)
%RFMOVIEFLASHESFROMDAT  Time and position of every RF flash in a recorded
%   rfMapping_movie session, one row per flash shown.
%
%   [F, info] = rfMovieFlashesFromDat(dat)
%   [F, info] = rfMovieFlashesFromDat(dat, 'USE_DIODE', false)
%
%   dat : trial struct array from nhp-data-pipeline format_datTrials (one
%         element per trial, NEV clock). Fields used:
%           text        ascii the task sent during the trial (condition
%                       struct + the end-of-trial rfMovie struct)
%           trialcodes  [chan code time(s)] digital codes
%           time        [trialStart trialEnd] (s)
%           diode       photodiode, sampled from trial start (1 kHz by default)
%           params.block  session params (bgColor, screenDistance, pixPerCM)
%         The pipeline's session table (convert_smithDat_mayoTbl output)
%         works too: then the movie start comes from its STIM1_ON (or
%         STIM_ON) column, to the nearest ms, and F.trial indexes its rows.
%         Ex's own data file works too: pass the allCodes cell array from
%         the Ex .mat file instead. Times are then from the control
%         computer's code log (no photodiode), so use it for checking
%         the task, and the NEV for analysis.
%
%   Options:
%     USE_DIODE  (true)  time each frame from the photodiode; false = use
%                        movie start + frame/rfFrameRate
%     DIODE_FS   (1000)  diode sampling rate in Hz (30000 if you pass raw ns5)
%
%   F : table, one row per flash that started, all trials stacked:
%     trial       index into dat
%     movie       movie index (suffix) that played
%     frameCount  display frames per flash of that movie's set (movie numbers
%                 repeat across sets when a session interleaves several)
%     flash       flash number within the movie (display order)
%     pos         grid position index (x varies fastest)
%     x, y        flash center, pixels from screen center (+y up)
%     xDeg, yDeg  same in degrees (NaN if screenDistance/pixPerCM unknown)
%     pass        pass through the grid this flash belongs to
%     onsetFrame  display frames after the movie's first frame
%     onset, offset  ms from trial start (same clock as the pipeline's
%                 trial codes); offset = first frame the dot is gone
%     complete    true if the flash played all frameCount frames
%     result      trial outcome code
%   info : struct array per trial: movie, stimOn (ms), framesShown,
%     timing ('diode' = start and end from the diode, 'diode-start' = only
%     the start, 'nominal' = STIM1_ON + frame rate, 'none' = no movie),
%     nDiodeEdges (2, 1 or 0), note
%
%   MOVIE START: the task marks the movie's start and end with STIM1_ON
%   (11) / STIM1_OFF (41), leaving STIM_ON / STIM_OFF free for the flashes
%   inside the movie. Recordings made before that change used STIM_ON
%   (10); the first STIM_ON is used only if a trial has no STIM1_ON.
%
%   Trials where the movie never started (IGNORED, broke fix before
%   the movie) give no rows. Uses getRFmovieFlashes.m and rfMovieSchedule.m
%   (both in nevutils).
%
%   PHOTODIODE: on the rig the diode reads as one pulse per movie: it
%   rises on the movie's first frame and falls when the last shown frame
%   ends. Frame k starts at rise + k*(fall-rise)/rfFramesShown, so the
%   times are pinned to the real screen at both ends, and a pulse longer
%   than rfFramesShown frames means dropped frames (noted in info.note).
%
% 2026/12/21 KKN - created

p = inputParser;
addParameter(p, 'USE_DIODE', true, @islogical);
addParameter(p, 'DIODE_FS', 1000, @isnumeric);
parse(p, varargin{:});
useDiode = p.Results.USE_DIODE;
fs = p.Results.DIODE_FS;

STIM1_ON = 11;   % movie start
STIM_ON = 10;    % movie start in recordings made before the switch
if istable(dat), dat = tableToDat(dat); end
if iscell(dat), dat = exAllCodesToDat(dat); useDiode = false; end
rows = {};
info = repmat(struct('movie',NaN,'stimOn',NaN,'framesShown',NaN, ...
    'timing','none','nDiodeEdges',0,'note',''), numel(dat), 1);

for n = 1:numel(dat)
    tp = parseText(dat(n).text);
    if ~isfield(tp, 'rfFramesShown'), continue; end   % movie never started
    bp = struct();
    if isfield(dat(n),'params') && isfield(dat(n).params,'block'), bp = dat(n).params.block; end
    trial = mergeStructs(bp, tp);

    codes = dat(n).trialcodes;
    on = codes(codes(:,2) == STIM1_ON, 3);
    if isempty(on), on = codes(codes(:,2) == STIM_ON, 3); end
    if isempty(on)
        info(n).note = 'rfFramesShown logged but no STIM1_ON (or STIM_ON) code';
        continue;
    end
    t0 = dat(n).time(1);
    stimOn = on(1) - t0;                               % s from trial start
    fr = trial.rfFrameRate;
    nShown = trial.rfFramesShown;

    if isfield(trial,'rfMovie'), k = trial.rfMovie; else, k = trial.suffix; end
    timing = 'nominal'; frameTimes = []; nEdge = 0; note = '';
    if useDiode && isfield(dat(n),'diode') && ~isempty(dat(n).diode)
        [frameTimes, nEdge, note] = diodeFrameTimes(double(dat(n).diode(:)'), fs, stimOn, nShown, 1/fr);
        if nEdge == 2, timing = 'diode'; elseif nEdge == 1, timing = 'diode-start'; end
    end

    T = getRFmovieFlashes(trial, stimOn, frameTimes);
    T.onset = T.onset*1000; T.offset = T.offset*1000;  % ms from trial start

    [xd, yd] = deal(nan(height(T),1));
    if isfield(trial,'screenDistance') && isfield(trial,'pixPerCM')
        xd = atand(T.x ./ trial.pixPerCM ./ trial.screenDistance);
        yd = atand(T.y ./ trial.pixPerCM ./ trial.screenDistance);
    end
    res = NaN;
    if isfield(dat(n),'result') && ~isempty(dat(n).result), res = double(dat(n).result(1)); end

    m = height(T);
    rows{end+1} = table(repmat(n,m,1), repmat(k,m,1), repmat(trial.frameCount,m,1), T.flash, T.pos, T.x, T.y, xd, yd, ...
        T.pass, T.onsetFrame, T.onset, T.offset, T.complete, repmat(res,m,1), ...
        'VariableNames', {'trial','movie','frameCount','flash','pos','x','y','xDeg','yDeg', ...
        'pass','onsetFrame','onset','offset','complete','result'}); %#ok<AGROW>

    info(n).movie = k; info(n).stimOn = stimOn*1000; info(n).framesShown = nShown;
    info(n).timing = timing; info(n).nDiodeEdges = nEdge; info(n).note = note;
end

if isempty(rows)
    F = table();
else
    F = vertcat(rows{:});
end
end

%% ------------------------------------------------------------------------
function [ft, nEdge, note] = diodeFrameTimes(x, fs, stimOn, nShown, ifi)
% Start time (s from trial start) of frames 0..nShown (nShown+1 values:
% the last is when the final shown frame ended), from the photodiode.
% On the rig the diode reads as one pulse for the whole movie: it goes up
% on the movie's first frame and back down when the last shown frame ends
% (checked on kendra_tester_0006: pulse = rfFramesShown frames to within
% 0.1 ms on every trial). Frame k starts at rise + k*(fall-rise)/nShown.
% nEdge = 2 (rise and fall), 1 (rise only) or 0.
ft = []; nEdge = 0; note = '';
i0 = max(1, round((stimOn - 0.03)*fs) + 1);
i1 = min(numel(x), round((stimOn + (nShown + 10)*ifi)*fs) + 1);
if i1 - i0 < 10, note = 'diode trace too short'; return; end
seg = x(i0:i1);
base = median(seg(1:max(1,round(0.015*fs))));           % dark before the movie
if median(seg) < base, seg = -seg; base = -base; end      % inverted photodiode
s = sort(seg);
top = s(max(1, round(0.98*numel(s))));
if top - base <= 0, note = 'no diode response'; return; end
thr = base + 0.5*(top - base);
up = find(seg >= thr);
if isempty(up), note = 'no diode response'; return; end
rise = crossTime(seg, up(1), thr);
if abs((rise - 1 + i0 - 1)/fs - stimOn) > 0.03
    note = sprintf('diode came on %.1f ms from the movie start code', 1000*((rise - 1 + i0 - 1)/fs - stimOn));
    return;
end
t0 = (rise - 1 + i0 - 1)/fs;
nEdge = 1;
last = up(end);
if last < numel(seg)
    fall = crossTime(seg, last + 1, thr);
    dur = (fall - rise)/fs;
    nFr = dur/ifi;
    if abs(nFr - nShown) <= 0.5
        nEdge = 2;
        ft = t0 + (0:nShown)'*(dur/nShown);
        return;
    elseif nFr > nShown + 0.5 && nFr < nShown + 10
        nEdge = 2;
        ft = t0 + (0:nShown)'*(dur/nShown);
        note = sprintf(['diode pulse lasted %.1f frames for %d frames shown: ' ...
            'about %d dropped frame(s); frame times spread evenly between start and end'], nFr, nShown, round(nFr - nShown));
        return;
    end
    note = sprintf('diode pulse lasted %.1f frames, expected %d; only its start used', nFr, nShown);
else
    note = 'diode still on at the end of the window; only its start used';
end
ft = t0 + (0:nShown)'*ifi;
end

function t = crossTime(seg, i, thr)
% sample index (fractional) where seg crosses thr between i-1 and i
if i < 2, t = i; return; end
a = seg(i-1); b = seg(i);
if b == a, t = i; else, t = (i-1) + (thr - a)/(b - a); end
end

function s = parseText(txt)
% "name=value;" pairs, as sendStruct writes them. Later values win.
s = struct();
if isempty(txt), return; end
parts = regexp(char(txt), ';', 'split');
for j = 1:numel(parts)
    k = strfind(parts{j}, '=');
    if isempty(k), continue; end
    lhs = strtrim(parts{j}(1:k(1)-1));
    rhs = parts{j}(k(1)+1:end);
    if ~isvarname(lhs), continue; end                    % skips cell entries like a{1}
    v = str2num(rhs); %#ok<ST2NM>
    if isempty(v) && ~isempty(strtrim(rhs)), v = rhs; end
    s.(lhs) = v;
end
end

function dat = tableToDat(tbl)
% session table rows -> dat elements. Everything is within-trial: event
% columns there are 1-based ms indices from trial start, so trial start
% is time 0 here (no session clock / time_sec needed).
dat = struct('text',{},'trialcodes',{},'time',{},'result',{},'params',{},'diode',{});
v = tbl.Properties.VariableNames;
for i = 1:height(tbl)
    tc = zeros(0,3);
    for c = {'STIM1_ON','STIM_ON'}
        if ~ismember(c{1}, v), continue; end
        x = tbl.(c{1})(i);
        if iscell(x), x = x{1}; end
        x = double(x(~isnan(x)));
        code = 11*strcmp(c{1},'STIM1_ON') + 10*strcmp(c{1},'STIM_ON');
        tc = [tc; zeros(numel(x),1) code*ones(numel(x),1) (x(:)-1)/1000]; %#ok<AGROW>
    end
    dat(i).text = tbl.text{i};
    dat(i).trialcodes = tc;
    dat(i).time = [0 NaN];
    dat(i).result = NaN;
    dat(i).params = tbl.params(i);
    if ismember('diode', v), dat(i).diode = tbl.diode{i}; end
end
end

function dat = exAllCodesToDat(allCodes)
% Ex .mat allCodes{t}.codes = [code time(s from START_TRIAL)]
dat = struct('text',{},'trialcodes',{},'time',{},'result',{},'params',{});
for t = 1:numel(allCodes)
    c = allCodes{t}.codes;
    dat(t).text = char(c(c(:,1) >= 256 & c(:,1) < 512, 1) - 256)';
    dc = c(c(:,1) < 256, :);
    dat(t).trialcodes = [zeros(size(dc,1),1) dc];
    dat(t).time = [0 max(c(:,2))];
    dat(t).result = allCodes{t}.trialResult;
    dat(t).params = struct('block', struct());
end
end

function a = mergeStructs(a, b)
f = fieldnames(b);
for i = 1:numel(f), a.(f{i}) = b.(f{i}); end
end
