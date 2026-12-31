function S = rfMovieSchedule(p)
%RFMOVIESCHEDULE  The exact flash schedule of a set of pre-made RF mapping movies.
%
%   S = rfMovieSchedule(p)
%
%   This one function is used in three places so they always agree:
%     - makeRFmovies.m        (display computer) draws the movies from it
%     - ex_activeFixation_rfMovie.m (control computer) plays movie k and
%                             checks the display has the matching file
%     - getRFmovieFlashes.m   (analysis) turns a trial's logged movie index
%                             into the time and position of every flash
%   It uses no MATLAB random number generator: the order comes from a small
%   built-in generator seeded by rfSeed, so the same parameters give the
%   same movies on any computer and any MATLAB version. That is why the data
%   file only needs the parameters and each trial's movie index.
%
%   p fields (same names as the XML <params> of rfMapping_movie.xml):
%     rfXpos, rfYpos   grid x and y positions, pixels from screen center,
%                      +y is up. Every x is crossed with every y.
%     rfDotRad         dot radius, pixels
%     rfColor          dot color [R G B] (0-255)
%     bgColor          background [R G B] (must match the stimulus bgColor)
%     frameCount       display frames each flash stays on (>=1)
%     isiFrames        blank frames between flashes (default 0)
%     flashesPerMovie  flashes in each movie
%     nRepeats         how many times every position is shown over the set
%     rfSeed           seed for the order (default 1)
%     rfPixScale       screen pixels per movie pixel (default 1 = exact)
%     screenSize       [width height] in pixels (default [1920 1080])
%
%   ORDER: the set is one long sequence of nRepeats passes; each pass shows
%   every position once in a shuffled order, and the same position is never
%   shown twice in a row (also across pass boundaries). The sequence is cut
%   into movies of flashesPerMovie flashes, so movie 1 starts with pass 1.
%   If flashesPerMovie = number of positions, each movie is exactly one
%   pass (every position once). Only the last movie can be shorter, when
%   nRepeats*positions is not a multiple of flashesPerMovie.
%
%   POSITIONS: position index i = ix + (iy-1)*numel(rfXpos), i.e. x varies
%   fastest. S.posX(i), S.posY(i) give its center.
%
%   TIMING (display frames after the movie's first frame, which is the frame
%   STIM_ON / the photodiode's white flash marks): flash j of a movie starts
%   on frame (j-1)*(frameCount+isiFrames) and lasts frameCount frames.
%
%   S fields:
%     name          folder name of the set (movies are <name>/movie<k>.mat)
%     posX, posY    position centers (1 x nPos)
%     nPos, nMovies
%     moviePos{k}   position index of each flash of movie k, in display order
%     moviePass{k}  pass number of each flash of movie k
%     nFlash(k)     flashes in movie k
%     onsetFrame{k} start frame of each flash of movie k
%     totalFrames(k) display frames movie k lasts
%     dwell         display frames per movie frame (stim_movie 'dwell')
%     numframes(k)  movie frames in movie k (stim_movie 'numframes')
%     flashMovFrame{k} movie frame (1-based) where each flash starts
%     movW, movH    movie size in movie pixels
%     dstW, dstH    drawn size in screen pixels (= mov size * rfPixScale)
%     centerx, centery  movie center offset for stim_movie (pixels, +y up)
%     rect          [left top right bottom] screen pixels covered
%     posRow, posCol  movie pixel (row, col) at each dot's center
%
% COPY: the task runs Ex_matt/ex_control/rfMovieSchedule.m; this nevutils
% copy is for analysis. Keep the two identical, or old recordings will
% decode to the wrong flash order.
%
% 2026/12/21 KKN - created

p = fillDefaults(p);

xs = round(p.rfXpos(:)'); ys = round(p.rfYpos(:)');
[X, Y] = ndgrid(xs, ys);             % x varies fastest in X(:)
S.posX = X(:)'; S.posY = Y(:)';
S.nPos = numel(S.posX);
fc = p.frameCount; isi = p.isiFrames; n = p.flashesPerMovie;
r = p.rfDotRad; s = p.rfPixScale;

%% order
state = mod(p.rfSeed*2654435761 + 12345, 2^32);
seq = zeros(1, p.nRepeats*S.nPos); pass = seq;
for rep = 1:p.nRepeats
    perm = 1:S.nPos;
    for i = S.nPos:-1:2                       % Fisher-Yates shuffle
        [u, state] = lcg(state);
        j = floor(u*i) + 1;
        perm([i j]) = perm([j i]);
    end
    if rep > 1 && S.nPos > 1 && perm(1) == seq((rep-1)*S.nPos)
        [u, state] = lcg(state);               % no back-to-back repeat
        j = floor(u*(S.nPos-1)) + 2;
        perm([1 j]) = perm([j 1]);
    end
    idx = (rep-1)*S.nPos + (1:S.nPos);
    seq(idx) = perm; pass(idx) = rep;
end
S.nMovies = ceil(numel(seq)/n);
S.moviePos = cell(1,S.nMovies); S.moviePass = S.moviePos;
S.onsetFrame = S.moviePos; S.flashMovFrame = S.moviePos;
S.nFlash = zeros(1,S.nMovies); S.totalFrames = S.nFlash; S.numframes = S.nFlash;

%% movie frame layout: dwell = gcd(frameCount, isiFrames)
if isi == 0, S.dwell = fc; else, S.dwell = gcd(fc, isi); end
onMov = fc/S.dwell; offMov = isi/S.dwell;      % movie frames per flash / gap
for k = 1:S.nMovies
    idx = (k-1)*n + 1 : min(k*n, numel(seq));
    S.moviePos{k} = seq(idx);
    S.moviePass{k} = pass(idx);
    nf = numel(idx);
    S.nFlash(k) = nf;
    S.onsetFrame{k} = (0:nf-1)*(fc+isi);
    S.totalFrames(k) = nf*fc + (nf-1)*isi;
    S.flashMovFrame{k} = (0:nf-1)*(onMov+offMov) + 1;
    S.numframes(k) = nf*onMov + (nf-1)*offMov;
end

%% geometry: smallest even-sized rectangle covering every dot
W = p.screenSize(1); H = p.screenSize(2);
cxs = W/2 + xs; cys = H/2 - ys;                % dot centers, screen pixels
L = floor(min(cxs) - r); R = ceil(max(cxs) + r);
T = floor(min(cys) - r); B = ceil(max(cys) + r);
S.movW = 2*ceil((R-L)/(2*s)); S.movH = 2*ceil((B-T)/(2*s));
S.dstW = S.movW*s; S.dstH = S.movH*s;
L = L - floor((S.dstW-(R-L))/2);               % pad evenly around the dots
T = T - floor((S.dstH-(B-T))/2);
S.rect = [L T L+S.dstW T+S.dstH];
S.centerx = L + S.dstW/2 - W/2;
S.centery = H/2 - (T + S.dstH/2);
if L < 1 || T < 1 || S.rect(3) > W-1 || S.rect(4) > H-1
    m = sprintf(['The dots reach the screen edge: they would cover x %d to %d and y %d to %d ' ...
        '(screen pixels, top-left is 0,0) of a %dx%d screen. Keep a 1 px border: ' ...
        'shrink the grid or the dot radius.'], S.rect([1 3 2 4]), W, H);
    error('rfMovieSchedule:offScreen', '%s', m);
end
% movie pixel that holds each dot's center
cx = W/2 + S.posX; cy = H/2 - S.posY;
S.posCol = floor((cx - L)/s) + 1;
S.posRow = floor((cy - T)/s) + 1;

S.name = setName(p, xs, ys);
S.params = p;
end

function [u, state] = lcg(state)
% 32-bit linear congruential generator, exact in double precision
state = mod(1664525*state + 1013904223, 2^32);
u = state / 2^32;
end

function p = fillDefaults(p)
d = struct('rfColor',[255 255 255],'bgColor',[0 0 0],'isiFrames',0,'rfSeed',1, ...
    'rfPixScale',1,'screenSize',[1920 1080]);
f = fieldnames(d);
for i = 1:numel(f)
    if ~isfield(p,f{i}) || isempty(p.(f{i})), p.(f{i}) = d.(f{i}); end
end
req = {'rfXpos','rfYpos','rfDotRad','frameCount','flashesPerMovie','nRepeats'};
for i = 1:numel(req)
    assert(isfield(p,req{i}) && ~isempty(p.(req{i})), 'rfMovieSchedule: missing parameter %s', req{i});
end
num = {'rfXpos','rfYpos','rfDotRad','rfColor','bgColor','frameCount','isiFrames', ...
    'flashesPerMovie','nRepeats','rfSeed','rfPixScale','screenSize'};
for i = 1:numel(num)
    v = p.(num{i});
    if ischar(v), v = str2num(v); end %#ok<ST2NM> % e.g. bgColor="0 0 0" from the XML
    p.(num{i}) = double(v(:)');
end
if numel(p.rfColor) == 1, p.rfColor = p.rfColor*[1 1 1]; end
if numel(p.bgColor) == 1, p.bgColor = p.bgColor*[1 1 1]; end
p.rfColor = round(p.rfColor); p.bgColor = round(p.bgColor);
p.rfDotRad = round(p.rfDotRad);
assert(numel(p.rfDotRad)==1, 'rfMovieSchedule: rfDotRad must be one number');
p.frameCount = round(p.frameCount); p.isiFrames = round(p.isiFrames);
assert(p.frameCount >= 1 && p.isiFrames >= 0, 'rfMovieSchedule: frameCount >= 1 and isiFrames >= 0');
assert(p.flashesPerMovie >= 1 && p.nRepeats >= 1, 'rfMovieSchedule: flashesPerMovie and nRepeats must be >= 1');
assert(p.rfSeed >= 0 && p.rfSeed < 1e6 && p.rfSeed == round(p.rfSeed), 'rfMovieSchedule: rfSeed must be a whole number 0-999999');
assert(p.rfPixScale >= 1 && p.rfPixScale == round(p.rfPixScale), 'rfMovieSchedule: rfPixScale must be a whole number >= 1');
assert(any(p.rfColor ~= p.bgColor), 'rfMovieSchedule: rfColor is the same as bgColor');
end

function name = setName(p, xs, ys)
% folder name built from every parameter that changes the movies
name = sprintf('rfmov_x%s_y%s_r%d_c%s_bg%s_fc%d_isi%d_n%d_rep%d_seed%d', ...
    listStr(xs), listStr(ys), p.rfDotRad, rgbStr(p.rfColor), rgbStr(p.bgColor), ...
    p.frameCount, p.isiFrames, p.flashesPerMovie, p.nRepeats, p.rfSeed);
if p.rfPixScale ~= 1, name = sprintf('%s_px%d', name, p.rfPixScale); end
if any(p.screenSize ~= [1920 1080]), name = sprintf('%s_scr%dx%d', name, p.screenSize); end
end

function str = listStr(v)
% -448:128:448 -> "-448to448by128"; one value -> "100"; irregular -> "<n>pts<checksum>"
if numel(v) == 1
    str = sprintf('%d', v);
elseif all(diff(v) == v(2)-v(1)) && v(2) ~= v(1)
    str = sprintf('%dto%dby%d', v(1), v(end), v(2)-v(1));
else
    str = sprintf('%dpts%05d', numel(v), mod(sum((v+5000).*(1:numel(v))*7919), 99991));
end
end

function str = rgbStr(c)
if all(c == c(1)), str = sprintf('%d', c(1)); else, str = sprintf('%d-%d-%d', c); end
end
