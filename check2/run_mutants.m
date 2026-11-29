function ok = run_mutants(ids)
%RUN_MUTANTS  Mutation test of check 2: run bl_check2 on deliberately broken copies of the package.
%   >> cd check2                    % the folder check2 of the release
%   >> run_mutants                  % all nine mutants M1..M9 (MATLAB: a few minutes; Octave: many hours)
%   >> run_mutants({'M5', 'M9'})    % only these
%
%   Each mutant is a copy of the package (folders BrouwerLyddane and check2) in a new folder under tempdir, with
%   one deliberate defect in a first-order term of the sympy-generated functions (private/sy_*.m); the Maple
%   functions mp_*.m are deleted from the copy, and bl_check2('sympy') runs on the copy. The package itself is
%   never modified. A correct check 2 must FAIL on every mutant.
%
%   Mutant  defect (first order)                                                         files changed
%   M1      short-period delta a 1 % too large (y = 1.01*y at the end)                    sy_sp_da
%   M2      J3 part of the long-period delta e with the wrong sign (J3 = -J3 at the top)   sy_lp_de
%   M3      short-period delta z (z = l + g + h) 1 % too large                            sy_sp_dz
%   M4      J3 part of all long-period terms with the wrong sign (a J3/C30 sign mix-up)   the 10 sy_lp_*, sy_lpp_*
%   M5      as M4, but only in the Phipps forms (used for 55.4-73.8 and 106.2-124.6 deg with 'phipps')   the 5 sy_lpp_*
%   M6      J5 part of all long-period terms with the wrong sign                          the 10 sy_lp_*, sy_lpp_*
%   M7      J5 part of all long-period terms 1.5 times too large                          the 10 sy_lp_*, sy_lpp_*
%   M8      J4 part of all long-period terms with the wrong sign                          the 10 sy_lp_*, sy_lpp_*
%   M9      J2^2 part of all long-period terms with the wrong sign: y(J) - 2 y(J3=J4=J5=0) the 10 sy_lp_*, sy_lpp_*
%
%   Output: one line per mutant with the result and the failing items with their values, and the folder
%   mutation/runs_<date>/ with the full log of each mutant (M1_log.txt, ...) and the summary (summary.txt).
%   ok is true when every mutant run ends with CHECK 2 FAILED (the expected result).
%   The expected failing items are listed in SUCCESS_CONDITIONS.md, section "Mutation tests".
all_ids = {'M1', 'M2', 'M3', 'M4', 'M5', 'M6', 'M7', 'M8', 'M9'};
if nargin < 1 || isempty(ids), ids = all_ids; end
if ischar(ids), ids = {ids}; end
here = fileparts(mfilename('fullpath'));
pkg = fullfile(fileparts(here), 'BrouwerLyddane');
if exist(fullfile(pkg, 'bl_mean2osc.m'), 'file') ~= 2
    error('run_mutants:package', 'Package folder not found: %s (put check2 next to BrouwerLyddane).', pkg);
end
c = fix(clock); stamp = sprintf('%04d-%02d-%02d_%02d%02d', c(1:5));
outdir = fullfile(here, 'mutation', ['runs_' stamp]);
if ~exist(outdir, 'dir'), mkdir(outdir); end
work = fullfile(tempdir, ['bl_mutants_' stamp]);
if ~exist(work, 'dir'), mkdir(work); end
lp = {'sy_lp_de', 'sy_lp_edl', 'sy_lp_dI', 'sy_lp_sdh', 'sy_lp_dz'};
lpp = {'sy_lpp_de', 'sy_lpp_edl', 'sy_lpp_dI', 'sy_lpp_sdh', 'sy_lpp_dz'};
here0 = pwd; path0 = path;
restore = onCleanup(@() back(here0, path0));
res = cell(numel(ids), 1); allfail = true;
for m = 1:numel(ids)
    id = ids{m};
    switch id
        case 'M1', files = {'sy_sp_da'};  kind = 'scale';
        case 'M2', files = {'sy_lp_de'};  kind = 'J3';
        case 'M3', files = {'sy_sp_dz'};  kind = 'scale';
        case 'M4', files = [lp lpp];      kind = 'J3';
        case 'M5', files = lpp;           kind = 'J3';
        case 'M6', files = [lp lpp];      kind = 'J5';
        case 'M7', files = [lp lpp];      kind = 'J5x';
        case 'M8', files = [lp lpp];      kind = 'J4';
        case 'M9', files = [lp lpp];      kind = 'J2sq';
        otherwise, error('run_mutants:id', 'Unknown mutant %s (M1..M9).', id);
    end
    root = fullfile(work, id);
    mkdir(root);
    copyfile(pkg, fullfile(root, 'BrouwerLyddane'));
    mkdir(fullfile(root, 'check2'));
    copyfile(fullfile(here, 'bl_check2.m'), fullfile(root, 'check2'));
    priv = fullfile(root, 'BrouwerLyddane', 'private');
    mp = dir(fullfile(priv, 'mp_*.m'));
    for j = 1:numel(mp), delete(fullfile(priv, mp(j).name)); end
    for j = 1:numel(files), mutate(fullfile(priv, [files{j} '.m']), kind, id); end
    fprintf('==== %s (%s, %d file(s)) in %s\n', id, kind, numel(files), root);
    cd(fullfile(root, 'check2'));
    t0 = tic;
    try
        okm = bl_check2('sympy');
        msg = '';
    catch err
        okm = true; msg = ['ERROR: ' err.message];   % a crash is not the expected FAILED verdict
    end
    path(path0); cd(here0);
    lg = dir(fullfile(root, 'check2', 'check2_log_sympy_*.txt'));
    fails = '';
    if ~isempty(lg)
        copyfile(fullfile(root, 'check2', lg(end).name), fullfile(outdir, [id '_log.txt']));
        fails = failing_items(fullfile(root, 'check2', lg(end).name));
    end
    if okm
        verdict = 'PASSED (not expected)';
    else
        verdict = 'FAILED (expected)';
    end
    if ~isempty(msg), verdict = msg; end
    allfail = allfail && ~okm && isempty(msg);
    res{m} = sprintf('%-3s %-22s %5.0f s   failing items: %s', id, verdict, toc(t0), fails);
    fprintf('%s\n', res{m});
end
ok = allfail;
fid = fopen(fullfile(outdir, 'summary.txt'), 'w');
fprintf(fid, 'run_mutants, %s, MATLAB/Octave %s, %s\n', stamp, version, computer);
fprintf(fid, '%s\n', res{:});
if ok
    fprintf(fid, 'every mutant FAILED check 2, as expected\n');
else
    fprintf(fid, 'NOT every mutant failed check 2 -- see above\n');
end
fclose(fid);
fprintf('\nsummary:\n'); fprintf('%s\n', res{:});
if ok
    fprintf('every mutant FAILED check 2, as expected (logs and summary in %s)\n', outdir);
else
    fprintf('NOT every mutant failed check 2 (logs and summary in %s)\n', outdir);
end
end

function back(d, p)
path(p); cd(d);
end

function mutate(f, kind, id)
% one deliberate defect in a generated function file (a function line, two comment lines, the body, 'end')
L = regexp(fileread(f), '\r?\n', 'split');
if isempty(L{end}), L(end) = []; end
tag = ['   % MUTANT ' id];
switch kind
    case 'scale'                         % before the final 'end'
        k = find(strcmp(strtrim(L), 'end'), 1, 'last');
        L = [L(1:k-1), {['y = 1.01*y;' tag]}, L(k:end)];
    case {'J3', 'J4', 'J5', 'J5x'}       % after the header (function line and two comment lines)
        switch kind
            case 'J3', ln = 'J3 = -J3;';
            case 'J4', ln = 'J4 = -J4;';
            case 'J5', ln = 'J5 = -J5;';
            case 'J5x', ln = 'J5 = 1.5*J5;';
        end
        L = [L(1:3), {[ln tag]}, L(4:end)];
    case 'J2sq'                          % y(J) - 2 y(J3 = J4 = J5 = 0), through one recursive call with a flag
        hdr = L{1};
        name = regexp(hdr, 'function y = (\w+)\((.*)\)', 'tokens', 'once');
        args = strtrim(strsplit(name{2}, ','));
        n = numel(args);
        L{1} = sprintf('function y = %s(%s, mutflag)', name{1}, name{2});
        a0 = args; a0(n-2:n) = {'0', '0', '0'};
        blk = {sprintf('if nargin < %d%s: the J2^2 part (J3 = J4 = J5 = 0) with the wrong sign', n + 1, tag), ...
               sprintf('    y = %s(%s, 1) - 2*%s(%s, 1);', name{1}, strjoin(args, ', '), name{1}, strjoin(a0, ', ')), ...
               '    return', 'end'};
        L = [L(1:3), blk, L(4:end)];
end
fid = fopen(f, 'w');
fprintf(fid, '%s\n', L{:});
fclose(fid);
end

function s = failing_items(logf)
% 'P2.6 1.03, P3.1 0.98' from the item lines of a check 2 log
L = regexp(fileread(logf), '\r?\n', 'split');
s = {};
for k = 1:numel(L)
    tk = regexp(L{k}, '^(P\d\.\d)\s.*\s(\S+)\s+\S+\s+FAIL\s*$', 'tokens', 'once');
    if ~isempty(tk), s{end+1} = sprintf('%s %s', tk{1}, tk{2}); end %#ok<AGROW>
end
if isempty(s), s = 'none'; else, s = strjoin(s, ', '); end
end
