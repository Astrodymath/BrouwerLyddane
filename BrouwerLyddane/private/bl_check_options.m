function opt = bl_check_options(opt)
%BL_CHECK_OPTIONS  Validate an options structure before it is used (it may have been edited after bl_options).
%   opt = bl_check_options(opt) returns the structure with the text fields as char (MATLAB strings such as
%   "phipps" are accepted and converted). Error identifiers: bl_options:value for the numeric fields and the
%   field names, bl_options:critical, :retrograde, :onfail, :source for the text fields.
%   J2 must be nonzero: the long-period terms contain J3/J2, J4/J2 and J5/J2 (Brouwer's ordering takes J2 as the
%   main perturbation), so J2 = 0 is outside the theory.
if ~(isstruct(opt) && isscalar(opt))
    error('bl_options:value', 'Options must be a scalar structure (build it with bl_options).');
end
need = {'mu', 're', 'J2', 'J3', 'J4', 'J5', 'critical', 'crit_tol', 'retrograde', 'source', 'tol', 'maxit', 'onfail'};
miss = need(~isfield(opt, need));
if ~isempty(miss)
    error('bl_options:value', 'Options structure lacks field(s): %s (build it with bl_options).', strjoin(miss, ', '));
end
extra = setdiff(fieldnames(opt).', need);
if ~isempty(extra)
    error('bl_options:value', 'Options structure has unknown field(s): %s (misspelt? the fields are %s).', ...
          strjoin(extra, ', '), strjoin(need, ', '));
end
txt = {'critical', 'retrograde', 'onfail', 'source'};
for k = 1:numel(txt)                     % MATLAB string scalars ("phipps") -> char
    if isa(opt.(txt{k}), 'string') && isscalar(opt.(txt{k})), opt.(txt{k}) = char(opt.(txt{k})); end
end
isnum = @(x) isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x);
if ~(isnum(opt.mu) && opt.mu > 0), error('bl_options:value', 'mu must be a positive finite scalar.'); end
if ~(isnum(opt.re) && opt.re > 0), error('bl_options:value', 're must be a positive finite scalar.'); end
if ~(isnum(opt.J2) && opt.J2 ~= 0)
    error('bl_options:value', 'J2 must be a nonzero finite scalar (the theory divides by J2).');
end
if ~(isnum(opt.J3) && isnum(opt.J4) && isnum(opt.J5)), error('bl_options:value', 'J3, J4, J5 must be finite scalars.'); end
if ~(isnum(opt.crit_tol) && opt.crit_tol > 0 && opt.crit_tol < 1)
    error('bl_options:value', 'crit_tol must be in (0, 1).');
end
if ~(isnum(opt.tol) && opt.tol > 0 && opt.tol <= 1e-6)
    % the first residual of bl_osc2mean is O(J2) ~ 1e-3: a larger tol would accept the osculating elements as mean
    error('bl_options:value', 'tol must be a scalar in (0, 1e-6].');
end
if ~(isnum(opt.maxit) && opt.maxit >= 1 && opt.maxit == fix(opt.maxit))
    error('bl_options:value', 'maxit must be a positive integer.');
end
if ~(ischar(opt.critical) && any(strcmp(opt.critical, {'brouwer', 'phipps'})))
    error('bl_options:critical', 'critical must be ''brouwer'' or ''phipps''.');
end
if ~(ischar(opt.retrograde) && any(strcmp(opt.retrograde, {'classical', 'mirror'})))
    error('bl_options:retrograde', 'retrograde must be ''classical'' or ''mirror''.');
end
if ~(ischar(opt.onfail) && any(strcmp(opt.onfail, {'error', 'flag'})))
    error('bl_options:onfail', 'onfail must be ''error'' or ''flag''.');
end
if ~(ischar(opt.source) && any(strcmp(opt.source, {'auto', 'maple', 'sympy'})))
    error('bl_options:source', 'source must be ''auto'', ''maple'' or ''sympy''.');
end
end
