function opt = bl_options(varargin)
%BL_OPTIONS  Options of the Brouwer-Lyddane functions (defaults, then name/value overrides).
%   opt = bl_options()                      defaults: the classical Brouwer-Lyddane theory, EGM2008 zonals
%   opt = bl_options('J5', 0, 'critical', 'phipps', 'retrograde', 'mirror')
%   opt = bl_options('tide', 'zero')        EGM2008 J2 in the zero-tide system (see tide below)
%   Names and text values may be char ('phipps') or MATLAB strings ("phipps").
%
%   Field        Default            Meaning
%   mu           398600.4415        GM [km^3/s^2] (EGM2008)
%   re           6378.1363          equatorial radius [km] (EGM2008)
%   J2..J5       EGM2008 values     unnormalised zonal coefficients J_n = -sqrt(2n+1)*Cbar_n0, computed here
%                                   from the fully normalised Cbar_n0 of EGM2008 (tide-free system) exactly as
%                                   printed in the coefficient file (ICGEM's EGM2008.gfc, header tide_system
%                                   tide_free; test T9.0 reads the shipped excerpt in ../data):
%                                   Cbar_20 = -0.484165143790815e-3, Cbar_30 = 0.957161207093473e-6,
%                                   Cbar_40 = 0.539965866638991e-6, Cbar_50 = 0.686702913736681e-7; in double
%                                   (printed %.17g) J2 = 1.0826261738522227e-3, J3 = -2.5324105185677225e-6,
%                                   J4 = -1.6198975999169731e-6, J5 = -2.2775359073083618e-7
%   tide         'free'             tide system of the EGM2008 J2. Applied by bl_options when it builds the
%                                   structure; it is not a field of opt, so a saved opt does not record it
%                                   (compare opt.J2 with bl_options('tide','zero').J2 to tell).
%                                   'free': tide-free, Cbar_20 as printed in the coefficient file (above).
%                                   'zero': zero-tide, Cbar_20 - 4.1736e-9 = -0.484169317390815e-3, the
%                                   difference given for EGM2008 in the IERS Conventions 2010, Sec. 6.2.2.
%                                   The zero-tide J2 includes the permanent tidal deformation of the Earth, which
%                                   a satellite feels and which a propagator without a tide model should
%                                   therefore include: physically 'zero' is the better value. The default is
%                                   'free' because it is the value of the published coefficient file, so the
%                                   default constants are those a user reads in that file. The difference is
%                                   small: J2 larger by 8.6e-6 relative; at the same mean elements 4 to 7 m after
%                                   one day in LEO, 0.05 m in GNSS, 0.17 m in GEO, about 0.2 % of the theory's
%                                   own one-day error in LEO (README). J3..J5 are the same in both systems.
%                                   Giving tide and J2 together is an error (bl_options:tide).
%   critical     'brouwer'          'brouwer': Brouwer's divisor 1/(1-5cos^2 i), as in the classical theory; error
%                                   inside the band |1-5cos^2 i| < crit_tol, warning for |1-5cos^2 i| < 0.2.
%                                   'phipps': the package's own canonical variant of Phipps' regularisation:
%                                   T2 = (1-exp(-100x^2))/x (x = 1-5cos^2 i) replaces 1/x in the resonant part of
%                                   the long-period generating function, and the corrections are derived from
%                                   that generator exactly (with dT2/dc). It changes the results only for
%                                   55.4-73.8 and 106.2-124.6 deg. It is NOT the same map as Orekit's Phipps
%                                   option, which puts T2 into the printed correction formulas: at equal mean
%                                   elements the two differ by up to 3.4 km (a 7000 km, e 0.01), 35 km (8000 km,
%                                   0.15) and 331 km (26600 km, 0.74) at 63.43 deg (worst of 200 angle sets),
%                                   with comparable accuracy against a numerical truth. Mean elements computed
%                                   with 'phipps' in that range cannot be exchanged with Orekit's (README, "The
%                                   Phipps option").
%   crit_tol     0.05               half-width of the forbidden band |1-5cos^2 i| < crit_tol for critical = 'brouwer'
%                                   (0.05 = 62.7 to 64.2 deg and 115.8 to 117.3 deg). For what Brouwer's divisor
%                                   costs near the band, see the README table "One-day accuracy near the critical
%                                   inclination".
%   retrograde   'classical'        'classical': Lyddane's formulas as they are, as in the classical theory. They
%                                   are singular at i = 180 deg: warning above 175 deg, error above 179 deg.
%                                   'mirror': for i > 90 deg the computation runs on the mirror orbit (pi - i,
%                                   -raan), which Lyddane (1963) recommends; continuous at 90 deg, regular at
%                                   180 deg. The two branches differ at O(J2^2). Use 'mirror' for any orbit
%                                   above about 175 deg.
%   source       'auto'             coefficient functions: 'maple' (private/mp_*.m, generated by the Maple
%                                   worksheets), 'sympy' (private/sy_*.m), 'auto' = maple if all 19 are present,
%                                   else sympy
%   tol          1e-13              osc -> mean: converged when the update is at most tol (relative in a);
%                                   0 < tol <= 1e-6. See bl_osc2mean for info.status
%   maxit        200                osc -> mean: maximum number of fixed-point iterations (3 to 12 are usual;
%                                   e of 0.99 and above near perigee can need up to about 150)
%   onfail       'error'            osc -> mean, row that cannot be solved: 'error' stops the whole call;
%                                   'flag' returns NaN for that row, info.status = 2 and the reason in
%                                   info.message, and carries on with the other rows (useful for batches).
%                                   Only errors about a row (identifiers BrouwerLyddane:*) are flagged; an
%                                   error in the options or the installation always stops the call.
%
%   The fields are validated here and again by every function that uses them, also when the structure was
%   edited after bl_options (error bl_options:value): mu, re > 0; J2 nonzero (the long-period terms contain
%   J3/J2, J4/J2, J5/J2); J3..J5 finite; 0 < tol <= 1e-6; maxit a positive integer; 0 < crit_tol < 1; no
%   unknown (for example misspelt) field.
%
%   See also BL_MEAN2OSC, BL_OSC2MEAN, BL_PROPAGATE.
Cbar = [-0.484165143790815e-3, 0.957161207093473e-6, 0.539965866638991e-6, 0.686702913736681e-7];  % EGM2008, n = 2..5
dC20_zero = -4.1736e-9;                  % zero-tide minus tide-free Cbar_20 of EGM2008 (IERS Conventions 2010, 6.2.2)
J = -sqrt([5 7 9 11]).*Cbar;             % J_n = -sqrt(2n+1) Cbar_n0 (tide-free, as in the coefficient file)
opt = struct('mu', 398600.4415, 're', 6378.1363, ...
             'J2', J(1), 'J3', J(2), 'J4', J(3), 'J5', J(4), ...
             'critical', 'brouwer', 'crit_tol', 0.05, 'retrograde', 'classical', 'source', 'auto', ...
             'tol', 1e-13, 'maxit', 200, 'onfail', 'error');
if mod(numel(varargin), 2) ~= 0
    error('bl_options:args', 'Options must be given as name/value pairs.');
end
for k = 1:numel(varargin)                % MATLAB string scalars ("phipps") -> char
    if isa(varargin{k}, 'string') && isscalar(varargin{k}), varargin{k} = char(varargin{k}); end
end
for k = 1:2:numel(varargin)
    if ~(ischar(varargin{k}) && size(varargin{k}, 1) == 1)
        error('bl_options:args', 'Option names must be text (argument %d is a %s).', k, class(varargin{k}));
    end
end
istide = false(1, numel(varargin));      % 'tide' is handled here, before the fields
for k = 1:2:numel(varargin)
    istide(k) = strcmp(varargin{k}, 'tide');
end
if any(istide)
    tide = varargin{find(istide, 1, 'last') + 1};
    if ~(ischar(tide) && any(strcmp(tide, {'free', 'zero'})))
        error('bl_options:tide', 'tide must be ''free'' (tide-free, the default) or ''zero'' (zero-tide).');
    end
    if any(strcmp(varargin(1:2:end), 'J2'))
        error('bl_options:tide', 'Give either tide or J2, not both (tide selects the EGM2008 J2).');
    end
    if strcmp(tide, 'zero')
        opt.J2 = -sqrt(5)*(Cbar(1) + dC20_zero);
    end
    varargin(istide | [false, istide(1:end-1)]) = [];
end
for k = 1:2:numel(varargin)
    name = varargin{k};
    if ~isfield(opt, name)
        error('bl_options:unknown', 'Unknown option ''%s''.', name);
    end
    opt.(name) = varargin{k+1};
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
opt = bl_check_options(opt);             % numeric fields: mu, re > 0, J2 ~= 0, finite J3..J5, tol, maxit, crit_tol
end
