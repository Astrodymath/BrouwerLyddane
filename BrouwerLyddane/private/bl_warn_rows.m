function bl_warn_rows(m, opt, rows)
%BL_WARN_ROWS  The per-call warnings of the package, issued once per call (not once per row) with the number of
%   rows concerned and the first of them. m: mean elements (N-by-6, valid rows only); rows: their row numbers in
%   the caller's input (default 1:N). Identifiers: BrouwerLyddane:nearCritical, :nearRetrograde, :perigee.
N = size(m, 1);
if N == 0, return, end
if nargin < 3, rows = (1:N).'; end
rows = rows(:);
i = m(:, 3); x = 1 - 5*cos(i).^2;
w = abs(x) < 0.2 & ~strcmp(opt.critical, 'phipps');
if any(w)
    k = find(w, 1);
    warning('BrouwerLyddane:nearCritical', ['%d of %d rows (first: row %d, mean i = %.4f deg) have |1-5cos^2 i| < 0.2 ' ...
        '(60.7-66.4 or 113.6-119.3 deg): Brouwer''s long-period terms are inaccurate there; consider ' ...
        'bl_options(''critical'',''phipps'').'], nnz(w), N, rows(k), i(k)*180/pi);
end
w = i > 175*pi/180 & ~strcmp(opt.retrograde, 'mirror');
if any(w)
    k = find(w, 1);
    warning('BrouwerLyddane:nearRetrograde', ['%d of %d rows (first: row %d, mean i = %.4f deg) are above 175 deg ' ...
        'with retrograde = ''classical'': the classical formulas are singular at 180 deg (error above 179 deg); ' ...
        'use bl_options(''retrograde'',''mirror'').'], nnz(w), N, rows(k), i(k)*180/pi);
end
w = m(:, 1).*(1 - m(:, 2)) <= opt.re;
if any(w)
    k = find(w, 1);
    warning('BrouwerLyddane:perigee', ['%d of %d rows (first: row %d, mean perigee radius %.1f km) have the mean ' ...
        'perigee at or below the reference radius re = %.4f km.'], nnz(w), N, rows(k), m(k, 1)*(1 - m(k, 2)), opt.re);
end
end
