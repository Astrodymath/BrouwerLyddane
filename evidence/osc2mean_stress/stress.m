% stress.m -- stress test of bl_osc2mean: status 0/1/2 and the round-trip error osc -> mean -> osc on four sets of
% states. GNU Octave script (printf, rand('seed'), a function defined in the script). Run it with the package
% folder and BrouwerLyddane/tests/octave on the path:  addpath BrouwerLyddane; addpath BrouwerLyddane/tests/octave
warning('off', 'all');
function report(tag, X, opt)
  [m, info] = bl_osc2mean(X, opt);
  ok = info.status < 2;
  d = nan(size(X,1),1); dr = d;
  if any(ok)
    o2 = bl_mean2osc(m(ok,:), opt);
    [r1,~] = bl_coe2rv(o2, opt.mu); [r2,~] = bl_coe2rv(X(ok,:), opt.mu);
    d(ok) = vecnorm(r1 - r2, 2, 2); dr(ok) = d(ok)./vecnorm(r2, 2, 2);
  end
  printf('%s: %d states; status 0/1/2: %d/%d/%d; max it (status 0) %d, (status 1) %d\n', tag, size(X,1), ...
    sum(info.status==0), sum(info.status==1), sum(info.status==2), max([0; info.iterations(info.status==0)]), max([0; info.iterations(info.status==1)]));
  for s = 0:1
    w = info.status == s;
    if any(w), [mx, j] = max(dr.*w); jj = j; printf('   status %d: worst round trip %.2e rel (%.3g m) at e %.4f i %.1f, residual %.1e\n', s, mx, 1e3*d(jj), X(jj,2), X(jj,3)*180/pi, info.residual(jj)); end
  end
  if any(info.status == 2)
    u = unique(regexprep(info.message(info.status==2), '(Row|iteration) [0-9]+|[-+]?[0-9][-0-9.e+]*', '#'));
    for q = 1:min(4, numel(u)), printf('   status 2: %s\n', u{q}); end
    w = find(info.status == 2); printf('   status 2 rows: e in [%.3f %.3f], i in [%.1f %.1f]\n', min(X(w,2)), max(X(w,2)), min(X(w,3))*180/pi, max(X(w,3))*180/pi);
  end
end
% (1) R2's perigee grid
rows = [];
for e = [0.95 0.97 0.98 0.99 0.993 0.995 0.997]
  for ideg = 0:10:180
    for M = [0 1e-3 -1e-2 0.05]
      for rp = [6700 7000 8000]
        rows(end+1,:) = [rp/(1-e) e ideg*pi/180 0.3 1.1 M];
      end
    end
  end
end
report('R2 perigee grid, phipps/mirror', rows, bl_options('critical','phipps','retrograde','mirror','source','sympy','onfail','flag'));
report('R2 perigee grid, brouwer/mirror crit_tol 1e-6', rows, bl_options('critical','brouwer','retrograde','mirror','source','sympy','onfail','flag','crit_tol',1e-6));
% (2) R3's grid sweep
rp = 6378.137 + 300;
es = [0 1e-4 0.01 0.1 0.3 0.5 0.7 0.8 0.9 0.95 0.97 0.98 0.99 0.995 0.999];
incs = [0 10 28.5 51.6 60 62 65 70 90 98 110 120 150 170 178 180];
X = [];
for e = es, for i = incs, for k = 1:8, X(end+1,:) = [rp/(1-e) e deg2rad(i) 0.3 2*pi*k/8 2*pi*(k-1)/8 + 0.1]; end, end, end
report('R3 grid, default', X, bl_options('onfail','flag','source','sympy'));
report('R3 grid, phipps+mirror', X, bl_options('onfail','flag','critical','phipps','retrograde','mirror','source','sympy'));
% (3) random states, isotropic i
rand('seed', 7); randn('seed', 7);
N = 1500; X = zeros(N, 6);
for k = 1:N
  rpk = 6578 + 30000*rand(); e = 0.97*rand(); X(k,:) = [rpk/(1-e) e acos(1-2*rand()) 2*pi*rand() 2*pi*rand() 2*pi*rand()];
end
report('random 1500, default', X, bl_options('onfail','flag','source','sympy'));
report('random 1500, phipps+mirror', X, bl_options('onfail','flag','critical','phipps','retrograde','mirror','source','sympy'));
% (4) classical near 180: 175 to 179.5 deg at five orbits, 8 angle sets
X = [];
for a = [26600 22260 7000], for e = [0.7 0.01], for i = [175 177 178 178.5 179 179.5], for k = 1:8
  if a*(1-e) < 6600, continue, end
  X(end+1,:) = [a e deg2rad(i) 0.3 2*pi*k/8 2*pi*(k-1)/8 + 0.1];
end, end, end, end
report('near 180, classical', X, bl_options('onfail','flag','source','sympy'));
report('near 180, mirror', X, bl_options('onfail','flag','source','sympy','retrograde','mirror'));
