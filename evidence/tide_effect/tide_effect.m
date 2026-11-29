% tide_effect.m -- one-day position difference between the zero-tide and the tide-free J2 (EGM2008), 6 orbits.
% Run with the package folder on the path (in GNU Octave also BrouwerLyddane/tests/octave). Octave script (printf).
o1 = bl_options('source', 'sympy');                    % default: tide-free
o2 = bl_options('source', 'sympy', 'tide', 'zero');    % zero-tide
printf('J2 tide-free %.12e  zero-tide %.12e  rel diff %.3e\n', o1.J2, o2.J2, (o2.J2-o1.J2)/o1.J2);
d2r = pi/180;
orb = {'LEO', [6878.137 0.001 51.6]; 'SSO', [7078.137 0.001 98.2]; 'LEOe', [7378.137 0.05 40]; ...
       'GNSS', [26560 0.01 55]; 'GTO', [24396 0.7283 7]; 'GEO', [42164 0.0002 0.05]};
for k = 1:size(orb, 1)
  m0 = [orb{k,2}(1) orb{k,2}(2) orb{k,2}(3)*d2r 0.3 1.1 0.4];
  t = linspace(0, 86400, 1441)';
  [~, r1] = bl_propagate(m0, t, o1); [~, r2] = bl_propagate(m0, t, o2);
  d = sqrt(sum((r1 - r2).^2, 2));
  printf('%-5s 1 day: max |dr| = %8.3f m, at 1 day %8.3f m\n', orb{k,1}, 1000*max(d), 1000*d(end));
end
