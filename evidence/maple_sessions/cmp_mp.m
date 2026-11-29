rand('seed',1); randn('seed',1); N = 20000;
a = 1.02 + 6*rand(N,1); e = 0.95*rand(N,1); I = pi*rand(N,1);
c = cos(I); sI = sin(I); eta = sqrt(1-e.^2); beta = 1./(1+eta);
T = randn(N,1); Tc = randn(N,1); Tcp = randn(N,1); f = 2*pi*rand(N,1); g = 2*pi*rand(N,1); phi = f - 2*pi*rand(N,1);
J2 = 1.0826e-3; J3 = -2.53e-6; J4 = -1.62e-6; J5 = -2.3e-7;
names = {'lp_dI','lp_de','lp_dz','lp_edl','lp_sdh','lpp_dI','lpp_de','lpp_dz','lpp_edl','lpp_sdh','sec_dsg','sec_dsh','sec_dsl','sp_dI','sp_da','sp_de','sp_dz','sp_edl','sp_sdh'};
worst = 0;
for k = 1:numel(names)
  n = names{k};
  switch n(1:find(n=='_',1)-1)
    case 'lp',  args = {a,e,c,eta,sI,beta,T,g,J2,J3,J4,J5};
    case 'lpp', args = {a,e,c,eta,sI,beta,Tc,Tcp,g,J2,J3,J4,J5};
    case 'sec', args = {a,e,c,eta,J2,J4};
    case 'sp',  args = {a,e,c,eta,sI,beta,f,g,phi,J2};
  end
  y6 = feval(['r6_mp_' n], args{:}); y8 = feval(['r8_mp_' n], args{:});
  if isscalar(y6), y6 = y6*ones(N,1); end; if isscalar(y8), y8 = y8*ones(N,1); end
  d = abs(y6 - y8); sc = max(abs(y6), abs(y8));
  r = max(d ./ max(sc, realmin)); ra = max(d)/max(sc);
  same = isequal(y6, y8);
  printf('%-8s identical values: %d   max |d|/|y| (pointwise) %.2e   max|d|/max|y| %.2e   finite %d\n', n, same, r, ra, all(isfinite([y6;y8])));
  worst = max(worst, ra);
end
printf('worst max|d|/max|y| = %.2e (eps = %.2e)\n', worst, eps);
