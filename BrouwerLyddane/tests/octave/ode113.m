function varargout = ode113(f, t, y0, opt)
% Octave shim for MATLAB ode113 (pre-test only): ode45 (Dormand-Prince) with the same tolerances
[varargout{1:nargout}] = ode45(f, t, y0, opt);
end
