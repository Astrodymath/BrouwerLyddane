function M = readmatrix(f)
% Octave shim for MATLAB readmatrix (numeric CSV; skips a header line if present)
fid = fopen(f); l = fgetl(fid); fclose(fid);
if any(isletter(strrep(lower(l), 'e', ''))), M = dlmread(f, ',', 1, 0); else, M = dlmread(f, ','); end
end
