function F = bl_functions(opt)
%BL_FUNCTIONS  Handles of the generated coefficient functions (Maple mp_*.m or sympy sy_*.m), cached.
% The pragma below tells MATLAB Compiler / toolbox packaging about the functions reached through str2func.
%#function sy_sp_da sy_sp_de sy_sp_edl sy_sp_dI sy_sp_sdh sy_sp_dz sy_lp_de sy_lp_edl sy_lp_dI sy_lp_sdh sy_lp_dz
%#function sy_lpp_de sy_lpp_edl sy_lpp_dI sy_lpp_sdh sy_lpp_dz sy_sec_dsl sy_sec_dsg sy_sec_dsh
persistent cache
if isempty(cache), cache = struct(); end
if isfield(cache, opt.source), F = cache.(opt.source); return, end
names = {'sp_da','sp_de','sp_edl','sp_dI','sp_sdh','sp_dz', ...
         'lp_de','lp_edl','lp_dI','lp_sdh','lp_dz', ...
         'lpp_de','lpp_edl','lpp_dI','lpp_sdh','lpp_dz', ...
         'sec_dsl','sec_dsg','sec_dsh'};
src = opt.source;
here = fileparts(mfilename('fullpath'));
if strcmp(src, 'auto')
    % Maple set only if all 19 functions are there (a partial set is never mixed or half used)
    nmp = sum(cellfun(@(n) exist(fullfile(here, ['mp_' n '.m']), 'file') == 2, names));
    if nmp == numel(names)
        src = 'maple';
    else
        src = 'sympy';
        if nmp > 0
            warning('BrouwerLyddane:incompleteMaple', ['Only %d of the %d Maple-generated functions mp_*.m are in %s: ' ...
                    'using the sympy-generated set. Run the Maple worksheets again, or delete the mp_*.m files.'], ...
                    nmp, numel(names), here);
        end
    end
end
prefix = 'sy_';
if strcmp(src, 'maple'), prefix = 'mp_'; end
F = struct('source', src);
for k = 1:numel(names)
    fn = [prefix names{k}];
    if exist(fullfile(here, [fn '.m']), 'file') ~= 2
        error('bl_functions:missing', 'Generated function %s.m not found in %s.', fn, here);
    end
    F.(names{k}) = str2func(fn);
end
cache.(opt.source) = F;
end
