function setup_paths(geopdes_phd_dir)
%
% Add the MATLAB folders of the repository to the path. The solvers rely on
% GeoPDEs, the NURBS toolbox and the repository geopdes_phd; optionally, the
% folder of geopdes_phd is given and its own setup_paths is called, for instance
%
%   setup_paths('C:\git_repos\geopdes_phd')
%
% Without arguments, GeoPDEs, the NURBS toolbox and geopdes_phd must already
% be in the path.

    repo = fileparts(mfilename('fullpath'));

    if nargin > 0 && ~isempty(geopdes_phd_dir)
        run(fullfile(geopdes_phd_dir, 'setup_paths.m'));
    end

    addpath(fullfile(repo, 'solvers'), fullfile(repo, 'utils'));

    if ~exist('mp_geo_load', 'file') || ~exist('sp_derham_mp', 'file')
        warning('setup_paths: GeoPDEs or geopdes_phd are not in the path');
    end

end
