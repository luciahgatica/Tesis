function cfg = config_paths()
%CONFIG_PATHS Configuracion de rutas del pipeline (Sustantivos/Code/Pipeline).
%
%   cfg = CONFIG_PATHS() devuelve un struct con los campos:
%     data_dir       - carpeta raiz de datos (Sustantivos/Data)
%     timelines_dir  - donde se guardan/leen TIMELINE_<Base>.mat
%     partitions_dir - donde se guardan/leen Partition_<Base>_<metodo>.mat
%     genlouvain_dir - carpeta del toolbox GenLouvain (iterated_genlouvain),
%                      https://github.com/GenLouvain/GenLouvain -- no viene
%                      incluido en el repo, hay que clonarlo aparte
%     python_exe     - ejecutable de python usado por community_leiden.m
%                      (necesita el entorno de Pipeline/python/requirements.txt)
%     python_dir     - carpeta Pipeline/python (scripts community_*.py)
%
%   Este es el UNICO lugar que hay que editar por maquina/usuario, en vez
%   del patron `[~,hostname]=system('hostname'); switch strtrim(hostname)...`
%   repetido en decenas de scripts del repo original (ver p.ej.
%   Corpus.m::GetDataDir, LouvainCluster.m, ArmarTIMELINE.m). Si te hace
%   falta una ruta distinta por maquina, la forma mas simple es agregar un
%   caso a la variable de entorno PIPELINE_DATA_DIR antes de abrir MATLAB en
%   vez de tocar este archivo.

    here = fileparts(mfilename('../../../../1-gramas'));   % .../Sustantivos/Code/Pipeline/matlab

    env_data_dir = getenv('PIPELINE_DATA_DIR');
    if ~isempty(env_data_dir)
        cfg.data_dir = env_data_dir;
    else
        cfg.data_dir = fullfile(here, '..', '..', '..', '..', '1-gramas');   % Sustantivos/Data
    end

    cfg.timelines_dir  = fullfile(cfg.data_dir, 'TIMELINES');
    cfg.partitions_dir = fullfile(cfg.data_dir, 'PARTITIONS');
    cfg.genlouvain_dir = fullfile(here, '..', '..', '..', 'Multicapa', 'GenLouvain');
    cfg.python_exe      = 'python';   % editar si python no esta en el PATH del sistema
    cfg.python_dir      = fullfile(here, '..', 'python');

    if ~isfolder(cfg.timelines_dir);  mkdir(cfg.timelines_dir);  end
    if ~isfolder(cfg.partitions_dir); mkdir(cfg.partitions_dir); end
end
