%% community_leiden.m
% Metodo EXTRA (no estaba en el repo original, se agrega a pedido):
% deteccion de comunidades con el algoritmo de Leiden (Traag, Waltman & van
% Eck, 2019), por ventana temporal (mismo esquema que
% community_louvain_simple.m, sin acople entre capas). Leiden corrige un
% defecto conocido de Louvain: puede producir comunidades internamente
% desconectadas; Leiden garantiza que toda comunidad devuelta es un
% subgrafo conexo.
%
% No hay implementacion nativa de Leiden en MATLAB ni en GenLouvain, asi
% que este script es un WRAPPER DELGADO: arma los parametros y llama a
% Pipeline/python/community_leiden.py (python-igraph + leidenalg) via
% system(), y despues recarga el resultado -- mismo esquema de Partition
% .mat que CommunityUtils.SavePartition/LoadPartition, asi que el resultado
% se integra igual que el de los otros 3 metodos. Requiere tener el
% entorno de Pipeline/python/requirements.txt instalado (ver
% cfg.python_exe en config_paths.m si "python" no esta en el PATH).

%% main

clear all %#ok<CLALL>
cfg = config_paths();

base  = 'Spanish';
field = 'smoothed';   % 'trend' | 'smoothed' | 'freqrel'
ancho = 75;
salto = 15;
gamma = 1.18;

timelinePath = fullfile(cfg.timelines_dir, sprintf('TIMELINE_%s.mat', base));
outPath = fullfile(cfg.partitions_dir, sprintf('Partition_%s_leiden.mat', base));

Particion = RunLeiden(cfg, timelinePath, field, ancho, salto, gamma, outPath);
fprintf('Guardado %s (%d palabras x %d ventanas, %d comunidades max)\n', ...
    outPath, size(Particion,1), size(Particion,2), max(Particion(:)));

%% demo (delega directamente al autotest de community_leiden.py con datos sinteticos)

clear all %#ok<CLALL>
cfg = config_paths();
script = fullfile(cfg.python_dir, 'community_leiden.py');
cmd = sprintf('"%s" "%s" --demo', cfg.python_exe, script);
fprintf('Corriendo: %s\n', cmd);
status = system(cmd);
if status ~= 0
    error('community_leiden:PythonFailed', ...
        ['El demo de community_leiden.py fallo (status=%d). Revisa que el entorno de ' ...
         'Pipeline/python/requirements.txt este instalado (numpy, scipy, python-igraph, leidenalg).'], status);
end
fprintf('community_leiden (wrapper matlab): demo OK (delegado a python)\n');

%% ------------------------------------------------------------------------

function Particion = RunLeiden(cfg, timelinePath, field, ancho, salto, gamma, outPath)
%RUNLEIDEN Arma la llamada de linea de comandos a community_leiden.py
%(mismo contrato --timeline/--field/--ancho/--salto/--gamma/--out que el
%resto de los scripts community_*.py) y recarga el resultado.
    script = fullfile(cfg.python_dir, 'community_leiden.py');
    cmd = sprintf(['"%s" "%s" --timeline "%s" --field %s --ancho %d --salto %d ' ...
        '--gamma %g --out "%s"'], ...
        cfg.python_exe, script, timelinePath, field, ancho, salto, gamma, outPath);
    fprintf('Corriendo: %s\n', cmd);
    status = system(cmd);
    if status ~= 0
        error('community_leiden:PythonFailed', ...
            ['community_leiden.py fallo (status=%d). Revisa que el entorno de ' ...
             'Pipeline/python/requirements.txt este instalado.'], status);
    end
    PARTITION = CommunityUtils.LoadPartition(outPath);
    Particion = PARTITION.Particion;
end
