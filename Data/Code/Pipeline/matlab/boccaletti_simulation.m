%% boccaletti_simulation.m
% Driver del modelo de Boccaletti et al. 2007 (red de Kuramoto con
% acoplamiento adaptativo, ver BoccalettiModel.m para las ecuaciones y la
% nota de implementacion). Simula la red y corre Louvain sobre los pesos
% de acoplamiento adaptados para poner a prueba el metodo de deteccion de
% comunidades sobre una red sintetica con estructura de comunidad conocida
% de antemano (ground truth).
%
% Requiere el toolbox externo GenLouvain (iterated_genlouvain), ver
% config_paths.m / RequireGenLouvain mas abajo.
%
% Correr la seccion "main" con tus propios parametros, o "demo" (red con 3
% comunidades plantadas) para verificar que el modelo + GenLouvain andan.

%% main

clear all %#ok<CLALL>
cfg = config_paths();
RequireGenLouvain(cfg);

% --- red sintetica: 3 comunidades plantadas de 20 nodos cada una ---
sizes = [20 20 20];
pIn = 0.5;    % probabilidad de arista DENTRO de una comunidad
pOut = 0.02;  % probabilidad de arista ENTRE comunidades
seedVal = 0;

[adjacency, labelsTrue] = BoccalettiModel.PlantedPartitionGraph(sizes, pIn, pOut, seedVal);

% --- parametros del modelo ---
width = 1.0;                                   % ancho de la distribucion de frecuencias naturales
lc = BoccalettiModel.CriticalCoupling(width);   % acoplamiento critico de campo medio
lam = 1.5 * lc;                                 % acoplamiento usado (multiplo de lc)
memWindow = 5.0;                                % ventana de memoria T de la adaptacion de pesos
t0 = 0; tfinal = 60; h = 0.05;                  % integracion RK4
gamma = 1.0;                                    % resolucion de Louvain

fprintf('lambda_c = %.3f (ancho=%.2f), uso lambda = %.3f\n', lc, width, lam);

result = BoccalettiModel.Simulate(adjacency, lam, memWindow, t0, tfinal, h, ...
    'Width', width, 'WeightRecomputeEvery', 5, 'Seed', seedVal);

fprintf('Parametro de orden global final: %.3f\n', result.OrderParameter(end));

labelsPred = BoccalettiModel.DetectCommunities(result.weights, gamma);
ri = BoccalettiModel.RandIndex(labelsTrue, labelsPred);
fprintf('Comunidades detectadas: %d - Rand Index vs. ground truth: %.3f\n', ...
    length(unique(labelsPred)), ri);

outPath = fullfile(cfg.data_dir, 'BoccalettiSim.mat');
save(outPath, 'result', 'adjacency', 'labelsTrue', 'labelsPred', 'sizes', 'pIn', 'pOut', 'lam', 'memWindow', 'gamma');
fprintf('Guardado %s\n', outPath);

%% demo (red con 3 comunidades plantadas, chequea que Louvain las recupere)

clear all %#ok<CLALL>
cfg = config_paths();
RequireGenLouvain(cfg);

[adjacency, labelsTrue] = BoccalettiModel.PlantedPartitionGraph([20 20 20], 0.5, 0.02, 0);
width = 1.0;
lc = BoccalettiModel.CriticalCoupling(width);
lam = 1.5 * lc;
fprintf('[demo] lambda_c=%.3f (ancho=%.2f), uso lambda=%.3f\n', lc, width, lam);

result = BoccalettiModel.Simulate(adjacency, lam, 5.0, 0, 60, 0.05, ...
    'Width', width, 'WeightRecomputeEvery', 5, 'Seed', 0);
fprintf('[demo] parametro de orden global final: %.3f\n', result.OrderParameter(end));

labelsPred = BoccalettiModel.DetectCommunities(result.weights, 1.0);
ri = BoccalettiModel.RandIndex(labelsTrue, labelsPred);
nComs = length(unique(labelsPred));
fprintf('[demo] comunidades detectadas: %d - Rand Index vs. ground truth: %.3f\n', nComs, ri);

assert(isequal(size(result.theta), [size(result.t, 1) size(adjacency, 1)]));
assert(result.OrderParameter(end) >= 0 && result.OrderParameter(end) <= 1);
assert(ri > 0.7, 'se esperaba que Louvain recupere bien la estructura plantada (Rand Index > 0.7)');
fprintf('boccaletti_simulation: demo OK\n');

%% ------------------------------------------------------------------------

function RequireGenLouvain(cfg)
%REQUIREGENLOUVAIN Agrega GenLouvain al path si hace falta y valida que
%iterated_genlouvain este disponible, con un mensaje de error util.
    if exist('iterated_genlouvain', 'file') ~= 2
        if isfolder(cfg.genlouvain_dir)
            addpath(genpath(cfg.genlouvain_dir));
        end
    end
    if exist('iterated_genlouvain', 'file') ~= 2
        error('boccaletti_simulation:NoGenLouvain', ...
            ['No se encontro iterated_genlouvain. Descarga GenLouvain ' ...
             '(https://github.com/GenLouvain/GenLouvain) y actualiza ' ...
             'cfg.genlouvain_dir en config_paths.m (actual: %s)'], cfg.genlouvain_dir);
    end
end
