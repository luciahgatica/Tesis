%% community_louvain_simple.m
% Louvain "simple": cada ventana temporal se resuelve de forma
% INDEPENDIENTE (sin acoplar comunidades entre ventanas consecutivas). Es
% la variante a la que el usuario paso en algun momento desde el multicapa
% (equivalente a AuxFuncLouv.HaceLouvainCorrDist / LoadFunc.HaceLouvainPar
% del repo original), en contraste con community_louvain_multilayer.m.
%
% Usa el toolbox externo GenLouvain (iterated_genlouvain), que NO viene
% incluido en este repo: https://github.com/GenLouvain/GenLouvain
% Editar cfg.genlouvain_dir en config_paths.m si no esta en
% Sustantivos/Multicapa/GenLouvain.
%
% Correr la seccion "main" con datos reales, o "demo" (datos sinteticos)
% para verificar que el script anda (requiere igual GenLouvain en el path).

%% main

clear all %#ok<CLALL>
cfg = config_paths();
RequireGenLouvain(cfg);

base  = 'Spanish';
field = 'smoothed';    % 'trend' | 'smoothed' | 'freqrel'
ancho = 75;              % ventana temporal (anios)
salto = 15;              % paso entre ventanas (anios)
gamma = 1.18;            % resolucion

TIMELINE = TimelineBuilder.LoadTimeline(fullfile(cfg.timelines_dir, sprintf('TIMELINE_%s.mat', base)));
series = TIMELINE.(field);
series = series ./ max(abs(series), [], 2);

frames = CommunityUtils.SlidingFrames(size(series, 2), ancho, salto);
Particion = LouvainSlidingWindow(series, frames, ancho, gamma);

outPath = fullfile(cfg.partitions_dir, sprintf('Partition_%s_louvain_simple.mat', base));
params = struct('ancho', ancho, 'salto', salto, 'gamma', gamma);
CommunityUtils.SavePartition(outPath, base, 'louvain_simple', Particion, TIMELINE.years, frames, params);
fprintf('Guardado %s (%d palabras x %d ventanas, %d comunidades max)\n', ...
    outPath, size(Particion,1), size(Particion,2), max(Particion(:)));

%% demo (datos sinteticos, no requiere TIMELINE_*.mat)

clear all %#ok<CLALL>
cfg = config_paths();
RequireGenLouvain(cfg);
[words, years, series, labelsTrue] = CommunityUtils.MakeSyntheticSeries(30, 120, 3, 0); %#ok<ASGLU>
frames = CommunityUtils.SlidingFrames(length(years), 60, 20);
Particion = LouvainSlidingWindow(series, frames, 60, 1.0);
sizes = CommunityUtils.CommunitySizesOverTime(Particion);
fprintf('[demo] ventanas: %d, comunidades max: %d (esperado ~3)\n', length(frames), max(Particion(:)));
disp('[demo] tamanos por ventana:'); disp(sizes)
assert(isequal(size(Particion), [size(series,1) length(frames)]));
fprintf('community_louvain_simple: demo OK\n');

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
        error('community_louvain:NoGenLouvain', ...
            ['No se encontro iterated_genlouvain. Descarga GenLouvain ' ...
             '(https://github.com/GenLouvain/GenLouvain) y actualiza ' ...
             'cfg.genlouvain_dir en config_paths.m (actual: %s)'], cfg.genlouvain_dir);
    end
end

function Particion = LouvainSlidingWindow(series, frames, ancho, gamma)
%LOUVAINSLIDINGWINDOW Louvain independiente en cada ventana temporal.
%Devuelve Particion (N palabras x T ventanas).
    n = size(series, 1);
    Particion = zeros(n, length(frames));
    for ti = 1:length(frames)
        f = frames(ti);
        window = series(:, f:min(f+ancho, size(series,2)))';
        simmat = CommunityUtils.SimilarityWindow(window);
        B = ModularityMatrix(simmat, gamma);
        [S, ~, ~] = iterated_genlouvain(B, 10000, 0, 0);
        Particion(:, ti) = S;
    end
end

function B = ModularityMatrix(simmat, gamma)
%MODULARITYMATRIX Matriz de modularidad de una sola capa (funcion anonima,
%formato que espera iterated_genlouvain) -- equivalente a
%AuxFuncLouv.ArmaB_corr / LoadFunc.ArmaB_par.
    k = sum(simmat, 2);
    twom = sum(k);
    B = @(i) full(simmat(:, i) - gamma * (k * k(i)) / twom);
end
