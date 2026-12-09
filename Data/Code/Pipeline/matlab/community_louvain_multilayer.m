%% community_louvain_multilayer.m
% Louvain MULTICAPA (multilayer/multislice, Mucha et al. 2010): las
% ventanas temporales consecutivas se acoplan entre si con un peso `omega`,
% de forma que una misma palabra "prefiere" quedarse en la misma comunidad
% de una ventana a la siguiente (acople "ordinal": ventana s solo se acopla
% con s-1 y s+1). Version limpia/documentada de AuxFuncLouv.ArmaB del repo
% original, resuelta con el toolbox externo GenLouvain
% (https://github.com/GenLouvain/GenLouvain, no incluido en este repo --
% editar cfg.genlouvain_dir en config_paths.m si hace falta).
%
% Correr la seccion "main" con datos reales, o "demo" (datos sinteticos)
% para verificar que el script anda.

%% main

clear all %#ok<CLALL>
cfg = config_paths();
RequireGenLouvain(cfg);

base  = 'Spanish';
field = 'smoothed';    % 'trend' | 'smoothed' | 'freqrel'
ancho = 75;              % ventana temporal (anios)
salto = 15;              % paso entre ventanas (anios)
gamma = 1.18;            % resolucion
omega = 1.0;             % acople entre ventanas consecutivas -- OJO: compite con el
                         % grado intra-capa de cada nodo (escala con N palabras), ver demo

TIMELINE = TimelineBuilder.LoadTimeline(fullfile(cfg.timelines_dir, sprintf('TIMELINE_%s.mat', base)));
series = TIMELINE.(field);
series = series ./ max(abs(series), [], 2);

frames = CommunityUtils.SlidingFrames(size(series, 2), ancho, salto);
Particion = MultilayerLouvain(series, frames, ancho, gamma, omega);

outPath = fullfile(cfg.partitions_dir, sprintf('Partition_%s_louvain_multilayer.mat', base));
params = struct('ancho', ancho, 'salto', salto, 'gamma', gamma, 'omega', omega);
CommunityUtils.SavePartition(outPath, base, 'louvain_multilayer', Particion, TIMELINE.years, frames, params);
fprintf('Guardado %s (%d palabras x %d ventanas, %d comunidades max)\n', ...
    outPath, size(Particion,1), size(Particion,2), max(Particion(:)));

%% demo (datos sinteticos, no requiere TIMELINE_*.mat)

clear all %#ok<CLALL>
cfg = config_paths();
RequireGenLouvain(cfg);
[words, years, series, labelsTrue] = CommunityUtils.MakeSyntheticSeries(30, 120, 3, 0); %#ok<ASGLU>
frames = CommunityUtils.SlidingFrames(length(years), 60, 20);

% El acople omega compite con el grado intra-capa de cada nodo (que escala
% con N palabras): un omega chico frente a N es practicamente invisible.
% Lo que importa verificar es que subir omega aumenta la estabilidad
% temporal de las comunidades (evidencia de que el acople esta
% funcionando) -- el omega "correcto" se elige empiricamente, igual que gamma.
Part0 = MultilayerLouvain(series, frames, 60, 1.0, 0.0);
PartHi = MultilayerLouvain(series, frames, 60, 1.0, size(series,1));
stab0 = mean(mean(Part0(:,1:end-1) == Part0(:,2:end)));
stabHi = mean(mean(PartHi(:,1:end-1) == PartHi(:,2:end)));
fprintf('[demo] ventanas: %d, comunidades max (omega grande): %d\n', length(frames), max(PartHi(:)));
fprintf('[demo] estabilidad temporal sin acople (omega=0):      %.2f\n', stab0);
fprintf('[demo] estabilidad temporal con acople (omega grande): %.2f\n', stabHi);
assert(isequal(size(PartHi), [size(series,1) length(frames)]));
assert(stabHi > stab0, 'se esperaba que un omega grande aumente la estabilidad temporal');
fprintf('community_louvain_multilayer: demo OK\n');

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

function Particion = MultilayerLouvain(series, frames, ancho, gamma, omega)
%MULTILAYERLOUVAIN Louvain multicapa completo: arma la matriz de
%modularidad supra-adjacency (N*T x N*T) y corre iterated_genlouvain UNA
%sola vez sobre todo el supergrafo. Devuelve Particion (N palabras x T ventanas).
    B = MultilayerModularityMatrix(series, frames, ancho, gamma, omega);
    N = size(series, 1);
    T = length(frames);
    [S, ~, ~] = iterated_genlouvain(B, 10000, 0, 0);
    Particion = reshape(S, N, T);   % nodo (i,s) esta en la posicion i + (s-1)*N
end

function B = MultilayerModularityMatrix(series, frames, ancho, gamma, omega)
%MULTILAYERMODULARITYMATRIX Version limpia de AuxFuncLouv.ArmaB: matriz de
%modularidad multicapa (como funcion anonima, formato que espera
%iterated_genlouvain) con acople ORDINAL (capa s solo se acopla con s-1 y
%s+1) de peso `omega` entre la misma palabra en capas consecutivas.
    N = size(series, 1);
    T = length(frames);
    gammaVec = repmat(gamma, T, 1);

    ii = []; jj = []; vv = [];
    ki = []; kj = []; kv = [];
    for s = 1:T
        f = frames(s);
        window = series(:, f:min(f+ancho, size(series,2)))';
        simmat = CommunityUtils.SimilarityWindow(window);
        indx = (1:N)' + (s-1)*N;
        [i, j, v] = find(simmat);
        ii = [ii; indx(i)]; jj = [jj; indx(j)]; vv = [vv; v]; %#ok<AGROW>
        k = sum(simmat, 1); mm = sum(k);
        ki = [ki; indx]; kj = [kj; ones(N,1)*s]; kv = [kv; k(:)/mm]; %#ok<AGROW>
    end
    AA = sparse(ii, jj, vv, N*T, N*T);
    K = sparse(ki, kj, kv, N*T, T);
    kvec = full(sum(AA, 1));
    if T > 1 && omega ~= 0
        AA = AA + omega * spdiags(ones(N*T, 2), [-N, N], N*T, N*T);
    end
    B = @(i) AA(:, i) - gammaVec(ceil(i / (N + eps))) * K(:, ceil(i / (N + eps))) * kvec(i);
end
