%% community_hierarchical.m
% Deteccion de comunidades por clustering jerarquico aglomerativo sobre las
% series de palabras de una base TIMELINE_<Base>.mat.
%
% Version prolijizada/documentada de lo que hacen AnalisisComsTrends.m
% (particion global, una sola serie completa) y ExtraigoWord.m (particion
% por ventana deslizante), con exactamente la misma metrica/linkage:
%
%   distancia = 1 - correlacion     (pdist(...,'correlation'))
%   linkage   = 'average'
%   corte     = por distancia, cutoff fijo (cluster(...,'Cutoff',cutoff,'Criterion','distance'))
%
% Requiere Statistics and Machine Learning Toolbox (pdist/linkage/cluster).
%
% Correr la seccion "main" con datos reales, o la seccion "demo" (datos
% sinteticos, no requiere TIMELINE_*.mat) para verificar que el script anda.

%% main

clear all %#ok<CLALL>
cfg = config_paths();

base    = 'Spanish';
field   = 'trend';          % 'trend' | 'smoothed' | 'freqrel'
sliding = true;              % false = una unica particion global
ancho   = 199;                % ventana (anios), solo si sliding=true
salto   = 15;                 % paso entre ventanas (anios), solo si sliding=true
cutoff  = 0.045;              % 0.045 para trend, ~0.5 para oscilacion (ver ExtraigoWord.m)

TIMELINE = TimelineBuilder.LoadTimeline(fullfile(cfg.timelines_dir, sprintf('TIMELINE_%s.mat', base)));
series = TIMELINE.(field);
series = series ./ max(abs(series), [], 2);   % normalizo cada palabra, igual que LouvainCluster.m

if sliding
    frames = CommunityUtils.SlidingFrames(size(series, 2), ancho, salto);
    n = size(series, 1);
    Particion = zeros(n, length(frames));
    for ti = 1:length(frames)
        f = frames(ti);
        window = series(:, f:min(f+ancho, size(series,2)));
        Particion(:, ti) = HierarchicalCommunities(window, cutoff);
    end
    params = struct('ancho', ancho, 'salto', salto, 'cutoff', cutoff);
else
    frames = 1;
    Particion = HierarchicalCommunities(series, cutoff);
    params = struct('cutoff', cutoff);
end

outPath = fullfile(cfg.partitions_dir, sprintf('Partition_%s_hierarchical.mat', base));
CommunityUtils.SavePartition(outPath, base, 'hierarchical', Particion, TIMELINE.years, frames, params);
fprintf('Guardado %s (%d palabras x %d ventanas, %d comunidades max)\n', ...
    outPath, size(Particion,1), size(Particion,2), max(Particion(:)));

%% demo (datos sinteticos, no requiere TIMELINE_*.mat)

clear all %#ok<CLALL>
[words, years, series, labelsTrue] = CommunityUtils.MakeSyntheticSeries(30, 120, 3, 0); %#ok<ASGLU>
cutoff = 0.6;
partGlobal = HierarchicalCommunities(series, cutoff);
frames = CommunityUtils.SlidingFrames(length(years), 60, 20);
n = size(series, 1);
partSliding = zeros(n, length(frames));
for ti = 1:length(frames)
    f = frames(ti);
    partSliding(:, ti) = HierarchicalCommunities(series(:, f:f+60-1), cutoff);
end
sizes = CommunityUtils.CommunitySizesOverTime(partSliding);
fprintf('[demo] comunidades globales encontradas: %d (esperado ~3)\n', max(partGlobal));
disp('[demo] tamanos por ventana:'); disp(sizes)
assert(size(partSliding, 1) == n && size(partSliding, 2) == length(frames));
fprintf('community_hierarchical: demo OK\n');

%% ------------------------------------------------------------------------

function labels = HierarchicalCommunities(series, cutoff)
%HIERARCHICALCOMMUNITIES Particion jerarquica de un conjunto de series
%(N palabras x T anios). Devuelve un vector (N,1) con el indice de
%comunidad (1..k) de cada palabra.
    n = size(series, 1);
    if n < 2
        labels = ones(n, 1);
        return
    end
    PD = pdist(series, 'correlation');
    PD(isnan(PD)) = 1;
    Z = linkage(PD, 'average');
    labels = cluster(Z, 'Cutoff', cutoff, 'Criterion', 'distance');
end
