classdef CommunityUtils
    %COMMUNITYUTILS Utilidades comunes a los 4 metodos de deteccion de
    %comunidades (community_hierarchical.m, community_louvain_simple.m,
    %community_louvain_multilayer.m, community_leiden.m):
    %
    %   - ventaneo temporal (sliding window)
    %   - matriz de similitud por ventana (correlacion, igual AuxFuncLouv.ArmaB)
    %   - metricas de post-analisis: tamanos de comunidad por tiempo y
    %     modularidad (equivalentes a calcularTamanosComunidadesPorTiempo.m /
    %     calcularModularidades.m)
    %   - guardado/lectura de particiones en el mismo formato .mat que
    %     Pipeline/python/community_utils.py
    %
    %   Convencion de "Particion": matriz entera (N palabras x T ventanas),
    %   Particion(i,t) = indice de comunidad (1..k) de la palabra i en la
    %   ventana t -- mismo layout que SS(...).todo(...).Particion en el
    %   LouvainCluster.m original.

    methods (Static)

        function frames = SlidingFrames(nYears, ancho, salto)
            %SLIDINGFRAMES Indices (1-based) de inicio de cada ventana
            %temporal de `ancho` anios, separadas por `salto` anios --
            %mismo criterio que `frames = 1:salto:(size(OSC,2)-ancho)` en
            %LouvainCluster.m.
            if ancho >= nYears
                frames = 1;
            else
                frames = 1:salto:(nYears - ancho);
            end
        end

        function simmat = SimilarityWindow(window)
            %SIMILARITYWINDOW Matriz de similitud (correlacion desplazada a
            %[0,2], diagonal en 0) de una ventana (T_ventana x N palabras)
            %-- igual a la matriz de correlacion usada en
            %AuxFuncLouv.ArmaB/HaceLouvainCorrDist antes de restar el
            %termino de modularidad.
            %   OJO nombres: el output NO se llama `corr` a proposito, para
            %   no tapar la funcion corr() de MATLAB dentro de este archivo.
            c = corr(window);              % builtin corr(): matriz de correlacion (N x N)
            c = (c + c') / 2;               % fuerza simetria exacta (ruido de punto flotante)
            c(isnan(c)) = 0;
            c = c + 1;                      % desplazo a [0,2]
            c = c - diag(diag(c));          % diagonal en 0
            simmat = c;
        end

        function sizes = CommunitySizesOverTime(partition)
            %COMMUNITYSIZESOVERTIME Identico a calcularTamanosComunidadesPorTiempo.m.
            [~, t] = size(partition);
            ncoms = max(partition(:));
            sizes = zeros(ncoms, t);
            for tt = 1:t
                for c = 1:ncoms
                    sizes(c, tt) = sum(partition(:, tt) == c);
                end
            end
        end

        function q = ModularitySeries(partition, series, frames, ancho)
            %MODULARITYSERIES Modularidad Q(t) de la particion en cada
            %ventana -- identico a calcularModularidades.m.
            [n, t] = size(partition);
            q = zeros(1, t);
            for tt = 1:min(t, length(frames))
                f = frames(tt);
                window = series(:, f:min(f+ancho, size(series,2)))';
                corrmat = CommunityUtils.SimilarityWindow(window);
                k = sum(corrmat, 1);
                m = sum(k);
                if m == 0; continue; end
                labels = partition(:, tt);
                acc = 0;
                for i = 1:n
                    same = labels == labels(i);
                    acc = acc + sum(corrmat(i, same) - k(i) * k(same) / m);
                end
                q(tt) = acc / m;
            end
        end

        function sizes = RankSize(partition, tIndex)
            %RANKSIZE Tamanos de comunidad en la ventana `tIndex` (por
            %defecto la ultima), ordenados de mayor a menor.
            if nargin < 2; tIndex = size(partition, 2); end
            allSizes = CommunityUtils.CommunitySizesOverTime(partition);
            sizes = sort(allSizes(:, tIndex), 'descend');
        end

        function SavePartition(path, base, method, partition, years, frames, params)
            %SAVEPARTITION Guarda una particion de comunidades. `params`
            %(struct, opcional) tipicamente incluye ancho, salto, gamma,
            %omega (multicapa), cutoff (jerarquico).
            if nargin < 7; params = struct(); end
            PARTITION.base = base;
            PARTITION.method = method;
            PARTITION.Particion = double(partition);
            PARTITION.years = double(years(:)');
            PARTITION.frames = double(frames(:)');
            fn = fieldnames(params);
            for i = 1:length(fn)
                PARTITION.(fn{i}) = params.(fn{i});
            end
            save(path, 'PARTITION', '-v7');
        end

        function PARTITION = LoadPartition(path)
            %LOADPARTITION Carga una particion guardada con SavePartition
            %(o con community_utils.save_partition de Python).
            S = load(path, 'PARTITION');
            PARTITION = S.PARTITION;
        end

        function [words, years, series, labelsTrue] = MakeSyntheticSeries(nWords, nYears, nTrueComs, seedVal)
            %MAKESYNTHETICSERIES Genera series correladas en grupos, para
            %probar los 4 metodos sin depender de datos reales. Mismo
            %generador que community_utils.make_synthetic_series de Python
            %(no bit-identico, pero mismo esquema).
            if nargin < 1; nWords = 30; end
            if nargin < 2; nYears = 120; end
            if nargin < 3; nTrueComs = 3; end
            if nargin < 4; seedVal = 0; end
            rng(seedVal);
            t = linspace(0, 4*pi, nYears);
            labelsTrue = randi(nTrueComs, nWords, 1);
            series = zeros(nWords, nYears);
            for c = 1:nTrueComs
                phase = pi * rand();
                freq = 0.5 + 0.3 * (c - 1);
                baseSignal = sin(freq * t + phase);
                idx = find(labelsTrue == c);
                for i = idx'
                    series(i, :) = baseSignal + 0.2 * randn(1, nYears);
                end
            end
            words = arrayfun(@(i) sprintf('word%d', i), 1:nWords, 'UniformOutput', false)';
            years = 1900 + (0:nYears-1);
        end

    end
end
