classdef BoccalettiModel
    %BOCCALETTIMODEL Red de osciladores de Kuramoto con ACOPLAMIENTO
    %ADAPTATIVO, del paper:
    %
    %   S. Boccaletti, M. Ivanchenko, V. Latora, A. Pluchino, A. Rapisarda,
    %   "Detecting complex network modularity by dynamical clustering",
    %   Phys. Rev. E 75, 045102(R) (2007). https://arxiv.org/abs/physics/0607179
    %
    %   Es el modelo al que el repo original de la tesis llama "Bocaletti"
    %   (AuxFuncBoc.m, Bocaletti*.m, BocalettiCluster*.m, RK4Bocaletti.m,
    %   KuramotoCluster.m) -- NO confundir con el otro modelo dinamico del
    %   repo (oscilador de Hopf/Stuart-Landau ajustado por palabra,
    %   fp_nouns*.m/PolarFun.m/LoadFunc.LotkaVolterra), que es un modelo
    %   DISTINTO y no esta cubierto por esta clase.
    %
    %   EL MODELO: cada nodo i es un oscilador de fase con frecuencia
    %   natural w_i:
    %
    %       dtheta_i/dt = w_i + lambda * sum_k p_ik(t) * sin(theta_k - theta_i)
    %
    %   El peso de acoplamiento p_ik(t) NO es fijo: se adapta con una regla
    %   Hebbiana de memoria T (ventana rectangular) segun cuanto se
    %   sincronizaron las fases i,k en el pasado reciente [t-T, t]:
    %
    %       I_ik(t) = promedio en [t-T,t] de exp(i*(theta_k(t')-theta_i(t')))
    %       p_ik(t) = |I_ik(t)| / sum_l |I_il(t)|      (normalizado por fila)
    %
    %   Con el tiempo los pesos se auto-organizan (altos entre nodos que se
    %   sincronizan seguido, bajos entre los que no) -- esa matriz es la que
    %   se usa para EXTRAER comunidades (Louvain, ver community_louvain_
    %   simple.m), y por eso el modelo sirve para poner a prueba el propio
    %   metodo de deteccion de comunidades sobre una red sintetica con
    %   estructura de comunidad conocida de antemano (ground truth).
    %
    %   NOTA DE IMPLEMENTACION: el codigo original (AuxFuncBoc.PesoPunto/
    %   IntPrimera/IntActualiza) integra I_ik(t) de forma INCREMENTAL (una
    %   ODE auxiliar) por eficiencia en simulaciones grandes. Aca se
    %   RECALCULA directamente el promedio sobre la ventana de historia
    %   guardada en cada paso -- mismo resultado en el limite estacionario,
    %   mas simple de leer y verificar, a costa de ser mas lento para
    %   simulaciones muy largas (ver 'WeightRecomputeEvery' en Simulate).
    %
    %   Ver boccaletti_simulation.m para el script driver (con seccion
    %   %% demo: red con 3 comunidades plantadas + deteccion via Louvain).

    methods (Static)

        function [adjacency, labels] = PlantedPartitionGraph(sizes, pIn, pOut, seedVal)
            %PLANTEDPARTITIONGRAPH Red sintetica de prueba con comunidades
            %"plantadas" (stochastic block model): length(sizes) comunidades,
            %la c-esima de tamano sizes(c), con probabilidad pIn de arista
            %DENTRO de una comunidad y pOut de arista ENTRE comunidades
            %distintas. Devuelve adjacency (N x N logical, simetrica, sin
            %diagonal) y labels (N x 1, indice de comunidad real 1-based).
            if nargin >= 4 && ~isempty(seedVal); rng(seedVal); end
            n = sum(sizes);
            labels = zeros(n, 1);
            idx = 1;
            for c = 1:length(sizes)
                labels(idx:idx+sizes(c)-1) = c;
                idx = idx + sizes(c);
            end
            sameCommunity = labels == labels';
            probs = pOut * ones(n) + (pIn - pOut) * sameCommunity;
            randMat = rand(n);
            adjacency = triu(randMat < probs, 1);
            adjacency = adjacency | adjacency';
        end

        function [adjacency, labels] = RandomKRegularGraph(n, k, seedVal)
            %RANDOMKREGULARGRAPH Red aleatoria SIN estructura de comunidad,
            %cada nodo con (aproximadamente) k vecinos -- modelo de
            %configuracion con descarte de auto-loops/aristas repetidas
            %(por eso "aproximadamente": algunos nodos pueden quedar con
            %algunos vecinos menos que k). Usada como caso "nulo"/control
            %(labels queda todo en 1, no hay comunidades reales).
            if nargin >= 3 && ~isempty(seedVal); rng(seedVal); end
            stubs = repelem(1:n, k);
            stubs = stubs(randperm(length(stubs)));
            m = floor(length(stubs) / 2);
            pairs = reshape(stubs(1:2*m), 2, m)';
            pairs = pairs(pairs(:, 1) ~= pairs(:, 2), :);
            pairs = unique(sort(pairs, 2), 'rows');
            adjacency = false(n);
            idxLin = sub2ind([n n], pairs(:, 1), pairs(:, 2));
            adjacency(idxLin) = true;
            adjacency = adjacency | adjacency';
            labels = ones(n, 1);
        end

        function wi = SampleNaturalFrequencies(n, width, centerVal, seedVal)
            %SAMPLENATURALFREQUENCIES Frecuencias naturales w_i, uniformes
            %en [centerVal-width/2, centerVal+width/2] -- equivalente a
            %AuxFuncBoc.DistFrec(...,'Constante').
            if nargin < 3 || isempty(centerVal); centerVal = 0; end
            if nargin >= 4 && ~isempty(seedVal); rng(seedVal); end
            wi = centerVal + width * (rand(n, 1) - 0.5);
        end

        function lc = CriticalCoupling(width)
            %CRITICALCOUPLING Acoplamiento critico de campo medio
            %lambda_c = 2*ancho/pi (formula de Kuramoto para una
            %distribucion uniforme de frecuencias naturales de ancho
            %`width`) -- referencia para elegir `lam` en Simulate() como
            %una fraccion/multiplo de este valor.
            lc = 2 * width / pi;
        end

        function dtheta = PhaseRHS(theta, adjacency, weights, wi, lam)
            %PHASERHS dtheta/dt de la ecuacion de Kuramoto con acoplamiento
            %pesado -- equivalente a AuxFuncBoc.FasePunto.
            diffmat = theta' - theta;   % diffmat(i,k) = theta_k - theta_i
            dtheta = wi + lam * sum(adjacency .* weights .* sin(diffmat), 2);
        end

        function weights = AdaptiveWeights(thetaHist, tHist, tNow, memWindow, adjacency)
            %ADAPTIVEWEIGHTS Recalcula los pesos adaptativos p_ik en base
            %al promedio de exp(i*(theta_k-theta_i)) en la ventana de
            %memoria [tNow-memWindow, tNow]. Ver nota de implementacion en
            %el encabezado de la clase.
            n = size(adjacency, 1);
            mask = tHist >= (tNow - memWindow);
            window = thetaHist(mask, :);   % (Tw x N)
            if size(window, 1) < 2
                deg = sum(adjacency, 2);
                deg(deg == 0) = 1;
                weights = adjacency ./ deg;
                return
            end
            iIk = zeros(n, n);
            for tt = 1:size(window, 1)
                diffmat = window(tt, :) - window(tt, :)';  % diffmat(i,k) = theta_k(t)-theta_i(t)
                iIk = iIk + exp(1i * diffmat);
            end
            iIk = iIk / size(window, 1);
            pTarget = abs(iIk) .* adjacency;
            rowSum = sum(pTarget, 2);
            rowSum(rowSum == 0) = 1;
            weights = pTarget ./ rowSum;
        end

        function result = Simulate(adjacency, lam, memWindow, t0, tfinal, h, varargin)
            %SIMULATE Corre la simulacion completa: integra la fase de los
            %N osciladores con RK4 de paso fijo h, recalculando los pesos
            %adaptativos cada 'WeightRecomputeEvery' pasos.
            %
            %   Parametros opcionales (nombre-valor): 'Wi' (frecuencias
            %   naturales, si no se pasa se muestrean con
            %   SampleNaturalFrequencies), 'Width' (1.0), 'Center' (0.0),
            %   'Theta0' (fase inicial, si no se pasa uniforme en [0,2pi)),
            %   'WeightRecomputeEvery' (1), 'Seed' ([]).
            %
            %   Devuelve un struct: t (Nsteps x 1), theta (Nsteps x N),
            %   OrderParameter (Nsteps x 1), weights (N x N, pesos
            %   adaptados al final de la simulacion), wi (N x 1).
            p = inputParser;
            addParameter(p, 'Wi', []);
            addParameter(p, 'Width', 1.0);
            addParameter(p, 'Center', 0.0);
            addParameter(p, 'Theta0', []);
            addParameter(p, 'WeightRecomputeEvery', 1);
            addParameter(p, 'Seed', []);
            parse(p, varargin{:});
            opt = p.Results;

            if ~isempty(opt.Seed); rng(opt.Seed); end
            n = size(adjacency, 1);
            wi = opt.Wi;
            if isempty(wi)
                wi = BoccalettiModel.SampleNaturalFrequencies(n, opt.Width, opt.Center);
            end
            theta0 = opt.Theta0;
            if isempty(theta0)
                theta0 = 2 * pi * rand(n, 1);
            end

            deg = sum(adjacency, 2);
            deg(deg == 0) = 1;
            weights = adjacency ./ deg;

            nSteps = round((tfinal - t0) / h) + 1;
            t = t0 + h * (0:nSteps-1)';
            thetaHist = zeros(nSteps, n);
            thetaHist(1, :) = theta0';
            theta = theta0;

            for i = 2:nSteps
                if mod(i - 2, opt.WeightRecomputeEvery) == 0
                    weights = BoccalettiModel.AdaptiveWeights(thetaHist(1:i-1, :), t(1:i-1), t(i-1), memWindow, adjacency);
                end
                s1 = BoccalettiModel.PhaseRHS(theta, adjacency, weights, wi, lam);
                s2 = BoccalettiModel.PhaseRHS(theta + h/2*s1, adjacency, weights, wi, lam);
                s3 = BoccalettiModel.PhaseRHS(theta + h/2*s2, adjacency, weights, wi, lam);
                s4 = BoccalettiModel.PhaseRHS(theta + h*s3, adjacency, weights, wi, lam);
                theta = theta + h/6*(s1 + 2*s2 + 2*s3 + s4);
                thetaHist(i, :) = theta';
            end

            result.t = t;
            result.theta = thetaHist;
            result.OrderParameter = BoccalettiModel.OrderParameter(thetaHist);
            result.weights = weights;
            result.wi = wi;
        end

        function orderVal = OrderParameter(theta, nodeMask)
            %ORDERPARAMETER Parametro de orden de Kuramoto
            %r(t) = |mean_i(exp(i*theta_i(t)))| -- 0 = desincronizado,
            %1 = totalmente sincronizado. Si se pasa nodeMask (logical,
            %tamano N), lo calcula solo sobre ese subconjunto de nodos
            %(sincronizacion DENTRO de una comunidad) -- equivalente a
            %AuxFuncBoc.ParOrdenOsc/LoadFunc.ParOrdenOsc.
            if nargin < 2 || isempty(nodeMask)
                th = theta;
            else
                th = theta(:, nodeMask);
            end
            orderVal = abs(mean(exp(1i * th), 2));
        end

        function ri = RandIndex(labelsTrue, labelsPred)
            %RANDINDEX Rand Index simple (no ajustado por azar): fraccion
            %de pares de nodos en que ambas particiones coinciden en
            %"mismo cluster" o "distinto cluster". Sirve para comparar la
            %particion recuperada por DetectCommunities contra el ground
            %truth de PlantedPartitionGraph.
            labelsTrue = labelsTrue(:);
            labelsPred = labelsPred(:);
            n = length(labelsTrue);
            sameTrue = labelsTrue == labelsTrue';
            samePred = labelsPred == labelsPred';
            agree = sameTrue == samePred;
            iu = triu(true(n), 1);
            ri = mean(agree(iu));
        end

        function labels = DetectCommunities(weights, gamma)
            %DETECTCOMMUNITIES Corre Louvain sobre la matriz de pesos
            %adaptados final (simetrizada) para extraer comunidades --
            %mismo mecanismo que AuxFuncBoc.HaceLouvain. Requiere el
            %toolbox externo GenLouvain (iterated_genlouvain) en el path
            %-- ver config_paths.m / RequireGenLouvain en
            %community_louvain_simple.m.
            if exist('iterated_genlouvain', 'file') ~= 2
                error('BoccalettiModel:NoGenLouvain', ...
                    ['No se encontro iterated_genlouvain. Descarga GenLouvain ' ...
                     '(https://github.com/GenLouvain/GenLouvain) y agregalo al path ' ...
                     '(ver config_paths.m / RequireGenLouvain en boccaletti_simulation.m).']);
            end
            sym = (weights + weights') / 2;
            k = sum(sym, 2);
            twom = sum(k);
            B = @(i) full(sym(:, i) - gamma * (k * k(i)) / twom);
            [labels, ~, ~] = iterated_genlouvain(B, 10000, 0, 0);
        end

    end
end
