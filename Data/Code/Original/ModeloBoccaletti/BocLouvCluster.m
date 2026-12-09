% =====================================================================
% ARCHIVO ORIGINAL (copia sin cambios de codigo, solo se agrego esta
% cabecera; la LOGICA es identica a Sustantivos/Code/BocLouvCluster.m).
% =====================================================================
%
% QUE ES: driver que corre LOUVAIN sobre fases YA SIMULADAS (no simula
% nada nuevo) -- carga `Test<test>_short.mat` (salida de una corrida previa
% de AuxFuncBoc.RK4Bocaletti3/4, ver BocalettiCluster_Alg_1.m en este mismo
% folder), arma ventanas deslizantes (`ventana`, `salto`) sobre el tramo
% estacionario de la simulacion (`evaluo`, descarta el transitorio inicial)
% y corre `AuxFuncBoc.HaceLouvain` (metrica `'par'` = parametro de orden
% por pares) barriendo `gammas`, en paralelo por corrida (`parfor`).
%
% Es el mismo tipo de paso que `HaceLouvain` hace inline dentro de
% BocalettiCluster_Alg_1.m -- este script separa ese paso para poder
% reprocesar corridas ya simuladas con otros parametros de ventana/gamma
% sin tener que re-simular.
%
% ENTRADA: `<savedir>Test<test>_short.mat` (variables S, lambdas, N, Ts,
% tspan, h -- salida de una simulacion previa, no incluida en este folder).
%
% SALIDA: `Test<test>_Louv.mat` con struct SS (una entrada por corrida x
% gamma), campo `Part_sin_post` (N x T, indice de comunidad por ventana).
%
% Ver Sustantivos/Code/Pipeline/matlab/BoccalettiModel.m (metodo
% DetectCommunities) / boccaletti_simulation.m para el mismo paso
% (Louvain sobre los pesos/fases simulados) de forma limpia y documentada.
% =====================================================================

clear all
[~,hostname]= system('hostname');
test = 44;
switch strtrim(hostname)
    case {'alejandro' 'alejandro-df'}
%         cd('/home/alejandro/Bocaletti')
        savedir = '/home/alejandro/ComunidadesTiempo/Simulaciones/';
        saveaux = '/home/alejandro/ComunidadesTiempo/Partial/';
    case {'usuario-B460MDS3HAC' 'coimbra' 'usuario-B460MDS3H'}
        saveaux = './AuxLouv/';
        savedir = './';
        savepar = './AuxPar/';
        addpath(genpath('../Multicapa/GenLouvain'))
end
addpath(genpath('../Multicapa/GenLouvain'))
load([savedir 'Test' num2str(test) '_short'],'S','lambdas','N','Ts','tspan','h')

lambdas = unique([S.lambda]);
Ts = unique([S.T]);

gammas = 1:0.05:1.3;
desde = find(tspan==400)+1;
hasta = length(tspan);
evaluo = (desde):(hasta);

% ventanas = [5 10 30 50 100 200 300]/h;
% ventanas = 200/h;
% recorro = 1:length(S);
% [recorro,ventanas] = meshgrid(recorro,ventanas);
% % % saltos = [1 2 5 8 16 32 50]/h;
% saltos = 32/h;
% ss = zeros(size(ventanas));
% vs = unique(ventanas);
% for i = 1:length(saltos)
%     ss(ventanas==vs(i)) = saltos(i);
% end
% saltos = ss;
% clear ss

ventana = 200/h;
recorro = 1:length(S);
salto = 32/h;
frames = 1:salto:(length(evaluo)-ventana);

% parpool('local',3)
parfor i = 1:numel(recorro)
    tstart = tic;
%     
%     ventana = ventanas(i);
%     salto = saltos(i);
%     frames = 1:salto:(length(evaluo)-ventana);
    
    lambda = S(recorro(i)).lambda;
    T = S(recorro(i)).T;
    
    Params = struct([]);
    Params(1).ventana = ventana;
    Params(1).salto = salto;
    Params(1).lambda = lambda;
    Params(1).T = T;
    Params(1).Metrica = 'par';
    Params(1).cipeso = 'homogenea';%S(recorro(i)).cipeso;
    Params(1).frames = frames;
    Params(1).gammas = gammas;
    
    fases = S(recorro(i)).fases;
    fases = fases(evaluo,:);
    
    Louv = AuxFuncBoc.HaceLouvain(fases,Params);
    AuxFuncBoc.parsaveST(sprintf('%sPartialLouv_%i',saveaux,i),Louv)
    
    cc = clock;
    fprintf('Louv %i/%i %1.1f min - %02g:%02g:%02g\n',...
        i,numel(recorro),toc(tstart)/60,cc(4),cc(5),round(cc(6)))
end

SS = struct([]);
for i = 1:numel(recorro)
    load(sprintf('%sPartialLouv_%i',saveaux,i))
    campos  = fields(ST);
    for j = 1:length(ST)
        SS(end+1).(campos{1}) = ST(j).(campos{1});
        for c = 2:length(campos)
            SS(end).(campos{c}) = ST(j).(campos{c});
        end
    end
end
lambdas = unique(lambdas);
Ts = unique(Ts);
% ventanas = unique(ventanas);
% saltos = unique(saltos);
save(['Test' num2str(test) '_Louv'],'SS','lambdas','gammas',...
    'hasta','N','ventana','salto','Ts','desde')
% save(['Test' num2str(test) '_Louv_2'],'SS','lambdas','Ts','gammas',...
%     'deltaw','w1','w2','hasta','N','ventanas','saltos')


