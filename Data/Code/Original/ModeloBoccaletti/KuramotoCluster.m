% =====================================================================
% ARCHIVO ORIGINAL (copia sin cambios de codigo, solo se agrego esta
% cabecera; la LOGICA es identica a Sustantivos/Code/KuramotoCluster.m).
% =====================================================================
%
% QUE ES: driver que simula el modelo de Kuramoto SIN acoplamiento
% adaptativo (pesos fijos y homogeneos, `AuxFuncBoc.Cipeso(...,'constante')`
% -- ver AuxFuncBoc.RK4Kuramoto). Es el caso "baseline"/control que se
% compara contra el modelo adaptativo (AuxFuncBoc.RK4Bocaletti3, ver
% BocalettiCluster_Alg_1.m en este mismo folder) para mostrar que la
% deteccion de comunidades REQUIERE la adaptacion de pesos -- con pesos
% fijos, la red sincroniza toda junta o no sincroniza, sin estructura
% intermedia que Louvain pueda extraer.
%
% Red: N=500 nodos, K=N-1 (todos-con-todos), frecuencias naturales
% uniformes en un rango angular fijo (w1=1/20, w2=1/5 ciclos, convertido a
% rad/tiempo). Barre 4 valores de `lambda` (como multiplo del acoplamiento
% critico LC=2*ancho/pi) en paralelo (`parfor`).
%
% ENTRADA: `<savedir>CondInic_<N>_cte.mat` (condiciones iniciales de fase
% ya generadas aparte, no incluido).
%
% SALIDA: `<savedir>Test<fileid>_Kur.mat` con struct K (uno por lambda),
% campo `fases` (T x N).
%
% Ver Sustantivos/Code/Pipeline/matlab/BoccalettiModel.m /
% boccaletti_simulation.m para una reimplementacion limpia y auto-contenida
% (no depende de condiciones iniciales precalculadas en disco).
% =====================================================================


clear all

[~,hostname]= system('hostname');
switch strtrim(hostname)
    case {'alejandro' 'alejandro-df'}
        savedir = '/home/alejandro/ComunidadesTiempo/Simulaciones/';
        saveaux = '/home/alejandro/ComunidadesTiempo/Simulaciones/Partials/';
%         load(sprintf('%sTest8',savedir),'Cs','cifase','wi')
    case {'usuario-B460MDS3HAC' 'coimbra' 'usuario-B460MDS3H'}
        saveaux = './Aux/';
        savedir = './';
        addpath(genpath('../Multicapa/GenLouvain'))
end
fileid = 45;
N = 500; % numero de nodos 
K = N-1; %numeros de vecinos

rng('shuffle')

w1 = 1/20;
w2 = 1/5;
ancho = 2*pi*(w2-w1);
w0 = 2*pi*w1+ancho/2;
LC = 2*ancho/pi;
frectype = 'constante';
load(sprintf('%sCondInic_%i_cte',savedir,N))
% wi = AuxFuncBoc.DistFrec(N,frectype,w1,w2);

lambdas = LC*[.05 .1 .15 .2]; %acople

t0 = -200; % arranco
h = 0.005; %paso
tfinal = 500; % hasta
tspan = t0:h:tfinal; %vector tiempos

C = AuxFuncBoc.Conex(N,K);
C = sort(C,2);

cond = 'constante';
cipeso = AuxFuncBoc.Cipeso(N,K,cond);
P = struct([]);
for i = 1:numel(lambdas)
    P(end+1).lambda = lambdas(i);
    P(end).T = 0;
end

lambdas = unique(lambdas);


parfor indl = 1:length(P)
    
    lambda = P(indl).lambda;
    
    Params = struct([]);
    Params(1).cifase = cifase;
    Params(1).cipeso = cipeso;
    Params(1).C = C;
    Params(1).lambda = lambda;
    Params(1).ancho = ancho;
    Params(1).wi = wi;
    Params(1).LC = LC;
    Params(1).saveaux = saveaux;
    Params(1).indl = indl;
    
    tstart = tic;
    M = AuxFuncBoc.RK4Kuramoto(Params,tspan);
    
    cc = clock;
    fprintf('Kur %i/%i - Time = %1.1fmin - %i/%i %02g:%02g:%02g\n',...
        indl,length(P),toc(tstart)/60,cc(3),cc(2),cc(4),cc(5),round(cc(6)))
    AuxFuncBoc.parsaveST(sprintf('%sPartialKur_%i',saveaux,indl),M)
end


K = struct([]);
for i = 1:length(P)
    load(sprintf('%sPartialBoc_%i',saveaux,i))
    campos = fields(ST);
    for c = 1:length(campos)
        K(i).(campos{c}) = ST(1).(campos{c});
    end
end

clear i c campos ST Pesos pesos
save(sprintf('%sTest%i_Kur',savedir,fileid),'-v7.3')
