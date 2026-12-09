% =====================================================================
% ARCHIVO ORIGINAL (copia sin cambios de codigo, solo se agrego esta
% cabecera; la LOGICA es identica a
% Sustantivos/Code/BocalettiCluster_Alg_1.m).
% =====================================================================
%
% QUE ES: el driver "de produccion" end-to-end del modelo de Boccaletti
% CON acoplamiento adaptativo -- simula (AuxFuncBoc.RK4Bocaletti3) Y corre
% Louvain sobre el resultado (AuxFuncBoc.HaceLouvain) en el mismo script,
% pensado para correr en un cluster/HPC como "array job" (cada maquina
% corre un subconjunto `recorro` de combinaciones lambda/T, elegido por
% `strtrim(hostname)`). EXISTEN 5 COPIAS CASI IDENTICAS de este archivo en
% el repo original (`BocalettiCluster_Alg_2.m` .. `_6.m`, no incluidas en
% esta carpeta por ser redundantes) -- solo cambia que rango de `lambdas`/
% `Ts`/`recorro` le toca a cada una; esta (`_1`) es representativa de
% todas.
%
% Red: N=1000 nodos, K=N-1 (todos-con-todos), frecuencias naturales
% equiespaciadas en un rango angular fijo (`DistFrec(...,'EquiConstante')`).
% Barre pares (lambda, T) -- T = ventana de memoria de la adaptacion de
% pesos, lambda = acoplamiento (como multiplo de LC=2*ancho/pi) -- y para
% cada uno: simula con RK4Bocaletti3 (memoria `'Exponencial'`), y si
% `HagoLouv=1`, corre Louvain sobre las fases resultantes en varias
% ventanas (`ventanas = [75 100 150 200]`).
%
% ENTRADA: `<savedir>CondInic_Test<fileid>.mat` (condiciones iniciales de
% fase y pesos ya generadas aparte, no incluido en este folder).
%
% SALIDA: `<saveaux>PartialBoc_<fileid>_<indl>.mat` (fases/pesos de la
% simulacion) y `<saveaux>PartialLouv_<fileid>_<indl>.mat` (particion de
% Louvain), uno por combinacion (lambda,T) corrida -- se re-ensamblan
% despues con `AuxFuncBoc.UneTodo` (celdas finales, comentadas en el
% original -- se corren aparte, a mano, una vez que terminaron todas las
% corridas del cluster).
%
% Ver Sustantivos/Code/Pipeline/matlab/boccaletti_simulation.m para el
% mismo flujo (simular + detectar comunidades) de forma limpia,
% auto-contenida y documentada, con un ejemplo reproducible (red con
% comunidades plantadas) en la seccion %% demo.
% =====================================================================

%% vario Lambda y T


clear all

[~,hostname]= system('hostname');
switch strtrim(hostname)
    case {'alejandro' 'alejandro-df'}
        savedir = '/home/alejandro/ComunidadesTiempo/Simulaciones/';
        saveaux = '/home/alejandro/ComunidadesTiempo/Simulaciones/Partials/';
    case {'usuario-B460MDS3HAC' 'coimbra' 'usuario-B460MDS3H'}
        saveaux = './Aux/';
        savedir = './';
        addpath(genpath('../Multicapa/GenLouvain'))
end

fileid = 72;
N = 1000; % numero de nodos 
K = N-1; %numeros de vecinos

rng('shuffle')

t0 = -400; % arranco
if N > 500
    h = 0.005; %paso
elseif N > 100
    h = 0.01;
else
    h = 0.02;
end
tfinal = 3000; % hasta
tspan = t0:h:tfinal; %vector tiempos

C = AuxFuncBoc.Conex(N,K);
C = sort(C,2);

cond = 'random';
load(sprintf('%sCondInic_Test%i',savedir,fileid))
memoria = 'Exponencial';


maxizq = 0.0207;
maxder = 0.08136;
f1 = 0.016;
dist = maxizq-f1;
f2 = maxder+dist;
ancho = 2*pi*(f2-f1);
LC = 2*ancho/pi;
frectype = 'EquiConstante';
wi = AuxFuncBoc.DistFrec(N,frectype,f1,f2);

lambdas = repelem(LC*[.2 .25],6); %acople
Ts = repmat([80 85 90 95 100 105],[1 2]);% [1 5 15]; %ventana temporal
Ts = [Ts 60 65 70 75 80 85]';
lambdas = [lambdas repelem(LC*.3,6)]'; %acople

% P = struct([]);
% for l = 1:length(lambdas)
%     for t = 1:length(Ts)
%         T = Ts(t);
%         P(end+1).lambda = lambdas(l);
%         P(end).T = T;
%     end
% end

gammas = 1.15;
ventanas = [75 100 150 200];
salto = 5;

h2 = 1;
tspan_int = t0:h2:tfinal;
desde = 1;
hasta = length(tspan_int);
evaluo = (desde):(hasta);
guardo = 1;
HagoLouv = 1;
salto = salto/h2;
cuantos = length(lambdas);

switch strtrim(hostname)
    case {'alejandro-df'}
        recorro = 7:12;
        vers = 2;
    case {'coimbra'}
        recorro = 1:6;
        vers = 1;
    case {'usuario-B460MDS3HAC' 'usuario-B460MDS3H'}
        recorro = 13:18;   
        vers = 3;
end

for i = 1%1:length(recorro)%cuantos
    indl = recorro(i);
    tstart = tic;
    
    lambda = lambdas(indl);
    T = Ts(indl);
    fprintf('Lambda = %1.2f T = %i\n',lambda/LC, T)
    Params = struct([]);
    Params(1).memoria = memoria;
    Params(1).cifase = cifase;
    Params(1).cipeso = cipeso;
    Params(1).C = C;
    Params(1).lambda = lambda;
    Params(1).T = T;
    Params(1).ancho = ancho;
    Params(1).wi = wi;
    Params(1).LC = LC;
    Params(1).saveaux = saveaux;
    Params(1).h2 = h2;
    Params(1).indl = indl;
    Params(1).fileid = fileid;
    Params(1).guardo = guardo;
    
    M = AuxFuncBoc.RK4Bocaletti3(Params,tspan);
    AuxFuncBoc.parsaveST(sprintf('%sPartialBoc_%i_%i',saveaux,fileid,indl),M)

    if HagoLouv == 1
        fases = M.fases;
        fases = fases(evaluo,:);
        for v = 1:length(ventanas)
            ventana = ventanas(v)/h2;
%             salto = saltos(v)/h2;
%             salto = salto/h2;
            frames = 1:salto:(length(evaluo)-ventana);
            
            Params = struct([]);
            Params(1).ventana = ventana;
            Params(1).salto = salto;
            Params(1).lambda = lambda;
            Params(1).T = T;
            Params(1).Metrica = 'par';
            Params(1).cipeso = 'homogenea';
            Params(1).frames = frames;
            Params(1).gammas = gammas;
            
            if v == 1
                Louv = AuxFuncBoc.HaceLouvain(fases,Params);
            else
                m = AuxFuncBoc.HaceLouvain(fases,Params);
                Louv(end+1:(end+length(m))) = m;
            end
        end
        AuxFuncBoc.parsaveST(sprintf('%sPartialLouv_%i_%i',saveaux,fileid,indl),Louv)
    end
    cc = clock;
    fprintf('%i/%i - %1.1f min - %02g:%02g:%02g\n',...
        indl,cuantos,toc(tstart)/60,cc(4),cc(5),round(cc(6)))
end

% h = 1;
% tspan = t0:h:tfinal;
% 
% S = AuxFuncBoc.UneTodo(fileid,cuantos,saveaux,'Boc');
% save(sprintf('%sTest%i_%i',savedir,fileid,vers),'-v7.3')
% 
% if HagoLouv == 1
%     SS = AuxFuncBoc.UneTodo(fileid,cuantos,saveaux,'Louv');
%     save(sprintf('%sTest%i_Louv_%i',savedir,fileid,vers),'SS','lambdas','gammas',...
%         'hasta','N','ventanas','saltos','Ts','desde')
% end

% Pesos = AuxFuncBoc.UneTodo(fileid,cuantos,saveaux,'Pesos');
% save(sprintf('%sTest%i_Pesos_%i',savedir,fileid,vers),'-v7.3')
