% =====================================================================
% ARCHIVO ORIGINAL (copia sin cambios de codigo, solo se agrego esta
% cabecera; la LOGICA es identica a Sustantivos/Code/LouvainCluster.m).
% =====================================================================
%
% QUE ES: el script "driver" de deteccion de comunidades por LOUVAIN
% SIMPLE -- cada ventana temporal (`ancho` anios, paso `salto`) se
% resuelve de forma INDEPENDIENTE, sin acoplar comunidades entre ventanas
% consecutivas (a diferencia del Louvain MULTICAPA real que arma
% AuxFuncLouv.ArmaB, ver ese archivo en este mismo folder). Barre un
% rango de `gammas` (resolucion) en paralelo con `parfor`.
%
% Usa AuxFuncLouv.HaceLouvainCorrDist (mismo folder), que construye la
% matriz de similitud por ventana con correlacion o distancia euclidea
% (parametro `metodo` = 'Corr' | 'Dist') y corre GenLouvain sobre cada
% ventana por separado.
%
% ENTRADA ESPERADA: <savedir>TIMELINE_<Base>_3.mat (con el campo `trend`
% ya calculado, ver ArmadoDeBases/ArmarTIMELINE.m).
%
% SALIDA: <savedir>Particion_<Base>_Trends.mat, variables `SS` (particion
% por ancho de ventana), `gammas`, `saltos`, `anchos`. `SS(k).todo` es un
% struct array indexado por gamma, cada uno con campo `Particion`
% (N palabras x T ventanas, el indice de comunidad de cada palabra en
% cada ventana).
%
% DEPENDENCIAS: toolbox externo GenLouvain (iterated_genlouvain),
% https://github.com/GenLouvain/GenLouvain -- no viene incluido en el
% repo, se agrega al path con el `addpath` de mas abajo (rutas
% hardcodeadas por nombre de compu).
%
% NOTAS: guarda resultados parciales por gamma en archivos `Partial_<i>.mat`
% (porque `save` no funciona directo dentro de un `parfor`) y despues los
% junta con AuxFuncLouv.UneTodo. Ver Sustantivos/Code/Original/README.md.
% =====================================================================

clear all
[~,hostname]= system('hostname');
switch strtrim(hostname)
    case {'alejandro' 'alejandro-df'}
        cd('/home/alejandro/Dropbox/Sustantivos/Code')
        addpath('/home/alejandro/GenLouvain')
        savedir = '../Data/';
        savepartial = '/home/alejandro/ComunidadesTiempo/TIMELINES/Partial';
        bases = {'American' 'Google'};
    case {'usuario-B460MDS3H'}
        addpath(genpath('./GenLouvain'))
        savepartial = './Partial/';
        savedir = './';
        saveaux = './Aux/';
        bases = {'Spanish'};
    case {'coimbra'}
        addpath(genpath('./GenLouvain'))
        savepartial = './Partial/';
        savedir = './';
        saveaux = './Aux/';
        bases = {'American' 'COHA' 'British' 'German' 'French' 'Italian' 'Spanish'};
    case {'usuario-B460MDS3HAC'}
        addpath(genpath('./GenLouvain'))
        savepartial = './Partial/';
        savedir = './';
        saveaux = './Aux/';
        bases = {'Italian'};

end
anchos = [75 199];%[30 50 75 100 199];% 50 30];
saltos = round(0.2.*anchos);
gammas = 1:0.05:3;%[1.4 1.45 1.5];
metodo = 'Dist';
for indb = [1 2 3];%1:length(bases)
    analizo = bases{indb};
    load(sprintf('%sTIMELINE_%s_3',savedir,analizo))
    
    OSC = [TIMELINE.trend]';
    yeardesde = 1820;
    yearhasta = 2019;
    if strcmp(analizo,'Google')
        desde = yeardesde-1800+1;
        hasta = yearhasta-1800+1;
    else
        desde = yeardesde-1820+1;
        hasta = yearhasta-1820+1;
    end
    OSC = OSC(:,desde:hasta);
%     OSC = OSC-mean(OSC,2);
%     OSC = OSC-min((OSC),[],2);
    OSC = OSC./max((OSC),[],2);
    SS = struct([]);
    for inda = 1:length(anchos)
        ancho = anchos(inda);
        salto = saltos(inda);
        frames = 1:salto:(size(OSC,2)-ancho);
        
%         tstart = tic;
%         ParPar = LoadFunc.ParOrdenPares(OSC,frames,ancho);
%         cc = clock;
%         fprintf('Paso ParPar %i/%i - Time %1.2f min - %02g:%02g:%02g\n',inda,...
%             length(anchos),toc(tstart)/60,cc(4),cc(5),round(cc(6)))
        
        parfor ind = 1:numel(gammas)
            gamma = gammas(ind);
            tstart = tic;
%             M = LoadFunc.HaceLouvainPar(ParPar,gamma,frames);
            M = AuxFuncLouv.HaceLouvainCorrDist(OSC,gamma,frames,ancho,metodo);
            
            AuxFuncLouv.parsavePartial(sprintf('%sPartial_%i',savepartial,ind),...
                M,gamma,ancho,salto)
            
            cc = clock;
            fprintf('%s An = %i/%i - Ga = %i/%i - Time = %1.1f min - %02g:%02g:%02g\n',...
                analizo,inda,length(anchos),ind,numel(gammas),toc(tstart)/60,...
                cc(4),cc(5),round(cc(6)))
        end
        
        N = AuxFuncLouv.UneTodo(gammas,savepartial);
        SS(end+1).todo = N;
        SS(end).ancho = ancho;
        SS(end).salto = salto;
    end
    
    save(sprintf('%sParticion_%s_Trends',savedir,analizo),...
        'SS','gammas','saltos','anchos')
    
end
