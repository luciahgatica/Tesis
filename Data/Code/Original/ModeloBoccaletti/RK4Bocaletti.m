% =====================================================================
% ARCHIVO ORIGINAL (copia sin cambios de codigo, solo se agrego esta
% cabecera; la LOGICA es identica a Sustantivos/Code/RK4Bocaletti.m).
% =====================================================================
%
% QUE ES: la version MAS VIEJA/temprana del integrador RK4 del modelo de
% Boccaletti (ver AuxFuncBoc.m, mismo folder, para el modelo completo y las
% ecuaciones). PROBABLEMENTE OBSOLETA: llama a funciones locales
% FasePunto/PesoPunto definidas mas abajo en este mismo archivo (con una
% firma de PesoPunto distinta a la de AuxFuncBoc.PesoPunto -- acepta
% (t,pesos,C,T,Fases,indtime,tspan) en vez de recibir todo empaquetado en
% un struct Params), y solo la usa Bocaletti.m (script exploratorio no
% incluido en esta carpeta). En el pipeline "de produccion" (los drivers
% BocalettiCluster_Alg_*.m, KuramotoCluster.m, BocLouvCluster.m) ya se usa
% en cambio AuxFuncBoc.RK4Bocaletti3/RK4Bocaletti4 (integracion con
% memoria configurable 'Rectangular'/'Exponencial', checkpointing a disco,
% sub-muestreo de salida) -- se incluye aca solo por completitud/contexto
% historico, no como referencia para reimplementar el modelo.
%
% ENTRADA: params = [lambda, T, K, N] (acoplamiento, memoria, vecinos,
% nodos), tspan (vector de tiempos), indl (indice de corrida, solo para
% loguear progreso), frec ('1' = frecuencias naturales uniformes en
% [-pi,pi], cualquier otro valor = periodos gaussianos truncados
% [5,50] convertidos a frecuencia).
%
% SALIDA: struct M con fases (T x N), pesos (struct P por paso de tiempo,
% NO una matriz -- formato distinto y mas pesado que AuxFuncBoc.RK4Bocaletti3),
% C (vecinos), cifase, wi, lambda, T, K.
%
% Ver Sustantivos/Code/Pipeline/matlab/BoccalettiModel.m para la
% reimplementacion limpia del modelo (integracion RK4 documentada, sin
% esta duplicacion de funciones locales).
% =====================================================================

function M = RK4Bocaletti(params,tspan,indl,frec)

tstart = tic;

M = struct([]);

comova = 1:2000:length(tspan); % para printear
h = tspan(2)-tspan(1);
lambda = params(1);
T = params(2);
K = params(3);
N = params(4);

tstart2 = tic;
cifase = (pi+pi).*rand(1,N)-pi; %ci de las fases -pi a pi
cipeso = repmat(1/K,N,K); % ci de los pesos
if frec==1
    wi = (pi+pi).*rand(1,N)-pi; % frecuencias naturales al azar
else
    permax = 50;
    permin = 5;
    permean = 20;
    perstd = 10;
    pers = normrnd(permean,perstd,[1 N]);
    while any(pers<permin | pers>permax)
        indout = pers<permin | pers>permax;
        pers_in = normrnd(permean,perstd,[1 sum(indout)]);
        pers(indout) = pers_in;
    end
    wi = 2*pi./pers; % frecuencias naturales al azar
end

C = zeros(N,K); % vecinos
for i = 1:N
    muestra = 1:N;
    muestra(i) = [];
    C(i,:) = randsample(muestra,K,false);
end

y = cifase;
pesos = cipeso;
Fases = y;
P = struct([]);
for indtime = 1:length(tspan)-1
    
    if any(comova==indtime)
        cc = clock;
        fprintf('%i %i/%i Time = %1.1f min %02g:%02g:%02g\n',...
            indl,indtime,length(tspan),toc(tstart2)/60,cc(4),cc(5),...
            round(cc(6)))
        tstart2 = tic;
    end
    
    t = tspan(indtime);
    
    s1 = FasePunto(t,y,C,wi,lambda,pesos);
    s2 = FasePunto(t+h/2,y+h*s1/2,C,wi,lambda,pesos);
    s3 = FasePunto(t+h/2,y+h*s2/2,C,wi,lambda,pesos);
    s4 = FasePunto(t+h,y+h*s3,C,wi,lambda,pesos);% armar una funcion de rk4
    y = y + h*(s1 + 2*s2 + 2*s3 + s4)/6;
    
    Fases = [Fases; y]; %#ok<AGROW>
    
    if t>0
        sp1 = PesoPunto(t,pesos,C,T,Fases,indtime,tspan);
        sp2 = PesoPunto(t+h/2, pesos+h*sp1/2,C,T,Fases,indtime,tspan);
        sp3 = PesoPunto(t+h/2, pesos+h*sp2/2,C,T,Fases,indtime,tspan);
        sp4 = PesoPunto(t+h, pesos+h*sp3,C,T,Fases,indtime,tspan);
        pesos = pesos + h*(sp1 + 2*sp2 + 2*sp3 + sp4)/6;
    end
    
    P(indtime).pesos = pesos;
    P(indtime).time = t;
end
M(1).fases = Fases;
M(1).pesos = P;
M(1).C = C;
M(1).cifase = cifase;
M(1).wi = wi;
M(1).lambda = lambda;
M(1).T = T;
M(1).K = K;
M(1).time = toc(tstart);
c = clock;
fprintf('\t%s %i - Time = %1.1f min - %02g:%02g%02g\n',...
    'lambda',indl,toc(tstart)/60,c(4),c(5),round(c(6)))

end