% =====================================================================
% ARCHIVO ORIGINAL (copia sin cambios de codigo, solo se agrego esta
% cabecera; la LOGICA es identica a Sustantivos/Code/AuxFuncBoc.m).
% =====================================================================
%
% QUE ES: la clase central del modelo de "Bocaletti" -- red de osciladores
% de Kuramoto con ACOPLAMIENTO ADAPTATIVO, del paper:
%
%   S. Boccaletti, M. Ivanchenko, V. Latora, A. Pluchino, A. Rapisarda,
%   "Detecting complex network modularity by dynamical clustering",
%   Phys. Rev. E 75, 045102(R) (2007). https://arxiv.org/abs/physics/0607179
%
% NO confundir con el otro modelo dinamico del repo (oscilador de Hopf/
% Stuart-Landau ajustado por palabra, fp_nouns*.m/PolarFun.m/
% LoadFunc.LotkaVolterra), que es un modelo DISTINTO y no esta relacionado
% con esta clase salvo por compartir un par de utilidades genericas
% (ParOrdenOsc) copiadas y pegadas entre ambas.
%
% EL MODELO: cada nodo i es un oscilador de fase con frecuencia natural
% w_i, acoplado a sus vecinos con un peso p_ik(t) que NO es fijo, sino que
% se adapta con una regla Hebbiana de memoria T:
%
%   dtheta_i/dt = w_i + lambda * sum_k p_ik(t) * sin(theta_k - theta_i)   (FasePunto)
%   I_ik(t)     = promedio en [t-T,t] de exp(i*(theta_k(t')-theta_i(t'))) (IntPrimera/IntActualiza)
%   p_ik(t)     = |I_ik(t)| / sum_l |I_il(t)|  (dinamica de relajacion, PesoPunto)
%
% Ver Sustantivos/Code/Pipeline/README.md (seccion "Modelo de Boccaletti")
% y Pipeline/matlab/BoccalettiModel.m para una reimplementacion limpia y
% documentada, con un ejemplo end-to-end que arma una red con comunidades
% "plantadas" y verifica que Louvain las recupere a partir de los pesos
% adaptados.
%
% METODOS PRINCIPALES (el resto son variantes/utilidades secundarias):
%   Integracion (RK4 a mano, paso fijo):
%     RK4Bocaletti3(Params,tspan)  -- version "de produccion": fase y pesos
%         semi-desacoplados, memoria 'Rectangular' o 'Exponencial'
%         (IntPrimera/IntActualiza), checkpointing a disco (guardo=1),
%         sub-muestreo de salida (SubSampleo), alerta si sum(pesos)~=1.
%     RK4Bocaletti4(Params,tspan)  -- variante con fase y pesos acoplados
%         DENTRO del mismo paso RK4 (PesoPunto2 en vez de PesoPunto).
%     RK4Kuramoto(Params,tspan)    -- baseline SIN adaptacion (pesos fijos,
%         cipeso homogeneo) -- comparar contra el modelo adaptativo.
%     FasePunto/FasePuntoKuramoto  -- lado derecho de la ecuacion de fase
%         (con y sin pesos adaptativos, respectivamente).
%     PesoPunto/PesoPunto2         -- lado derecho de la ecuacion de pesos
%         (dos variantes segun si RK4Bocaletti3 o RK4Bocaletti4).
%   Redes/condiciones iniciales:
%     Conex(N,K)       -- red aleatoria K-regular conexa (garantiza que el
%         grafo dirigido de vecinos quede fuertemente conexo, reintentando
%         si no).
%     DistFrec(N,tipo,a,b) -- frecuencias naturales w_i, con 5 variantes:
%         'Constante' (uniforme), 'Gauss', 'EquiConstante' (equiespaciada),
%         'GaussConstante', 'GaussConstanteNoNeg'.
%     Cipeso(N,K,cond,debil) -- condicion inicial de los pesos: 'constante'
%         (uniforme 1/K), 'random', 'sf' (scale-free, por bloques de tamano
%         decreciente).
%     Cifase(N) -- fase inicial uniforme en [-pi,pi].
%   Deteccion de comunidades sobre la simulacion:
%     HaceLouvain(fases,Params) -- arma ventanas deslizantes sobre las
%         fases simuladas (correlacion, 'corr', o parametro de orden por
%         pares, 'par') y corre iterated_genlouvain (GenLouvain) barriendo
%         `gammas`.
%     ArmaB_Corr/ArmaB_Par -- matrices de modularidad para cada metrica.
%     ParOrdenPares/ParOrdenParesFrame -- parametro de orden de
%         sincronizacion por pares de nodos, en ventana deslizante o en un
%         unico frame.
%     ParOrden/ParOrdenOsc -- parametro de orden global de Kuramoto
%         (sobre fases directamente, o extraido via Hilbert de una serie
%         de oscilacion).
%   Utilidades de guardado/paralelizacion:
%     UneTodo, ParLoad, parsaveST, SubSampleo -- juntar resultados
%         parciales guardados por `parfor` (patron identico al resto del
%         repo, ver AuxFuncLouv.UneTodo/LoadFunc.UneTodo).
%   Analisis de frecuencia efectiva / espectral (post-simulacion):
%     FrecEffFase, FrecEffFase2, FrecEffOSC, FourierFases, LPCFases,
%     GraficaArea, XticksUp, CuantoTarda -- utilidades de analisis/ploteo,
%     no forman parte del modelo en si.
%   NOTA: LotkaVolterra al final de este archivo es una copia literal del
%     metodo de LoadFunc.m -- pertenece al OTRO modelo dinamico (Hopf/
%     Stuart-Landau por palabra), quedo duplicado aca por conveniencia en
%     el repo original, no por relacion conceptual con Kuramoto.
%
% ENTRADA: nada de corpus/texto -- todo generado sinteticamente (Cifase,
% Cipeso, Conex, DistFrec). Es infraestructura de VALIDACION del metodo de
% deteccion de comunidades, no un modelo de lenguaje.
%
% DEPENDENCIAS: toolbox externo GenLouvain (iterated_genlouvain),
% https://github.com/GenLouvain/GenLouvain, para HaceLouvain.
% =====================================================================

classdef AuxFuncBoc
    methods (Static)

        function Louv = HaceLouvain(fases,Params)
            fases = fases';
            
            N = size(fases,1);
            
            frames = Params.frames;
            lambda = Params.lambda;
            Ts = Params.T;
            Metrica = Params.Metrica;
            gammas = Params.gammas;
            ancho = Params.ventana;
            salto = Params.salto;
            cipeso = Params.cipeso;
            
            T = length(frames);
        
            Louv = struct([]);
            
            for indg = 1:length(gammas)
                gamma = gammas(indg);
                Part = zeros(N,T);
                
                if strcmp(Metrica,'corr')
                    
                    for t = 1:T
                        hasta = frames(t)+ancho;
                        if hasta>size(fases,2)
                            ventana = fases(:,frames(t):end)';
                        else
                            ventana = fases(:,frames(t):hasta)';
                        end
                        B = AuxFuncBoc.ArmaB_Corr(ventana,gamma);
                        [S,~,~] = iterated_genlouvain(B,10000,0,0);
                        Part(:,t) = S;
                    end
                elseif strcmp(Metrica,'par')
                    ParPar = AuxFuncBoc.ParOrdenPares(fases,frames,ancho);
                    for t = 1:T
                        B = AuxFuncBoc.ArmaB_Par(squeeze(ParPar(:,:,t)),gamma);
                        S = iterated_genlouvain(B,10000,0,0);
                        Part(:,t) = S;
                    end
                end
                Part_sin_post = Part;
%                 Part = postprocess_ordinal_multilayer(Part(:),T);
%                 Part = reshape(Part,N,T);
%                 ncoms = 0;
%                 for t = 1:T
%                     ncoms = ncoms+length(unique(Part(:,t)));
%                 end
%                 ncoms = length(unique(Part));
%                 Louv(indg).Particion = Part;
                Louv(indg).Part_sin_post = Part_sin_post;
                Louv(indg).gamma = gamma;
                Louv(indg).lambda = lambda;
                Louv(indg).ventana = ancho;
                Louv(indg).T = Ts;
                Louv(indg).cipeso = cipeso;
                if length(frames)>1
                    Louv(indg).salto = salto;
                else
                    Louv(indg).salto = 0;
                end
            end
        end
        
        function B = ArmaB_Corr(ventana,gamma)
            corre = corr(ventana);
            corre = corre+1;
            corre = corre-diag(diag(corre));
            
            corre(isnan(corre)) = 0;
            
            k = sum(corre,2);
            twom = sum(k);
            
            B = @(i) full(corre(:,i)-gamma*(k*k(i))/twom);
            
        end
        
        function B = ArmaB_Par(ParPar,gamma)

            ParPar(isnan(ParPar)) = 0;
            k = sum(ParPar,2);
            twom = sum(k);
            
            B = @(i) full(ParPar(:,i)-gamma*(k*k(i))/twom);
            
        end
        
        function ParPar = ParOrdenPares(OSC,frames,ancho)
            N = size(OSC,1);
            ParPar = zeros(N,N,length(frames));
            evaluo = zeros(length(frames),ancho+1);
            for t = 1:length(frames)
                evaluo(t,:) = frames(t):(frames(t)+ancho);
            end
            
            for i = 1:(N-1)
                for j = (i+1):N
                    x = OSC([i j],:);
                    par = abs(sum(exp(1i*x)))/2;
                    partime = par(evaluo);
                    ParPar(i,j,:) = mean(partime,2);
                    ParPar(j,i,:) = ParPar(i,j,:);
                end
            end
        end 
        
        function ParPar = ParOrdenParesFrame(OSC,frame,ancho)
            N = size(OSC,1);
            ParPar = zeros(N);
            evaluo = frame:(frame+ancho);
            
            for i = 1:(N-1)
                for j = (i+1):N
                    x = OSC([i j],:);
                    par = abs(sum(exp(1i*x)))/2;
                    partime = par(evaluo);
                    ParPar(i,j) = mean(partime);
                    ParPar(j,i) = ParPar(i,j);
                end
            end
        end 
        
        function cifase =  Cifase(N)
            cifase = -pi+(pi+pi).*rand(1,N); %ci de las fases -pi a pi
        end
        
        function cipeso = Cipeso(N,K,cond,debil)
            
            switch cond
                case 'constante'
                    cipeso = repmat(1/K,N,K);
                case 'random'
                    cipeso = rand(N,K);
                    cipeso = cipeso./sum(cipeso,2);
                case 'sf'
                    cipeso = zeros(N,K);
                    cipeso = cipeso+debil;
%                     tams = [69 16 8 4 2];
                    tams = [50 25 12 6 4 3];
                    limites = [1 cumsum(tams(1:end-1)) + 1; cumsum(tams)];
                    
                    for i = 1:size(limites, 2)
                        inicio = limites(1, i);
                        fin = limites(2, i);
                        com = inicio:fin;
                        cipeso(com,inicio:fin-1) = tams(i);
                    end
                    cipeso = cipeso./sum(cipeso,2);
            end
        end
        
        function C = Conex(N,K)
            
            Adj = zeros(N);
            G = digraph(Adj);
            dist = distances(G);
            while any(isinf(dist(:))) %& sum(Adj2(:)==2/K)
                C = zeros(N,K); % vecinos
                for i = 1:N
                    muestra = 1:N;
                    muestra(i) = [];
                    C(i,:) = randsample(muestra,K,false);
                end
                Adj = zeros(N);
                for n = 1:N
                    vecino = C(n,:);
                    Adj(n,vecino) = 1/K;
                end
                
                G = digraph(Adj);
                dist = distances(G);
                
%                 Adj2 = Adj+Adj';
%                 Adj2 = triu(Adj2,1);
            end
            C = sort(C,2);
        end
        
        function [wi,ancho,lims] = DistFrec(N,tipo,a,b)
            switch tipo
                case {'Constante'}
                    a = 2*pi*a;
                    b = 2*pi*b;
                    wi = (b-a).*rand(1,N)+a; % frecuencias naturales al azar
                case {'Gauss'}
%                     frecmax = 0.2*2*pi;
%                     frecmin = 0.05*2*pi;
                    frecmean = a*2*pi;
                    frecstd = b*2*pi;
                    frecs = normrnd(frecmean,frecstd,[1 N]);
%                     while any(frecs>frecmax | frecs<frecmin)
%                         indout = frecs<frecmin | frecs>frecmax;
%                         frecs_in = normrnd(frecmean,frecstd,[1 sum(indout)]);
%                         frecs(indout) = frecs_in;
%                     end
                    wi = frecs; % frecuencias naturales al azar
                    ancho = sqrt(2*pi)*frecstd;
                case {'EquiConstante'}
                    a = 2*pi*a;
                    b = 2*pi*b;
                    wi = linspace(a,b,N); % frecuencias naturales al azar
                    ancho = b-a;
                case {'GaussConstante'}
                    mu = 2*pi*a;
                    sigma = 2*pi*b;
%                     f2 = 2*pi/7;
%                     f1 = mu-(f2-mu);
                    lim1 = normcdf(mu-3*sigma,mu,sigma);
                    lim2 = normcdf(mu+3*sigma,mu,sigma);
                    wi = norminv(linspace(lim1,lim2,N),mu,sigma);
%                     if any(wi<0)
%                         f1 = 2*pi*0.01;
%                         lim1 = normcdf(f1,mu,sigma);
%                         lim2 = normcdf(mu+(mu-f1),mu,sigma);
%                         wi = norminv(linspace(lim1,lim2,N),mu,sigma);
%                     end
                    ancho = sqrt(2*pi)*sigma;
                case {'GaussConstanteNoNeg'}
                    mu = 2*pi*a;
                    sigma = 2*pi*b;
%                     f2 = 2*pi/7;
%                     f1 = mu-(f2-mu);
                    lim1 = normcdf(mu-3*sigma,mu,sigma);
                    lim2 = normcdf(mu+3*sigma,mu,sigma);
                    wi = norminv(linspace(lim1,lim2,N),mu,sigma);
                    if any(wi<0)
                        f1 = 2*pi*0.01;
                        lim1 = normcdf(f1,mu,sigma);
%                         lim2 = normcdf(mu+(mu-f1),mu,sigma);
                        wi = norminv(linspace(lim1,lim2,N),mu,sigma);
                    end
                    ancho = sqrt(2*pi)*sigma;
            end
        end
        
        function [samp,tinterp] = SubSampleo(y,tspan,h)
            tinterp = tspan(1):h:tspan(end);
            if length(size(y))==2
                samp = interp1(tspan,y,tinterp);
            else
                [~,N,K] = size(y);
                samp = zeros(length(tinterp),N,K);
                for i = 1:N
                    aux = squeeze(y(:,i,:));
                    samp(:,i,:) = interp1(tspan,aux,tinterp);
                end
                    
            end
        end
        
        function SS = UneTodo(fileid,cuantos,saveaux,LouvBoc)
            
            SS = struct([]);
            switch LouvBoc
                case 'Boc'
                    for i = 1:cuantos
                        fname = sprintf('%sPartial%s_%i_%i.mat',saveaux,LouvBoc,fileid,i);
                        if isfile(fname)
                            load(fname)
                            campos  = fields(ST);
                            for j = 1:length(ST)
                                SS(end+1).(campos{1}) = ST(j).(campos{1});
                                for c = 2:length(campos)
%                                     if ~strcmp(campos{c},'pesos')
                                        SS(end).(campos{c}) = ST(j).(campos{c});
%                                     end
                                end
                            end
                        end
                    end
                case 'Louv'
                    for i = 1:cuantos
                        fname = sprintf('%sPartial%s_%i_%i.mat',saveaux,LouvBoc,fileid,i);
                        if isfile(fname)
                            load(fname)
                            campos  = fields(ST);
                            for j = 1:length(ST)
                                SS(end+1).(campos{1}) = ST(j).(campos{1});
                                for c = 2:length(campos)
                                    SS(end).(campos{c}) = ST(j).(campos{c});
                                end
                            end
                        end
                    end
                case 'Pesos'
                    for i = 1:cuantos
                        fname = sprintf('%sPartial%s_%i_%i.mat',saveaux,'Boc',fileid,i);
                        if isfile(fname)
                            load(fname)
                            campos  = fields(ST);
                            for j = 1:length(ST)
                                pesos = ST(j).(campos{2});
                                SS(end+1).(campos{2}) = pesos;
                                for c = 3:length(campos)
                                    SS(end).(campos{c}) = ST(j).(campos{c});
                                end
                            end
                        end
                    end
            end
        end
                
        function ST = ParLoad(fname)
            load(fname);
        end
        
        
        function M = RK4Bocaletti3(Params,tspan)
            
            cipeso = Params.cipeso;
            [N,K] = size(cipeso);
            h = tspan(2)-tspan(1);
            
            lambda = Params.lambda;
            T = Params.T;
            y = Params.cifase;
            wi = Params.wi;
            C = Params.C;
            indl = Params.indl;
            desvio = Params.desvio;
            ancho = Params.ancho;
            primero = find(tspan>0,1,'first');
            if ismember('guardo',fields(Params)) && Params.guardo==1
                guardo = Params.guardo;
                saveaux = Params.saveaux;
                fileid = Params.fileid;
            else 
                guardo = 0;
            end
            h2 = Params.h2;
            
            Fases = zeros(length(tspan),N);
            Fases(1,:) = y;
            if ismember('pesosGuardo',fields(Params)) && Params.pesosGuardo==1
                Pesos = zeros(length(tspan),N,K);
                Pesos(1,:,:) = cipeso;
            end
            pesos = cipeso;
            pesos_pre = cipeso;
            
            delta = zeros(1,length(tspan));
            Integral = zeros(N,K);
            
            if ismember('continuo',fields(Params))
                continuo = Params.continuo;
            else
                continuo = 'no';
            end
            
            flags = [tspan(1):100:(tspan(end-1)) (tspan(end-1))];
            AlertaNan = [1 10 25 50:50:tspan(end)];
            tstart = tic;
            
            if ismember('ploteo',fields(Params))
                ploteo = Params.ploteo;
            else
                ploteo = 0;
            end
            
            for indtime = 1:length(tspan)-1
                t = tspan(indtime);

                s1 = AuxFuncBoc.FasePunto(t,y,C,wi,lambda,pesos);
                s2 = AuxFuncBoc.FasePunto(t+h/2,y+h*s1/2,C,wi,lambda,pesos);
                s3 = AuxFuncBoc.FasePunto(t+h/2,y+h*s2/2,C,wi,lambda,pesos);
                s4 = AuxFuncBoc.FasePunto(t+h,y+h*s3,C,wi,lambda,pesos);% armar una funcion de rk4
                y = y + h*(s1 + 2*s2 + 2*s3 + s4)/6;
                if any(isnan(y(:)))
                    fprintf('!Alerta NaN! %i\n',indl)
                end
                
                Fases(indtime+1,:) = y;
                if t>0
                    if indtime == primero
                        if strcmp(continuo,'si')
                            Integral = Params.Integral;
                        elseif strcmp(continuo,'no')
                            Integral = AuxFuncBoc.IntPrimera(Params,Fases,indtime,tspan);
                        end
                    end
                    
                    sp1 = AuxFuncBoc.PesoPunto(t,pesos,Params,Fases,indtime,Integral,tspan,1);
                    sp2 = AuxFuncBoc.PesoPunto(t+h/2, pesos+h*sp1/2,Params,Fases,indtime,Integral,tspan,2);
                    sp3 = AuxFuncBoc.PesoPunto(t+h/2, pesos+h*sp2/2,Params,Fases,indtime,Integral,tspan,3);
                    
                    Integral = AuxFuncBoc.IntActualiza(Params,Fases,indtime,Integral,tspan);

                    sp4 = AuxFuncBoc.PesoPunto(t+h, pesos+h*sp3,Params,Fases,indtime,Integral,tspan,4);
                    pesos = pesos + h*(sp1 + 2*sp2 + 2*sp3 + sp4)/6;
                    
                    if ismember('pesosGuardo',fields(Params)) && Params.pesosGuardo==1
                        Pesos(indtime+1,:,:) = pesos;
                    end
                    resta = (pesos-pesos_pre).^2;
                    delta(indtime) = sqrt(sum(resta(:)));
                    pesos_pre = pesos;
                    
%                     if ismember(t,tinterp)
%                         Pesos(:,:,indpesos) = pesos;
%                         indpesos = indpesos+1;
%                     end
                    if ismember(t,AlertaNan) && (sum(sum(pesos,2))/N)>1.2
                        fprintf('¡Alerta! SumPesos=%1.2f lambda=%1.2f T=%i cond=%s \n',...
                            sum(sum(pesos,2))/N,lambda,T,cond)
                    end
                end
                
                if ploteo==1 && any(flags==tspan(indtime))
                    fprintf('%i %1.0f/%1.0f %1.3f min\n',indl,t,tspan(end),toc(tstart)/60)
                    tstart = tic;
                end
                
                if guardo == 1 && any(flags==tspan(indtime))
                    FasesAux = AuxFuncBoc.SubSampleo(Fases(1:(indtime+1),:),tspan(1:(indtime+1)),h2);
                    M = struct([]);
                    M(1).fases = FasesAux;
                    M(1).pesos = pesos;
                    M(1).indtime = indtime;
                    M(1).lambda = lambda;
                    M(1).ancho = ancho;
                    M(1).T = T;
                    M(1).LC = Params.LC;
                    M(1).delta = delta(1:indtime+1);
                    M(1).Integral = Integral;
                    fname = sprintf('%sPartialFase_%i_%i',saveaux,fileid,indl);
                    AuxFuncBoc.parsaveST(fname,M)
                end
                
            end
%             Fases = AuxFuncBoc.SubSampleo(Fases,tspan,h2);
            M = struct([]);
            M(1).fases = Fases;
            
            if ismember('pesosGuardo',fields(Params)) && Params.pesosGuardo==1
                Pesos = AuxFuncBoc.SubSampleo(Pesos,tspan,h2);
                M(1).pesos = Pesos;
            else
                M(1).pesos = pesos;
            end
            M(1).lambda = lambda;
            M(1).ancho = ancho;
            M(1).T = T;
            M(1).LC = Params.LC;
            M(1).desvio = desvio;
            M(1).cifase = Params.cifase;
            M(1).cipeso = cipeso;
            M(1).delta = delta;
            M(1).Integral = Integral;
        end
        
        function Integral = IntPrimera(Params,Fases,indtime,tspan)
            T = Params.T;
            C = Params.C;
            memoria = Params.memoria;
            h = tspan(2)-tspan(1);
            [N,K] = size(C);
            Integral = zeros(N,K);
            
            switch memoria
                case 'Rectangular'
                    desde = (indtime-round(T/h)+1);
                    hasta = (indtime);
                    for indp = 1:N
                        indcom = C(indp,:);

                        faseaux = Fases(desde:hasta,:);
                        terminof = exp(1i*(faseaux(:,indcom) - faseaux(:,indp)));
                        Integral(indp,:) = sum(terminof.*h);

                    end
                    
                case 'Exponencial'
                    timepast = tspan(1:indtime);
                    terminot = exp(-(tspan(indtime)-timepast)/T)';
                    for indp = 1:N
                        indcom = C(indp,:);
                        terminof = exp(1i*(Fases(1:indtime,indp) - Fases(1:indtime,indcom)));
                        Integral(indp,:) = sum(terminot.*terminof.*h);
                    end
            end
            
        end

        function [Iout,di,df] = IntActualiza(Params,Fases,indtime,Iin,tspan)
            T = Params.T;
            C = Params.C;
            memoria = Params.memoria;
            h = tspan(2)-tspan(1);
            [N,K] = size(C);
            di = zeros(N,K);
            df = zeros(N,K);
            switch memoria
                case 'Rectangular'
                    desde = (indtime-round(T/h)+1);
                    hasta = (indtime+1);
                    for indp = 1:N
                        indcom = C(indp,:);
                        faseaux = Fases(desde,:);
                        terminof = exp(1i*(faseaux(indcom) - faseaux(indp)));
                        di(indp,:) = (terminof.*h);
                        
                        faseaux = Fases(hasta,:);
                        terminof = exp(1i*(faseaux(indcom) - faseaux(indp)));
                        df(indp,:) = (terminof.*h);
                    end
                    Iout = Iin-di+df;
                case 'Exponencial'
                    ajuste = exp(-h/T);
                    intpeque = zeros(N,K);
                    for indp = 1:N
                        indcom = C(indp,:);
                        intpeque(indp,:) = h*exp(1i*(Fases(indtime+1,indp)-Fases(indtime+1,indcom)));
                    end
                    Iout = Iin*ajuste + intpeque;
            end
        end
        
        function dp = PesoPunto(t,pesos,Params,Fases,indtime,Integral,tspan,cual)
            
            C = Params.C;
            T = Params.T;
            memoria = Params.memoria;
            [N,K] = size(C);
            dp = zeros(N,K);
            
            h = tspan(2)-tspan(1);
            
            if cual==1 || cual==4
                pik = abs(Integral)/T;
                dp = pik-sum(pik,2).*pesos;
                
            elseif cual == 2 || cual==3
                t1 = tspan(indtime);
                t2 = tspan(indtime+1);
                for indp = 1:N
                    indcom = C(indp,:);
                    yqs = AuxFuncBoc.MyInterp1Punto(t1,t2,...
                        Fases(indtime:(indtime+1),[indp indcom]),t);
                    fasei = yqs(1);
                    faseaux = yqs(2:end);
                    intpeque = exp(1i*(faseaux-fasei)).*(h/2);
                    switch memoria
                        case 'Rectangular'
                            pik = abs(Integral(indp,:)+intpeque)/T;
                        case 'Exponencial'
                            pik = abs(exp(-(h/2)/T)*Integral(indp,:)+intpeque)/T;
                    end
                    dp(indp,:) = pik-sum(pik)*pesos(indp,:);
                end
            end
            
        end
  
        function dy = FasePunto(t,fases,C,wi,lambda,pesos)
            
            N = length(wi);
            dy = zeros(1,N);
%             fases = round(fases,7);
            for indp = 1:N
                fase = fases(indp)';
                indcom = C(indp,:);
                
                dy(indp) = wi(indp)+lambda*sum(pesos(indp,:).*...
                    sin(fases(indcom)-fase));

            end
        end
        
        
        function M = RK4Bocaletti4(Params,tspan)
            
            cipeso = Params.cipeso;
            [N,K] = size(cipeso);
            
            lambda = Params.lambda;
            T = Params.T;
            y = Params.cifase;
            wi = Params.wi;
            C = Params.C;
            h = Params.h;
            indl = Params.indl;
            desvio = Params.desvio;
            ancho = Params.ancho;
            primero = find(tspan>0,1,'first');
            if ismember('guardo',fields(Params)) && Params.guardo==1
                guardo = Params.guardo;
                saveaux = Params.saveaux;
                fileid = Params.fileid;
            else
                guardo = 0;
            end
            h2 = Params.h2;
            
            Fases = zeros(length(tspan),N);
            Fases(1,:) = y;
            
            pesos = cipeso;
            pesos_pre = cipeso;
            
            delta = zeros(1,length(tspan));
            Integral = zeros(N,K);
            
            if ismember('continuo',fields(Params))
                continuo = Params.continuo;
            else
                continuo = 'no';
            end
            
            flags = [tspan(1):100:(tspan(end-1)) (tspan(end-1))];
            AlertaNan = [1 10 25 50:50:tspan(end)];
            tstart = tic;
            
            if ismember('ploteo',fields(Params))
                ploteo = Params.ploteo;
            else
                ploteo = 0;
            end
            
            for indtime = 1:length(tspan)-1
                t = tspan(indtime);
                
                if t<=0
                    
                    s1 = AuxFuncBoc.FasePunto(t,y,C,wi,lambda,pesos);
                    s2 = AuxFuncBoc.FasePunto(t+h/2,y+h*s1/2,C,wi,lambda,pesos);
                    s3 = AuxFuncBoc.FasePunto(t+h/2,y+h*s2/2,C,wi,lambda,pesos);
                    s4 = AuxFuncBoc.FasePunto(t+h,y+h*s3,C,wi,lambda,pesos);% armar una funcion de rk4
                    y = y + h*(s1 + 2*s2 + 2*s3 + s4)/6;
                    if any(isnan(y(:)))
                        fprintf('!Alerta NaN! %i\n',indl)
                    end
                    
                    Fases(indtime+1,:) = y;
                else
                    if indtime == primero
                        if strcmp(continuo,'si')
                            Integral = Params.Integral;
                        elseif strcmp(continuo,'no')
                            Integral = AuxFuncBoc.IntPrimera(Params,Fases,indtime,tspan);
                        end
                    end
                    
                    s1 = AuxFuncBoc.FasePunto(t,y,C,wi,lambda,pesos);
                    sp1 = AuxFuncBoc.PesoPunto2(t,pesos,Params,y,Integral,1);
                    
                    s2 = AuxFuncBoc.FasePunto(t+h/2,y+h*s1/2,C,wi,lambda,pesos+h*sp1/2);
                    sp2 = AuxFuncBoc.PesoPunto2(t+h/2,pesos+h*sp1/2,Params,y+h*s1/2,Integral,2);
                    
                    s3 = AuxFuncBoc.FasePunto(t+h/2,y+h*s2/2,C,wi,lambda,pesos);
                    sp3 = AuxFuncBoc.PesoPunto2(t+h/2,pesos+h*sp2/2,Params,y+h*s2/2,Integral,3);
                    
                    s4 = AuxFuncBoc.FasePunto(t+h,y+h*s3,C,wi,lambda,pesos+h*sp3);
                    sp4 = AuxFuncBoc.PesoPunto2(t+h, pesos+h*sp3,Params,y+h*s3,Integral,4);
                    
                    pesos = pesos + h*(sp1 + 2*sp2 + 2*sp3 + sp4)/6;
                    y = y + h*(s1 + 2*s2 + 2*s3 + s4)/6;
                    
                    resta = (pesos-pesos_pre).^2;
                    delta(indtime) = sqrt(sum(resta(:)));
                    pesos_pre = pesos;
                    
                    if any(isnan(y(:)))
                        fprintf('!Alerta NaN! %i\n',indl)
                    end
                    Fases(indtime+1,:) = y;
                    Integral = AuxFuncBoc.IntActualiza(Params,Fases,indtime,Integral,tspan);
                    %                     if ismember(t,tinterp)
                    %                         Pesos(:,:,indpesos) = pesos;
                    %                         indpesos = indpesos+1;
                    %                     end
                    if ismember(t,AlertaNan) && (sum(sum(pesos,2))/N)>1.2
                        fprintf('¡Alerta! SumPesos=%1.2f lambda=%1.2f T=%i cond=%s \n',...
                            sum(sum(pesos,2))/N,lambda,T,cond)
                    end
                end
                
                if ploteo==1 && any(flags==tspan(indtime)) && any([1 13]==indl)
                    fprintf('%i %1.0f/%1.0f %1.3f min\n',indl,t,tspan(end),toc(tstart)/60)
                    tstart = tic;
                end
                
                if guardo == 1 && any(flags==tspan(indtime))
                    FasesAux = AuxFuncBoc.SubSampleo(Fases(1:(indtime+1),:),tspan(1:(indtime+1)),h2);
                    M = struct([]);
                    M(1).fases = FasesAux;
                    M(1).pesos = pesos;
                    M(1).indtime = indtime;
                    M(1).lambda = lambda;
                    M(1).ancho = ancho;
                    M(1).T = T;
                    M(1).LC = Params.LC;
                    M(1).delta = delta(1:indtime+1);
                    M(1).Integral = Integral;
                    fname = sprintf('%sPartialFase_%i_%i',saveaux,fileid,indl);
                    AuxFuncBoc.parsaveST(fname,M)
                end
                
            end
            Fases = AuxFuncBoc.SubSampleo(Fases,tspan,h2);
            %             Pesos = AuxFuncBoc.SubSampleo(Pesos,tspan,h2);
            M = struct([]);
            M(1).fases = Fases;
            M(1).pesos = pesos;
            M(1).lambda = lambda;
            M(1).ancho = ancho;
            M(1).T = T;
            M(1).LC = Params.LC;
            M(1).desvio = desvio;
            M(1).cifase = Params.cifase;
            M(1).cipeso = cipeso;
            M(1).delta = delta;
            M(1).Integral = Integral;
        end
        
        function dp = PesoPunto2(t,pesos,Params,y,Integral,cual)
            
            C = Params.C;
            T = Params.T;
            memoria = Params.memoria;
            [N,K] = size(C);
            dp = zeros(N,K);
            
            h = Params.h;
            
            if cual==1
                pik = abs(Integral)/T;
                dp = pik-sum(pik,2).*pesos;
                
            elseif cual == 2 || cual==3
                for indp = 1:N
                    indcom = C(indp,:);
                    fasei = y(indp);
                    faseaux = y(indcom);
                    intpeque = exp(1i*(faseaux-fasei)).*(h/2);
                    switch memoria
                        case 'Rectangular'
                            pik = abs(Integral(indp,:)+intpeque)/T;
                        case 'Exponencial'
                            pik = abs(exp(-(h/2)/T)*Integral(indp,:)+intpeque)/T;
                    end
                    dp(indp,:) = pik-sum(pik)*pesos(indp,:);
                end
            else
                for indp = 1:N
                    indcom = C(indp,:);
                    fasei = y(indp);
                    faseaux = y(indcom);
                    intpeque = exp(1i*(faseaux-fasei)).*(h);
                    switch memoria
                        case 'Rectangular'
                            pik = abs(Integral(indp,:)+intpeque)/T;
                        case 'Exponencial'
                            pik = abs(exp(-(h)/T)*Integral(indp,:)+intpeque)/T;
                    end
                    dp(indp,:) = pik-sum(pik)*pesos(indp,:);
                end
            end
            
        end

                
        function M = RK4Kuramoto(Params,tspan)
            
            M = struct([]);
            
            h = tspan(2)-tspan(1);
            lambda = Params.lambda;
            y = Params.cifase;
            N = length(y);
            wi = Params.wi;
            C = Params.C;
            cipeso = Params.cipeso;
            Fases = zeros(length(tspan),N);
            Fases(1,:) = y;
            indl = Params.indl;
            tstart = tic;
            ploteo = 1;
            flags = 5000:5000:length(tspan);
            for indtime = 1:length(tspan)-1
                t = tspan(indtime);
                if ploteo==1 && any(flags==indtime) && indl == 1
                    fprintf('%i/%i %2.1f seg \n',indtime,length(tspan),...
                        toc(tstart))
                    tstart = tic;
                end
%                 s1 = AuxFuncBoc.FasePuntoKuramoto(t,y,wi,lambda);
%                 s2 = AuxFuncBoc.FasePuntoKuramoto(t+h/2,y+h*s1/2,wi,lambda);
%                 s3 = AuxFuncBoc.FasePuntoKuramoto(t+h/2,y+h*s2/2,wi,lambda);
%                 s4 = AuxFuncBoc.FasePuntoKuramoto(t+h,y+h*s3,wi,lambda);% armar una funcion de rk4
%                 y = y + h*(s1 + 2*s2 + 2*s3 + s4)/6;
                
                s1 = AuxFuncBoc.FasePunto(t,y,C,wi,lambda,cipeso);
                s2 = AuxFuncBoc.FasePunto(t+h/2,y+h*s1/2,C,wi,lambda,cipeso);
                s3 = AuxFuncBoc.FasePunto(t+h/2,y+h*s2/2,C,wi,lambda,cipeso);
                s4 = AuxFuncBoc.FasePunto(t+h,y+h*s3,C,wi,lambda,cipeso);% armar una funcion de rk4
                y = y + h*(s1 + 2*s2 + 2*s3 + s4)/6;
                
                Fases(indtime+1,:) = y; %#ok<AGROW>

            end
            h2 = 1;
            Fases = AuxFuncBoc.SubSampleo(Fases,tspan,h2);
            M(1).fases = Fases;
            M(1).lambda = lambda;
            M(1).ancho = Params.ancho;
            M(1).time = toc(tstart);
            
        end

        function dy = FasePuntoKuramoto(t,fases,wi,lambda)
            
            N = length(wi);
            dy = zeros(1,N);
            for indp = 1:N
                fase = fases(indp)';
                dy(indp) = wi(indp)+lambda*sum(sin(fases-fase))/N;
            end
        end
        
        function par = ParOrden(fases)
            N = size(fases,2);
            par = abs(sum(exp(1i*fases),2))/N;
        end
                
        function [par,ang] = ParOrdenOsc(osc)
            
            fase = unwrap(angle(hilbert(osc')));
            rho = mean(exp(1i*fase),2);
            par = abs(rho);
            ang = angle(rho);
            
%             Ncom = size(osc,1);
%             angulo = angle(hilbert(osc'));
%             rhox = sum(cos(angulo),2);
%             rhoy = sum(sin(angulo),2);
%             [ang,rho] = cart2pol(rhox,rhoy);
%             par = rho/Ncom;
        end
        
        function frecs = FrecEffFase(tspan,fases,ancho,salto)
            h = tspan(2)-tspan(1);
            N = size(fases,2);
            ancho = round(ancho/h);
            salto = round(salto/h);
            desde = 1;
            hasta = length(tspan);
            frames_frec = round(desde:salto:(hasta-ancho));
            frecs = zeros(N,length(frames_frec));
            for t = 1:length(frames_frec)
                fprintf('%i/%i\n',t,length(frames_frec))
                time = frames_frec(t):(frames_frec(t)+ancho);
                for n = 1:N
                    x = tspan(time);
                    y = fases(time,n);
                    p = polyfit(x,y',1);
                    frecs(n,t) = p(1)/(2*pi);
                end
            end
        end
        
        function frecs = FrecEffFase2(tspan,fases,evaluo)
            N = size(fases,2);
            tspan = tspan(evaluo);
            fases = fases(evaluo,:);
            frecs = zeros(1,N);
            for n = 1:N
                p = polyfit(tspan,fases(:,n)',1);
                frecs(1,n) = p(1)/(2*pi);
            end
        end
        
        function [frec_lineal,frec_per,frec_meanfourier] = FrecEffOSC(OSC,frames,ancho)
            N = size(OSC,1);
            T = length(frames);
            frec_lineal = zeros(N,T);
            frec_per = zeros(N,T);
            frec_meanfourier = zeros(N,T);
%             fases = zeros(size(OSC));
            
            for indp = 1:N
                fprintf('%i/%i\n',indp,N)
                aux_l = zeros(1,T);
                aux_p = zeros(1,T);
                aux_f = zeros(1,T);
                parfor t = 1:T
                    x = frames(t):(frames(t)+ancho);
                    oscy = OSC(indp,x);
                    oscy = oscy-mean(oscy);
                    oscy = oscy/max(abs(oscy));
                    y = unwrap(angle(hilbert(oscy)));
%                     fases(indp,:) = y;
                    p = polyfit(x,y,1);
                    aux_l(t) = p(1);
                    
                    [f,P1] = Fourier(oscy,1);
                    P1 = P1/max(P1);
                    aux_f(t) = sum(f.*P1)/sum(P1);
                    
                    [~,loks] = findpeaks(oscy);
                    aux_p(t) = mean(diff(loks));
                    
                end
%                 frec_lineal(end+1:(end+length(frames))) = aux_l/(2*pi);
%                 frec_meanfourier(end+1:(end+length(frames))) = aux_f;
%                 frec_per(end+1:(end+length(frames))) = 1./aux_p;
                
                frec_lineal(indp,:) = aux_l/(2*pi);
                frec_meanfourier(indp,:) = aux_f;
                frec_per(indp,:) = 1./aux_p;
%                 frec(end+1) = aux;
            end
        end
                
        function yq = MyInterp1Punto(t1,t2,y,tq)
            
            pend = (y(2,:)-y(1,:))./(t2-t1);
            yq = y(1,:) + pend.*(tq-t1);
            
        end
        
        function [curvas,f] = FourierFases(fases,cuantasrepe,cs)
            [estacionario,N] = size(fases);
            fr = 1/(estacionario);
            curvas = zeros(cuantasrepe,N*(estacionario)/2+1);
            for c = 1:cuantasrepe
                orden = randperm(N);
                [f,P1] = Fourier(sin(fases(:,orden)),1);
                for j = 1:40
                    [~,indmin] = min(abs(f-fr*j));
                    P1(indmin) = mean([P1(indmin-1) P1(indmin+1)]);
                end
                curvas(c,:) = smooth(P1,cs);
            end
        end
        
        function [y,w] = LPCFases(fases,cuantasrepe,nfft,ordenLPC)
            fases = sin(fases);
            Amps = zeros(cuantasrepe,nfft);
            fs = 1;
            [~,N] = size(fases);
            for n = 1:cuantasrepe
                orden = randperm(N);
                fases = fases(:,orden);
                coefLPC = lpc(fases(:)', ordenLPC);
                [h, w] = freqz(1, coefLPC, nfft, fs);  % Respuesta en frecuencia
                Amps(n,:) = 20*log10(abs(h));
            end
            y = mean(Amps,1);
        end
        
        function GraficaArea(area,base,color,ancho,normalizo)
            
            switch area
                case 'SizeRank'
                    
                    load(['/home/alejandro/ComunidadesTiempo/TIMELINES/Particion_' base '_3'])
                    gamma = 1.18;
                    M = SS([SS.ancho]==ancho).todo;
                    Particion = M(round([M.gamma],2)==gamma).Particion;
                    tamcoms = calcularTamanosComunidadesPorTiempo(Particion);
                    tamcoms(tamcoms==0) = NaN;
                    tamcoms = sort(tamcoms,'descend','MissingPLacement','last');
                    tamcoms(sum(isnan(tamcoms),2)==size(tamcoms,2),:) = [];
                    
                    switch normalizo
                        case 'si'
                            tamcoms = tamcoms./max(tamcoms);
                    end
                    Ejey = nanmin(tamcoms,[],2)';
                    Ejey = [Ejey fliplr(nanmax(tamcoms,[],2)')];
                    Ejex = [1:size(tamcoms,1) fliplr(1:size(tamcoms,1))];

                    patch(Ejex,Ejey,color,'facealpha',0.5,'edgecolor',color,'edgealpha',0.5,...
                        'linewidth',2)
                case 'Fourier'
                    load('/home/alejandro/ComunidadesTiempo/TIMELINES/DataFourierAll')
                    bases = {M.base};
                    if any(strcmp(bases,base))
                        
                        indb = find(ismember(bases,base));
                        x = M(indb).x;
                        y = M(indb).y;
                    else
                        for i = 1:length(M)
                            if i == 1
                                x = M(i).x;
                                y = M(i).y;
                            else
                                y = y+M(i).y;
                            end
                        end
                    end
                    patch(x,y,color,'facealpha',.5,'displayname',...
                        base,'edgecolor','none')
                    
%                     load(['/home/alejandro/ComunidadesTiempo/TIMELINES/Fourier_' base '_2'])
%                     patch(x,y,color,'facealpha',.75,'displayname',...
%                         base,'edgecolor',color)
            end
        end
        
        function parsaveST(fname,ST)
            save(fname,'ST','-v7.3')
        end 
        
        function [y,t,stats] = LotkaVolterra(years,mytrend,x,tspan)
            tau = x(1);
            r = x(2);
            initval = x(3:5);
            options = odeset('RelTol',1e-8,'AbsTol',1e-8,'NonNegative',[1 2 3]);
%             options=odeset('RelTol',1e-8,'AbsTol',1e-8);

            myode = @(t,y,tau,r,mytend,years) [r*y(1)*(1-y(3)/interp1(years,mytrend,t)); ...
                (2/tau)*(y(1)-y(2)); ...
                (2/tau)*(y(2)-y(3))];    
            
%             [t,y] = ode45(@(t,y) myode(t,y,tau,r,mytrend,years),tspan,initval,options);
            sol = ode45(@(t,y) myode(t,y,tau,r,mytrend,years),tspan,initval,options);
            y = sol.y';
            t = sol.x';
            stats = sol.stats;
        end

        
        function XticksUp(fig)
            figure(fig)
            xt = xticks;
            dx = xt(2)*.1;
            yl = ylim;
            letsize = 12;
            if fig == 1
                for i = 1:length(xt)
                    text(xt(i)-dx*.75,yl(2)*1.008,sprintf('%3.5g',round(1/xt(i),2))...
                        ,'fontsize',14)
                end
                text(xt(round(length(xt)/2))-dx*6,yl(2)*1.02,'Periodo(año)'...
                    ,'fontsize',15)
            else
                for i = 1:length(xt)
                    text(xt(i)-dx*.5,yl(2)*1.04,sprintf('%2.4g',round(1/xt(i),2))...
                        ,'fontsize',letsize)
                end
                text(xt(round(length(xt)/2))-dx*.1,yl(2)*1.1,'Periodo(año)'...
                    ,'fontsize',letsize)
            end
        end
        
        function CuantoTarda(N,tspan)
            K = N-1;
            npasos = length(tspan);
            total_seconds = 7.4747E-9*N*K*npasos*60;
            
            % Calculate days
            days = floor(total_seconds / (24 * 3600));
            
            % Calculate the remaining hours
            remaining_seconds = mod(total_seconds, 24 * 3600);
            hours = floor(remaining_seconds / 3600);
            
            % Calculate the remaining minutes
            remaining_seconds = mod(remaining_seconds, 3600);
            minutes = floor(remaining_seconds / 60);
            
            % Calculate the remaining seconds
            seconds = mod(remaining_seconds, 60);
            
            % Display the result
            fprintf('Tarda %d dias, %d horas, %d minutos, %2.2f segundos\n', days, hours, minutes, seconds);
            
            current_time = datetime('now');
            result_time = current_time + days + hours/24 + minutes/(24*60) + seconds/(24*3600);
            fprintf('Termina: %s\n', datestr(result_time));
        end
    end
end
