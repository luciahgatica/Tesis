% =====================================================================
% ARCHIVO ORIGINAL (copia emprolijada -- solo se agrego esta cabecera;
% la LOGICA es identica a Sustantivos/Code/LoadFunc.m).
% =====================================================================
%
% QUE ES: la clase de utilidades mas usada por el pipeline "real" de la
% tesis (la que llama ArmarTIMELINE.m, ver ese archivo en este mismo
% folder). Mezcla 3 cosas bien distintas en una sola classdef (asi esta en
% el original, no se separo):
%   1. Carga/filtrado/normalizacion de la base (CargoListas, SacoChirimbolos,
%      ColapsoMinusculas, CargoTotales) -- esto es lo que arma la base.
%   2. Deteccion de comunidades por Louvain con METRICA DE PARAMETRO DE
%      ORDEN DE FASE (ParOrdenPares/HaceLouvainPar/ArmaB_par), una
%      variante distinta a la de correlacion que usa AuxFuncLouv.m (ver
%      Sustantivos/Code/Original/DeteccionComunidades/).
%   3. Ajuste de un modelo dinamico tipo Lotka-Volterra a cada palabra
%      individual (LotkaVolterra, SampleRTauHopf, IntegroComunidad...) --
%      esto es una parte experimental de la tesis sobre el mecanismo
%      dinamico detras de las oscilaciones, no hace falta para armar la
%      base ni para detectar comunidades.
%
% METODOS RELEVANTES PARA ARMAR LA BASE (usados por ArmarTIMELINE.m):
%   CargoTotales(language)      -> lee Data/Totales/Totales_<lang>.txt
%   CargoListas(cota,obj,datadir,desde,hasta) -> parsea lista_NOUN_*.txt,
%                                    filtra por frecuencia/cobertura/longitud
%   ColapsoMinusculas(obj)      -> junta 'Gato'/'gato' sumando series
%   SacoChirimbolos(language,obj) -> saca simbolos raros por idioma
%
% METODOS RELEVANTES PARA COMUNIDADES (variante "parametro de orden"):
%   ParOrdenPares, HaceLouvainPar, ArmaB_par, UneTodo, parsavePartial,
%   calcularTamanosComunidadesPorTiempo (duplicado del archivo suelto
%   Sustantivos/Code/calcularTamanosComunidadesPorTiempo.m)
%
% ENTRADA/SALIDA: ver la cabecera de ArmarTIMELINE.m en este mismo folder,
% y Sustantivos/Code/Original/README.md para el detalle de formatos.
%
% DEPENDENCIAS: GenLouvain (iterated_genlouvain) para los metodos de
% Louvain, Statistics Toolbox (hilbert, ode45) para los metodos de fase y
% del modelo dinamico.
% =====================================================================

classdef LoadFunc
    methods (Static)

        function TOT = CargoTotales(language)
            fname = ['/home/alepardo/CodigosLu/1-gramas/' language '/totalcounts-1.txt'];
            C = importdata(fname);C=C{1};%leo el archivo de totales
            temp = sscanf(C,'%f,%f,%f,%f');%lo parseo como numeros
            temp = reshape(temp,4,length(temp)/4)';%era una lista larga, la convierto en 4 columnas
            titulos = {'year' 'words' 'pages' 'books'};
            TOT = cell2struct(num2cell(temp)',titulos');%la convierto en un array de estructura
            %             index=[TOT.year]>=obj.desde & [TOT.year]<=obj.hasta;
            %             TOT=TOT(index);
            
        end
        
        function obj = ColapsoMinusculas(obj)
            [listaverbos,ia,ic] = unique({obj.word});
            indicesacumulados = accumarray(ic,1:length(ic),[],@(x) {sort(x)});
            indicescolapsar = find(arrayfun(@(x) length(x{1}),indicesacumulados)>1);
            indiceseliminar = [];
            for ind = 1:length(indicescolapsar)
                index = indicesacumulados{indicescolapsar(ind)};
                %acumulo en el primer indice
                for i = 2:length(index)
                    obj(index(1)).samples=obj(index(1)).samples+obj(index(i)).samples;
                    %                     obj.words(index(1)).books=obj.words(index(1)).books+obj.words(index(i)).books;
                    obj(index(1)).wordorig=[obj(index(1)).wordorig obj(index(i)).wordorig];
                end
                indiceseliminar = [indiceseliminar;  index(2:end)];
            end
            obj(indiceseliminar)=[];
            fprintf('Me quedan %d palabras despues de colapsar minusculas\n',length(obj))
            
        end
        
        function obj = SacoChirimbolos(language,obj)
            switch language
                case {'en2020','ae2020','be2020','en2012','ae2012','be2012','fe2020'}
                    out = regexp({obj.word},['[0-9.' char(39)  char(230) char(233) ']']);
                case {'es2020','es2012'}
                    out = regexp({obj.word},'[.*]');
                case {'al2020'}
                    out = regexp({obj.word},'[.*]');
                case {'it2020'}
                    out = regexp({obj.word},'[''.-*]');
                case {'fr2020'}
                    out = regexp({obj.word},['[0-9.*' char(339) ']']);
            end
            index = arrayfun(@(x) length(x{1})>0,out);
            obj(index) = [];
            fprintf('Me quedan %d palabras despues de sacar chirimbolos\n',length(obj))
        end
        
        function obj = CargoListas(cota,obj,datadir,desde,hasta)
            d = dir([datadir 'lista_nouns_*.txt']);
            for indfile = 1:length(d)
                filename = d(indfile).name;%sprintf('lista_NOUN_%02d.txt',indfile);
                fprintf('Open file %s\n',filename)
                fid = fopen([datadir filename]);
                while ~feof(fid)
                    tline = fgetl(fid);
                    indfirstspace = find(isspace(tline),1,'first');
                    scannedData = textscan(tline(indfirstspace+1:end), '%d,%d,%d') ;
                    wordorig = tline(1:indfirstspace-1);
                    word = lower(strrep(wordorig,'_NOUN',''));
                    years = scannedData{1};
                    samples = scannedData{2};
                    books = scannedData{3};
                    index = years>=desde & years<=hasta;
                    total = sum(samples(index));%solo sumo los años en el intervalo
                    if total>=cota && ... %pido que haya al menos 1e6 palabras
                            length(years(index))>=length(desde:hasta)*.95 && ... %que haya datos en 90% los años del rango
                            length(word)>1 && ... %que tenga al menos 2 letras
                            ~ismember(word(1),'0123456789') && ... % que el primer caracter sea una letra
                            ~ismember('.',word)
                        
                        aux = zeros(length(desde:hasta),1);
                        aux(ismember(desde:hasta,years(index))) = samples(index);
                        obj(end+1).word = word;
                        obj(end).wordorig = strrep(wordorig,'_NOUN','');
                        obj(end).samples = aux;
                        %%fprintf('f%02d %05d %20s:\t%d\n',indfile, length(obj), word, total)
                    end
                end
            end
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
       
        function ParPar = ParOrdenPares(OSC,frames,ancho)
            N = size(OSC,1);
            fase = unwrap(angle(hilbert(OSC')));
            ParPar = zeros(N,N,length(frames));
            evaluo = zeros(length(frames),ancho+1);
            for t = 1:length(frames)
                evaluo(t,:) = frames(t):(frames(t)+ancho);
            end
            
            for i = 1:(N-1)
                for j = (i+1):N
                    
                    par = abs(mean(exp(1i*fase(:,[i j])),2));
                    partime = par(evaluo);
                    if length(frames) == 1
                        ParPar(i,j,:) = mean(partime);
                        ParPar(j,i,:) = ParPar(i,j,:);
                    else
                        ParPar(i,j,:) = mean(partime,2);
                        ParPar(j,i,:) = ParPar(i,j,:);
                    end
                end
            end
        end
        
        function M = HaceLouvainPar(ParPar,gamma,frames)
            
            N = size(ParPar,1);
            T = length(frames);
            
            M = struct([]);
            
            Part = zeros(N,T);
            ncoms = 0;
            for t = 1:T
                ventana = squeeze(ParPar(:,:,t));
                B = LoadFunc.ArmaB_par(ventana,gamma);
                [S,~,~] = iterated_genlouvain(B,10000,0,0);
                Part(:,t) = S;
                ncoms = ncoms+length(unique(S));
            end
            %             Part = postprocess_ordinal_multilayer(Part(:),T);
            %             Part = reshape(Part,N,T);
            
            M(1).Particion = Part;
            M(1).gamma = gamma;
            M(1).ncoms = ncoms;
        end
        
        function B = ArmaB_par(metrica,gamma)
            k = sum(metrica,2);
            twom = sum(k);
            B = @(i) full(metrica(:,i)-gamma*(k*k(i))/twom);
        end
        
        function parsavePartial(fname,M,gamma,ancho,salto)
            save(fname,'M','gamma','ancho','salto')
        end
        
        function N = UneTodo(gammas,savedir)
            N = struct([]);
            %             SS = struct([]);
            
            for ind = 1:numel(gammas)
                load(sprintf('%sPartial_%i',savedir,ind))
                campos = fields(M);
                for c = 1:length(campos)
                    N(ind).(campos{c}) = M(1).(campos{c});
                end
            end
            
            %             SS(1).todo = N;
            %             SS(1).ancho = ancho;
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
        
        function [r_random, tau_random] = SampleRTauHopf(r_data, tau_data, N)
            % Filtrar puntos dentro de la región entre las curvas
            mask = tau_data >= 3 ./ r_data & tau_data <= 4.5 ./ r_data;
            r_filtered = r_data(mask);
            tau_filtered = tau_data(mask);
            
            % Preparar datos
            data = [r_filtered(:), tau_filtered(:)];
            
            % Estimar ancho de banda con ksdensity
            [~, ~, bw] = ksdensity(data);
            
            % Muestrear núcleos al azar
            idx = randi(size(data,1), N, 1);
            mu = data(idx,:);
            
            % Inicializar
            r_random = [];
            tau_random = [];
            
            % Repetir hasta obtener al menos N válidos
            while numel(r_random) < N
                samples = mvnrnd(mu, diag(bw.^2));
                r_tmp = samples(:,1);
                tau_tmp = samples(:,2);
                valid = tau_tmp >= 3 ./ r_tmp & tau_tmp <= 5 ./ r_tmp;
                r_random = [r_random; r_tmp(valid)];
                tau_random = [tau_random; tau_tmp(valid)];
            end
            
            % Seleccionar los primeros N válidos
            r_random = r_random(1:N);
            tau_random = tau_random(1:N);
        end
        
        function [r_random, tau_random] = SampleRTauHopfSimple(N)
            r_min = 1.2;
            r_max = 1.8;
            tau_min = 1;
            tau_max = 4;
            
            r_random = [];
            tau_random = [];
            % Repetir hasta obtener al menos N válidos
            while numel(r_random) < N
                
                r_tmp = r_min + (r_max-r_min).*rand(N,1);
                tau_tmp = tau_min + (tau_max-tau_min).*rand(N,1);
                valid = tau_tmp >= 3 ./ r_tmp & tau_tmp <= 4.5 ./ r_tmp;
                r_random = [r_random; r_tmp(valid)];
                tau_random = [tau_random; tau_tmp(valid)];
            end
            
            % Seleccionar los primeros N válidos
            r_random = r_random(1:N);
            tau_random = tau_random(1:N);
        end

        function tamanosComunidades = calcularTamanosComunidadesPorTiempo(S)
            [~, T] = size(S);  % Número de nodos y tiempo
            ncoms = max(S(:));
            tamanosComunidades = zeros(ncoms, T);  % Matriz para almacenar los tamaños de las comunidades
            
            for t = 1:T
                for comunidad = 1:ncoms
                    tamanosComunidades(comunidad, t) = sum(S(:, t) == comunidad);
                end
            end
    
        end
        
        function C = IntegroComunidadParOrd(trends, r_data, tau_data, conds, cis)
            N = size(trends,2);
            years = (1:size(trends,1)) + 1820 - 1;
            [rs, taus] = LoadFunc.SampleRTauHopf(r_data, tau_data, N);
            
            tspan = [years(1) years(end)];
            
            parStructs = struct('cond', [], 'cis' ,[], 'par', [], 'osc', []);  % acumulador de structs

            for cond = conds
                D = struct();
                name = cond{1};
                switch name
                    case 'NoTrend'
                        D = LoadFunc.runNoTrend(N, years, rs, taus, tspan, cis);
                    case 'TrendExp'
                        D = LoadFunc.runTrendExp(trends, N, years, rs, taus, tspan);
                    case 'TrendProm'
                        D = LoadFunc.runTrendProm(trends, N, years, rs, taus, tspan, cis);
                    case 'TrendInd'
                        D = LoadFunc.runTrendInd(trends, N, years, rs, taus, tspan);
                    otherwise
                        error(['Condición desconocida: ' name])
                end
                D.cond = name;
                parStructs(end+1) = D;
            end
            parStructs(1) = [];
            C = struct('indcom', [], 'N', N, 'rs', rs, 'taus', taus, 'par', parStructs);

        end
        
        function ci = genCI(base)
            ci = base * (1 + 0.8 * (rand(3,1) - 0.5));
        end
        
        function [oscy, cis] = IntegroComunidad(N, years, trendPerInd, rs, taus, tspan, cis)
            oscy = zeros(length(years), N);
%             cis = zeros(3,N);
            for i = 1:N
                trend = trendPerInd(:,i);
                ci = cis(:,i);
%                 ci = LoadFunc.genCI(trend(1));
                x = [taus(i), rs(i), ci'];
                [sol, t] = LoadFunc.LotkaVolterra(years, trend, x, tspan);
                y = interp1(t, sol(:,1), years);
                oscy(:,i) = y - trend';
                cis(:,i) = ci;
            end
        end
        
        function D = runNoTrend(N, years, rs, taus, tspan, cis)
            repes = 1;
            pars = zeros(repes, length(years));
            baseTrend = ones(length(years), 1);
            trendMatrix = repmat(baseTrend, 1, N);
%             cis = [];
            
            for r = 1:repes
                [oscy, ci_tmp] = LoadFunc.IntegroComunidad(N, years, trendMatrix, rs, taus, tspan, cis);
                par = LoadFunc.ParOrdenOsc(oscy');
                assert(length(par) == length(years), 'Mal traspuesto');
                pars(r,:) = par;
%                 cis = [cis, ci_tmp];
            end
            D.osc = oscy;
            D.cis = cis;
            D.par = pars;
        end
        
        function D = runTrendExp(trends, N, years, rs, taus, tspan)
            for i = 1:N
                if min(trends(:,i))<0
                    trends(:,i) = trends(:,i)-min(trends(:))*1.01;
                end
            end
            repes = 100;
            pars = zeros(repes, length(years));
            cis = [];
            for r = 1:repes
                [oscy, ci_tmp] = LoadFunc.IntegroComunidad(N, years, trends, rs, taus, tspan);
                par = LoadFunc.ParOrdenOsc(oscy');
                assert(length(par) == length(years), 'Mal traspuesto');
                pars(r,:) = par;
                cis = [cis, ci_tmp];
            end
            D.cis = cis;
            D.par = pars;
        end
        
        function D = runTrendProm(trends, N, years, rs, taus, tspan, cis)
            trends = trends./max(trends);
            meanTrend = mean(trends, 2);
            if min(meanTrend) < 0
                meanTrend = meanTrend - min(meanTrend) * 1.01;
            end
            trendMatrix = repmat(meanTrend, 1, N);
            repes = 1;
%             cis = [];
            for r = 1:repes
                [oscy, ci_tmp] = LoadFunc.IntegroComunidad(N, years, trendMatrix, rs, taus, tspan, cis);
                par = LoadFunc.ParOrdenOsc(oscy');
                assert(length(par) == length(years), 'Mal traspuesto');
                pars(r,:) = par;
%                 cis = [cis, ci_tmp];
            end
            D.osc = oscy;
            D.cis = cis;
            D.par = pars;
        end
        
        function D = runTrendInd(trends, N, years, rs, taus, tspan)
            pars = zeros(N, length(years));
            cis = [];
            
            for i = 1:N
                trend = trends(:,i);
                if min(trend) < 0
                    trend = trend - min(trend) * 1.01;
                end
                trendMatrix = repmat(trend, 1, N);
                [oscy, ci_tmp] = LoadFunc.IntegroComunidad(N, years, trendMatrix, rs, taus, tspan);
                par = LoadFunc.ParOrdenOsc(oscy');
                assert(length(par) == length(years), 'Mal traspuesto');
                pars(i,:) = par;
                cis = [cis, ci_tmp];
            end
            
            D.cis = cis;
            D.par = pars;
        end

        
        function C = IntegroComunidadesKuramoto(mytrends,r_data,tau_data,Conex,mlf1,mlf2,mlf3,T)
            Ncom = size(mytrends,2);
            years = (1:size(mytrends,1)) + 1820 - 1;
%             [rs, taus] = LoadFunc.SampleRTauHopf(r_data, tau_data, Ncom);
            [rs, taus] = LoadFunc.SampleRTauHopfSimple(Ncom);
            alphas = 2./taus;
            tspan = [years(1) years(end)];
            cipol = LoadFunc.CiPol(T,rs,alphas,mytrends);
            cipol = cipol(:);
            
            opts = odeset('RelTol',1e-5,'AbsTol',1e-5);
            [tpol,ypol] = ode45(@(t,y) LoadFunc.Acoplado(t,y,rs,alphas,...
                mytrends,years,mlf1,mlf2,mlf3,Ncom,Conex)...
                ,tspan,cipol,opts);
            
            oscypolar = zeros(Ncom,length(years));
            xpolars = zeros(Ncom,length(years));
            for indp = 1:Ncom
                r = rs(indp);
                alpha = alphas(indp);
                mytrend = mytrends(:,indp);
                
                radio = interp1(tpol,ypol(:,1+(indp-1)*3),years);
                tita = interp1(tpol,ypol(:,2+(indp-1)*3),years);
                w = interp1(tpol,ypol(:,3+(indp-1)*3),years);
                
                xpolar = LoadFunc.Pol2Real(radio,tita,w,mytrend,r,alpha,T);
                xpolar(isnan(xpolar)) = 0;
                xpolars(indp,:) = xpolar;
                trendy = LoadFunc.SacoTrend(xpolar);
                oscypolar(indp,:) = xpolar-trendy;
            end
            par = LoadFunc.ParOrdenOsc(oscypolar);
            assert(length(par) == length(years), 'Mal traspuesto');
            C = struct('indcom', [], 'N', Ncom, 'rs', rs, 'taus', taus,...
                'ci',cipol,'par', par, 'acople', [],'osc',oscypolar, 'serie' ,xpolars);
        end
        
        function dydt = Acoplado(t,y,rs,alphas,mytrend,years,mlf1,mlf2,mlf3,Ncom,C)
            
            
            dydt = zeros(Ncom*3,1);
            
            radios = y(1+(0:(Ncom-1))*3);
            titas = y(2+(0:(Ncom-1))*3);
            ws = y(3+(0:(Ncom-1))*3);
            
            for indp = 1:Ncom
                [k,kpunto] = LoadFunc.myinterp1(years,mytrend(:,indp),t);
                
                radio = radios(indp);
                tita = titas(indp);
                w = ws(indp);
                                
                r = rs(indp);
                alpha = alphas(indp);
                
                dydt(1+(indp-1)*3) = mlf1(alpha,k,kpunto,r,radio,tita,w);
                dydt(2+(indp-1)*3) = mlf2(alpha,k,kpunto,r,radio,tita,w)...
                    +sum(C(indp,:)'.*(sin(titas-tita)))/Ncom;
                dydt(3+(indp-1)*3) = mlf3(alpha,k,kpunto,r,radio,tita,w);
            end
        end
        
        function out = EvaluoMLF(mlf,alpha,k,kpunto,r,radio,tita,w)
            out = mlf(alpha,k,kpunto,r,radio,tita,w);
        end
        
        function Tval = EvaluoT(T,r,alpha)
            Tval = eval(T);
        end
        
        function x = Pol2Real(radio,tita,w,mytrend,rs,alphas,T)
            a = radio.*cos(tita);
            b = radio.*sin(tita);
            u = a+1i*b;
            v = a-1i*b;
            
            Tval = LoadFunc.EvaluoT(T,rs,alphas);
            x = real(Tval(1,:)*[u;v;w]+mytrend');
        end
        
        function [cipols,ci] = CiPol(T,rs,alphas,mytrends)
            N = size(mytrends,2);
            cipols = zeros(3,N);
            ci = zeros(3,N);
            for indp = 1:N
                r = rs(indp);
                alpha = alphas(indp);
                mytrend = mytrends(:,indp);
%                 azar = [0;0;0];
%                 while azar(1)<5E-7 || azar(1)>1E-4
                    azar = mytrend(1) * (1 + 0.8 * (rand(3,1) - 0.5));
%                 end
                ci(:,indp) = azar;
                Tval = LoadFunc.EvaluoT(T,r,alpha);
                T1 = inv(Tval);
                ciuvw = T1*(ci(:,indp)-mytrend(1));
                cipols(:,indp) = [abs(ciuvw(1));...
                    atan2(imag(ciuvw(1)),real(ciuvw(1)));...
                    ciuvw(3)];
            end
        end
        
        function [k,kpunto] = myinterp1(x,y,xq)
            
            if xq<x(1) || xq>x(end)
                k = NaN;
                kpunto = NaN;
                return
            end
            
            epsilon = 0.000001;
            
            if xq <= x(1)+epsilon
                y1 = y(1);
                [~,kpunto] = interp1p(x,y,xq+2*epsilon);
                k = y1;
            elseif xq >= x(end)-epsilon
                [~,kpunto] = interp1p(x,y,xq-2*epsilon);
                y2 = y(end);
                k = y2;
            else
                y1 = interp1p(x,y,xq-epsilon);
                y2 = interp1p(x,y,xq+epsilon);
                k = (y2+y1)/2;
                kpunto = (y2-y1)/(2*epsilon);
            end
            
            function [yq, pend] = interp1p(x,y,xq)
                inddesde = find(x<xq,1,'last');
                indhasta = find(x>xq,1,'first');
                pend = (y(indhasta)-y(inddesde))/(x(indhasta)-x(inddesde));
                yq = y(inddesde) + pend*(xq-x(inddesde));
            end
            
            
        end

        function [trendy,y0] = SacoTrend(y0)
            
            numpeaks = zeros(1,21);
            x = reshape(y0,length(y0),1);
            for count = 1:length(numpeaks)
                omegatrend = 0.0195-0.0005*(count-1);
                trendx = autotrend(x,floor(length(x)/2),omegatrend);
                pks = findpeaks(trendx);
                numpeaks(count) = length(pks);
            end
            
            [~,mindex] = min(numpeaks);
            omegatrend = 0.0195-0.0005*(mindex-1);
            trendy = autotrend(x,floor(length(x)/2),omegatrend);
            trendy(isnan(trendy)) = 0;
            trendy = reshape(trendy,size(y0));
            
        end
        
        
        
                
        function handles = HaceFiguras(fig,nfilas,ncols)
            figure(fig)
            clear handles
            %             seph = 0.025;
            seph = 0.06;
            sepv = 0.125;
            sepv = 0.08;
            bordeizq = 0.05;
            bordesup = 0.08;
            bordeder = 0.02;
            bordeinf = .11;
            %             bordeinf = .07;
            ancho = (1-bordeizq-seph*(ncols-1)-bordeder)/ncols;
            alto = (1-bordeinf-sepv*(nfilas-1)-bordesup)/nfilas;
            if nfilas == 1
                for i = 1:ncols
                    sepv = 0.05;
                    bordeizq = 0.04;
                    bordeinf = .15;
                    seph = 0.03;
                    ancho = (1-bordeizq-seph*(ncols-1)-bordeder)/ncols;
                    alto = (1-bordeinf-sepv*(nfilas-1)-bordesup)/nfilas;
                    handles(i) = axes('position',[bordeizq+(i-1)*(seph+ancho) bordeinf ancho alto]);
                end
            elseif ncols ~= 1
                for i = 1:ncols
                    handles(i)       = axes('position',[bordeizq+(i-1)*(ancho+seph) bordeinf+1*(sepv+alto) ancho alto]);
                    handles(i+ncols) = axes('position',[bordeizq+(i-1)*(ancho+seph) bordeinf+0*(sepv+alto) ancho alto]);
                end
            elseif ncols == 1
                for i = 1:nfilas
                    sepv = 0.05;
                    bordeizq = 0.13;
                    ancho = (1-bordeizq-seph*(ncols-1)-bordeder)/ncols;
                    alto = (1-bordeinf-sepv*(nfilas-1)-bordesup)/nfilas;
                    handles(i) = axes('position',[bordeizq bordeinf+(nfilas-i)*(sepv+alto) ancho alto]);
                end
                
                
            end
        end
        
        function CampMain = ExtraeCampos(semantic,min_camp)
            campos = cellfun(@(x) strsplit(x, ' / '),...
                semantic.SemanticField,'UniformOutput',0);
            campos = unique([campos{:}]);
            Camp = struct([]);
            for i = 1:length(campos)
                campo = campos{i};
                Camp(i).campo = campo;
                count = sum(cellfun(@(x) any(strcmp(strtrim(split(x, '/')), campo)),...
                    semantic.SemanticField));
                Camp(i).count = count;
            end
            CampMain = Camp([Camp.count]>=min_camp);
            [~,indsort] = sort([CampMain.count],'descend');
            CampMain = CampMain(indsort);
        end
        
        function Msub = AgregaCampoSem(Msub,semantic)
            
            for i = 1:length(Msub)
                idx = Msub(i).Com;
                base = Msub(i).Base;
                inds = strcmp(semantic.Base,base) & semantic.Rank==idx;
                campo = semantic.SemanticField{inds};
                parts = strsplit(campo, ' / ');
                Msub(i).Campo1 = parts{1};
                if length(parts)>1
                    Msub(i).Campo2 = parts{2};
                else
                    Msub(i).Campo2 = '';
                end
            end
            if isfield(Msub,'Campo')
                Msub = rmfield(Msub,'Campo');
            end
        end
        
        function R = ArmaStructR(Msub,p_min)
            R = struct([]);
            for i = 1:2:length(Msub)
                R(end+1).Base = Msub(i).Base;
                R(end).Com = Msub(i).Com;
                R(end).Tam = Msub(i).Tam;
                R(end).Campo1 = Msub(i).Campo1;
                R(end).Campo2 = Msub(i).Campo2;
            end
            for i = 1:length(R)
                pLcE = [Msub(strcmp({Msub.Direccion},'LcE') &...
                    [Msub.Com]==R(i).Com & strcmp({Msub.Base},R(i).Base)).P_valor]<p_min;
                pEcL = [Msub(strcmp({Msub.Direccion},'EcL') &...
                    [Msub.Com]==R(i).Com & strcmp({Msub.Base},R(i).Base)).P_valor]<p_min;
                if pEcL && pLcE
                    R(i).Dir = 'Feed';
                elseif pEcL
                    R(i).Dir = 'EcL';
                elseif pLcE
                    R(i).Dir = 'LcE';
                else
                    R(i).Dir = 'Nada';
                end
            end
        end
        
        function CampMain = TestHiperSem(CampMain,R,leyendas,p_min_sem)
            cuantosCamp = length(CampMain);
            N = length(R);      % total de comunidades
            [CampMain.DirTest] = deal([]);
            [CampMain.p_val] = deal([]);
            for c = 1:cuantosCamp
                campo = CampMain(c).campo;
                n = CampMain(c).count;
                for ley = 1:length(leyendas)
                    dir = strcmp({R.Dir},leyendas{ley});
                    campos1 = {R(dir).Campo1};
                    campos2 = {R(dir).Campo2};
                    k = sum(strcmp(campos1, campo)) + sum(strcmp(campos2, campo));
                    K = sum(dir);
                    if k>0
                        pval = hygecdf(k-1, N, K, n, 'upper');
                        if pval<p_min_sem
                            CampMain(c).DirTest = leyendas{ley};
                            CampMain(c).p_val = pval;
                        end
                    end
                end
            end
        end
        
        function CampMain = TestHiperSem2(CampMain,R,leyendas,p_min_sem)
            cuantosCamp = length(CampMain);
            N = length(R);      % total de comunidades
%             [CampMain.DirTest] = deal([]);
%             [CampMain.p_val] = deal([]);
            for c = 1:cuantosCamp
                campo = CampMain(c).campo;
                n = CampMain(c).count;
                for ley = 1:length(leyendas)
                    dir = strcmp({R.Dir},leyendas{ley});
                    campos1 = {R(dir).Campo1};
                    campos2 = {R(dir).Campo2};
                    k = sum(strcmp(campos1, campo)) + sum(strcmp(campos2, campo));
                    K = sum(dir);
                    if k>0
                        pval = hygecdf(k-1, N, K, n, 'upper');
                        if pval<p_min_sem
                            CampMain(c).(leyendas{ley}) = CampMain(c).(leyendas{ley})+1;
                        end
                    end
                end
            end
        end
        
        function parsaveST(fname,ST)
            save(fname,'ST','-v7.3')
        end
        
        function AnotaIndicesEnBarras(Msub, LcE, Feed, EcL,Nada, indb)
            %     direcciones = {'LcE', 'Feed', 'EcL'};
            tipos = {LcE, Feed, EcL, Nada};
            
            acumulado = 0;
            for i = [1 2 3]%length(tipos)
                mask = tipos{i};
                if ~any(mask)
                    continue
                end
                impares = 1:2:length(Msub);
                indices = [Msub(impares(mask)).Com];  % Extrae los .Com donde el test se cumple
                txt = sprintf('%d ', indices);
                txt(end) = [];  % quitar espacio final
                txt = strjoin(arrayfun(@num2str, indices, 'UniformOutput', false), ' - ');
                y_pos = acumulado + sum(mask)/2;  % centro de la barra actual
                x_pos = indb;
                
                text(x_pos, y_pos, txt, ...
                    'HorizontalAlignment','center', ...
                    'FontSize',8, ...
                    'Color','k', ...
                    'Rotation',90, ...
                    'Interpreter','none');
                
                acumulado = acumulado + sum(mask);  % acumula altura para próxima barra
            end
        end
        
        function color = Colores(base)
            colores = [
                [0.498, 0.784, 1];   % Azul claro
                [0.05 0.05 0.95];
                [0.1, 0.1, 0.459]; % Azul oscuro brillante
                [0.886, 0.290, 0.200]; % Rojo
                [0.173, 0.627, 0.173]; % Verde
                [1, 0.498, 0.059];   % Naranja
                [0.581, 0.204, 0.741]  % Morado
                ];
                %[0.275, 0.514, 0.705]; % Azul intermedio
            switch base
                case 'American'
                    color = colores(2,:);
                case 'British'
                    color = colores(3,:);
                case 'COHA'
                    color = colores(1,:);
                case 'German'
                    color = colores(5,:);
                case 'Italian'
                   color =  colores(6,:);
                case 'French'
                    color = colores(7,:);
                case 'Spanish'
                    color = colores(4,:);
                otherwise
                    color = [0 0 0];
            end


        end

        function ST = parloadLK(fname)
            load(fname)
        end
    end
end