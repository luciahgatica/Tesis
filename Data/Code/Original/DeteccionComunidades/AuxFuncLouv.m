% =====================================================================
% ARCHIVO ORIGINAL (copia sin cambios de codigo, solo se agrego esta
% cabecera; la LOGICA es identica a Sustantivos/Code/AuxFuncLouv.m).
% =====================================================================
%
% QUE ES: la clase con TODAS las variantes de deteccion de comunidades
% por Louvain que usa el pipeline sobre datos reales de palabras (no
% simulaciones). Metodos mas importantes:
%
%   ArmaB(OSC,frames,ancho,gamma,omega)
%       -> Louvain MULTICAPA real (multilayer/multislice, Mucha et al.
%          2010): arma la matriz de modularidad supra-adjacency completa
%          (N*T x N*T) con las ventanas temporales acopladas entre si por
%          `omega` (acople "ordinal": cada ventana solo se acopla con la
%          anterior y la siguiente, via spdiags en las diagonales +-N).
%          Se resuelve UNA sola vez con iterated_genlouvain sobre todo el
%          supergrafo. Devuelve la funcion B (no la particion todavia).
%
%   HaceLouvainCorrDist(osc,gamma,frames,ancho,metodo)
%       -> Louvain SIMPLE: cada ventana se resuelve por separado (sin
%          acople), con la matriz de similitud armada por ArmaB_corr
%          (correlacion) o ArmaB_dist (distancia euclidea + saturacion al
%          percentil 99), segun el parametro `metodo`. Es lo que llama
%          LouvainCluster.m (mismo folder).
%
%   HaceLouvainPar / ArmaB_par
%       -> variante que usa el PARAMETRO DE ORDEN DE FASE (Kuramoto) en
%          vez de correlacion como medida de similitud entre palabras
%          (ver tambien LoadFunc.ParOrdenPares en ArmadoDeBases/LoadFunc.m,
%          que arma el `ParPar` que recibe esta funcion).
%
%   UneTodo / parsavePartial
%       -> pegan los resultados parciales que se guardan por separado
%          cuando se corre en paralelo con `parfor` (ver LouvainCluster.m).
%
%   EscribeFiles / HaceLouvainFiles / ColAA / ColK / ColOm / parsaveAA / parsaveK
%       -> variante experimental que arma la red multicapa escribiendo
%          columnas de la matriz a archivos .csv en disco en vez de tenerla
%          en memoria (para redes demasiado grandes) -- no se usa en el
%          pipeline principal, se dejo por completitud.
%
% ENTRADA ESPERADA: series de palabras ya armadas (TIMELINE.trend o
% .smoothed, ver ArmadoDeBases/), como matriz (N palabras x T anios).
%
% DEPENDENCIAS: toolbox externo GenLouvain (iterated_genlouvain),
% https://github.com/GenLouvain/GenLouvain.
%
% Ver Sustantivos/Code/Pipeline/matlab/community_louvain_simple.m y
% community_louvain_multilayer.m para una reimplementacion limpia y
% documentada de ArmaB/HaceLouvainCorrDist, y
% Sustantivos/Code/Original/README.md para el detalle de formatos.
% =====================================================================

classdef AuxFuncLouv
    methods (Static)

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
        
        function M = HaceLouvain(B,gamma,omega,N,T)
            M = struct([]);
            
            [Ssin,Q,n_it] = iterated_genlouvain(B,10000,0,0);
%             S = postprocess_ordinal_multilayer(Ssin,T);
%             S = reshape(S,N,T);
%             S_sort = sort_ordinal(S);
%             ncoms = length(unique(S));
            
            M(1).S_sin_post = Ssin;
            M(1).S = [];
            M(1).sort = [];
            M(1).Q = Q;
            M(1).n_it = n_it;
            M(1).gamma = gamma;
            M(1).omega = omega;
            M(1).ncoms = [];
        end
        
        function B = ArmaB(OSC,frames,ancho,gamma,omega)
            N = size(OSC,1);
            T = length(frames);
            gamma = repmat(gamma,T,1);
            
            ii=[]; jj=[]; vv=[];
            ki=[]; kj=[]; kv=[];
            for s = 1:T
                hasta = frames(s)+ancho;
                if hasta>size(OSC,2)
                    ventana = OSC(:,frames(s):end)';
                else
                    ventana = OSC(:,frames(s):hasta)';
                end
                corre = corr(ventana);
                corre = corre+1;
                corre = corre-diag(diag(corre));
                corre(isnan(corre)) = 0;
                
                indx = (1:N)'+(s-1)*N;
                [i,j,v] = find(corre);
                ii = [ii;indx(i)]; jj = [jj;indx(j)]; vv = [vv;v];
                k = sum(corre);
                mm = sum(k);
                ki = [ki;indx];
                kj = [kj;ones(N,1)*s];
                kv = [kv;k(:)./mm];
            end
            
            clearvars A
            AA = sparse(ii,jj,vv,N*T,N*T);
            K = sparse(ki,kj,kv,N*T,T);
            clear ii jj vv ki kj kv
            kvec = full(sum(AA));
            AA = AA + omega*spdiags(ones(N*T,2),[-N,N],N*T,N*T);
            B = @(i) AA(:,i) - gamma(ceil(i/(N+eps)))*K(:,ceil(i/(N+eps)))*kvec(i);
        end
        
        function M = HaceLouvainCorrDist(osc,gamma,frames,ancho,metodo)
            
            N = size(osc,1);
            T = length(frames);
            
            M = struct([]);
            
            Part = zeros(N,T);
            
            for t = 1:T
                hasta = frames(t)+ancho;
                if hasta>size(osc,2)
                    ventana = osc(:,frames(t):end)';
                else
                    ventana = osc(:,frames(t):hasta)';
                end
                if strcmp(metodo,'Corr')
                    B = AuxFuncLouv.ArmaB_corr(ventana,gamma);
                elseif strcmp(metodo,'Dist')
                    B = AuxFuncLouv.ArmaB_dist(ventana,gamma);
                else
                    error('Metodo no definido')
                end
                    
                [S,~,~] = iterated_genlouvain(B,10000,0,0);
                Part(:,t) = S;
            end
%             Part = postprocess_ordinal_multilayer(Part(:),T);
%             Part = reshape(Part,N,T);
            ncoms = length(unique(Part));
            M(1).Particion = Part;
            M(1).gamma = gamma;
            M(1).ncoms = ncoms;
        end
        
        function B = ArmaB_corr(ventana,gamma)
            corre = corr(ventana);
            corre(corre<0) = 0;
            corre = (corre+1);
            corre = corre-diag(diag(corre));
            corre(isnan(corre)) = 0;
            corre(corre==Inf) = 0;
            corre = corre-diag(diag(corre));
%             for i = 1:(size(corre,1)-1)
%                 for j = (i+1):size(corre,1)
%                     corre(j,i) = corre(i,j);
%                 end
%             end
            
            
            k = sum(corre,2);
            twom = sum(k);
            
            B = @(i) full(corre(:,i)-gamma*(k*k(i))/twom);
        end

        function B = ArmaB_dist(ventana,gamma)
            D = pdist2(ventana',ventana','euclidean');
            
            ind = logical(triu(ones(size(ventana,2)),1));
            corre = 1 ./ (0 + D);  % valores altos = más similares
            corre(isnan(corre)) = 0;
            corre(corre==Inf) = 0;
            corre = corre-diag(diag(corre));
            cuantil = quantile(corre(ind),0.99);
            corre(corre>=cuantil) = cuantil;
            corre = corre./cuantil;
            corre = corre-diag(diag(corre));
%             for i = 1:(size(corre,1)-1)
%                 for j = (i+1):size(corre,1)
%                     corre(j,i) = corre(i,j);
%                 end
%             end
            
            k = sum(corre,2);
            twom = sum(k);
            
            B = @(i) full(corre(:,i)-gamma*(k*k(i))/twom);
        end

        
        function M = HaceLouvainPar(ParPar,gamma,frames)
            
            N = size(ParPar,1);
            T = length(frames);
            
            M = struct([]);
            
            Part = zeros(N,T);
            ncoms = 0;
            for t = 1:T
                ventana = squeeze(ParPar(:,:,t));
                B = AuxFuncLouv.ArmaB_par(ventana,gamma);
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
        
        function ParPar = ParOrdenPares2(OSC,frames,ancho)
            N = size(OSC,1);
            
            ParPar = zeros(N,N,length(frames));
            for t = 1:length(frames)
                evaluo = frames(t):(frames(t)+ancho);
                oscy = OSC(:,evaluo);
                oscy = oscy-mean(oscy,2);
                oscy = oscy./max(abs(oscy),[],2);
                fase = unwrap(angle(hilbert(oscy')));
                for i = 1:(N-1)
                    for j = (i+1):N
                        par = abs(mean(exp(1i*fase(:,[i j])),2));
                        ParPar(i,j,t) = mean(par);
                        ParPar(j,i,t) = ParPar(i,j,t);
                    end
                end
            end
        end
        
        function parsavePartial(fname,M,gamma,ancho,salto)
            save(fname,'M','gamma','ancho','salto')
        end
        
        function [orden,nacimientos,muertes] = Ordena(tams)
            ncoms = size(tams,1);
            nacimientos = zeros(1,ncoms);
            muertes = zeros(1,ncoms);
            for i = 1:ncoms
                muertes(i) = find(tams(i,:)>0,1,'last');
                nacimientos(i) = find(tams(i,:)>0,1,'first');
            end
            orden = [];
            nac_unique = unique(nacimientos);
            for i = 1:length(nac_unique)
                muerte = muertes(nacimientos==nac_unique(i));
                [~,indsort] = sort(muerte,'ascend');
                orden(end+1:end+length(muerte)) = indsort+...
                    find(nacimientos==nac_unique(i),1,'first')-1;
            end
        end
        
        function [pendientes,errores] = Zipf(tams,mincom)
            
            if ~exist('mincom','var')
                mincom = 1;
            end
            
            T = size(tams,2);
            
            pendientes = nan(1,T);
            errores = nan(1,T);
            for t = 1:T
                tams_t = tams(:,t);
                tams_t(tams_t<mincom) = [];
                tams_t = sort(tams_t,'descend');
                x = 1:length(tams_t);
                mdl = fitlm(log10(x),log10(tams_t)');
                pendientes(t) = mdl.Coefficients.Estimate(2);
                errores(t) = mdl.Coefficients.SE(2);
            end
        end
        
        function [par,ang] = ParOrden(osc)
%             Ncom = size(osc,1);
%             angulo = angle(hilbert(osc'));
%             rhox = sum(cos(angulo),2);
%             rhoy = sum(sin(angulo),2);
%             [ang,rho] = cart2pol(rhox,rhoy);
%             par = rho/Ncom;
            
            fase = unwrap(angle(hilbert(osc')));
            par = abs(mean(exp(1i*fase),2));
        end

        
        function EscribeFiles(OSC,frames,ancho,saveaux)
            tstart = tic;
            N = size(OSC,1);
            T = length(frames);
            for s = 1:T
                ventana = OSC(:,frames(s):(frames(s)+ancho))';
                
                corre = corr(ventana);
                corre = corre+1;
                corre = corre-diag(diag(corre));
                tstart2 = tic;
                parfor col = 1:N
                    columna = corre(:,col);
                    
                    Aaux = zeros(N*T,1);
                    indcol = (s - 1) * N + col;
                    fila = (1:N)+(ceil(indcol/N)-1)*N;
                    Aaux(fila) = columna;
                    
                    AuxFuncLouv.parsaveAA(sprintf('%sCorre_%i.csv',...
                        saveaux,indcol),Aaux)
                end
                fprintf('%i/%i %i s\n',s,T,toc(tstart2))
                k = sum(corre);
                mm = sum(k);
                k = k(:)./mm;
                Kaux = zeros(N*T,1);
                
                fila = (N*(s-1)+1):(N*s);
                Kaux(fila) = k;
                AuxFuncLouv.parsaveK(sprintf('%sK_%i.csv',saveaux,s),Kaux)
            end
            cc = clock;
            fprintf('Termina guardar files %1.1f min %02g:%02g:%02g\n',...
                toc(tstart)/60,cc(4),cc(5),round(cc(6)))
        end
        
        function M = HaceLouvainFiles(gamma,omega,N,T,saveaux)
            
            gamma = repmat(gamma,T,1);
            M = struct([]);
            
            kvec = zeros(1,N*T);
            for s = 1:length(kvec)
                kvec(s) = sum(AuxFuncLouv.ColAA(s,saveaux));
                if s<=N || s>=(N*T-N)
                    kvec(s) = kvec(s)-omega;
                else
                    kvec(s) = kvec(s)-2*omega;
                end
            end
            
            B = @(i) AuxFuncLouv.ColAA(i,saveaux) + ...
                AuxFuncLouv.ColOm(indcol,omega,N,T) - ...
                gamma(ceil(i/(N+eps)))*AuxFuncLouv.ColK(ceil(i/(N+eps)),saveaux)*kvec(i);
            
            S = iterated_genlouvain(B,N,0,0);
            S = reshape(S,N,T);
            S_sort = sort_ordinal(S);
            ncoms = length(unique(S));
            M(1).S = S;
            M(1).sort = S_sort;
            M(1).gamma = unique(gamma);
            M(1).omega = omega;
            M(1).ncoms = ncoms;
        end
        
        function Aaux = ColAA(indcol,fname)
            
%             Aaux = zeros(N*T,1);
            fid = fopen(sprintf('%sCorre_%i.csv',fname,indcol));
            a = textscan(fid,'%f64');
            Aaux = a{1};
%             load(sprintf('%sCorre_%i_%i',fname,indcol,ind),'columna')
%             
%             fila = (1:N)+(ceil(indcol/N)-1)*N;
%             Aaux(fila) = columna;
%             if (indcol-N)>0
%                 ind1 = indcol-N;
%             else
%                 ind1 = [];
%             end
%             
%             if (N+indcol)<=N*T
%                 ind2 = N+indcol;
%             else
%                 ind2 = [];
%             end
%             
%             Aaux([ind1 ind2]) = omega;
            
        end
        
        function Kaux = ColK(indcol,fname)
            
            fid = fopen(sprintf('%sK_%i.csv',fname,indcol));
            a = textscan(fid,'%f64');
            Kaux = a{1};
%             load(sprintf('%sK_%i_%i',fname,indcol,ind),'k')
%             fila = (N*(indcol-1)+1):(N*indcol);
%             Kaux(fila) = k;
        end
        
        function Omaux = ColOm(indcol,omega,N,T)
            aux = omega*spdiags(ones(N*T,2),[-N,N],N*T,N*T);
            Omaux = aux(:,indcol);
        end

        
        function parsaveAA(fname,columna)
            dlmwrite(fname,columna,'precision',12)
        end

        function parsaveK(fname,k)
            dlmwrite(fname,k,'precision',12)
        end
        
        
    end
end
