


% =====================================================================
% ARCHIVO ORIGINAL (copia sin cambios, solo se agrego esta cabecera).
% =====================================================================
% QUE ES: calcula la modularidad Q de Newman-Girvan de una particion en
% cada ventana temporal, usando la MISMA matriz de similitud (correlacion
% desplazada a [0,2], diagonal en 0) que arman AuxFuncLouv.ArmaB_corr y
% las demas funciones de Louvain de este folder -- sirve para comparar
% que tan "buena" es una particion (mas alto = comunidades mas separadas
% entre si), sea cual sea el metodo que la produjo.
%
% ENTRADA:
%   S        Particion (N palabras x T ventanas), indice de comunidad
%   OSC      serie completa (N palabras x T_anios), ej. TIMELINE.smoothed
%   frames   anio de inicio de cada ventana (mismo `frames` usado para
%            construir la particion, ver AuxFuncLouv/LouvainCluster.m)
%   aniosref vector de anios que corresponde a las columnas de OSC
%   ancho    ancho de ventana en anios
%
% SALIDA: modularidades (1 x T), Q de cada ventana.
%
% NOTA: el `fprintf` de la linea 36 imprime una linea POR PALABRA Y POR
% VENTANA (i.e. N*T lineas) -- para bases de varios miles de palabras esto
% ensucia la consola bastante; se dejo tal cual porque es el original.
% =====================================================================
function modularidades = calcularModularidades(S,OSC,frames,aniosref,ancho)
    [N, T] = size(S); % N: número de nodos, T: número de particiones
    
    modularidades = zeros(1, T);
    
    indtriu = logical(triu(ones(N),1));
    
    for t = 1:T
        Q = 0;
        anioi = find(aniosref==frames(t));
        corre = corr(OSC(:,anioi:(anioi+ancho))');
        corre = corre+1;
        corre = corre-diag(diag(corre));
        ki = sum(corre);
        m = sum(ki);
        
%         indcoms = unique(S(:,t));
%         for c = 1:length(indcoms)
%             fprintf('%i/%i %i/%i\n',t,T,c,length(indcoms))
%             com = indcoms(c);
%             ipal = S(:,t)==com;
%             q = 0;
%             for i = 1:length(ipal)-1
%                 for j = (i+1):length(ipal)
%                     q = q+corre(ipal(i),ipal(j))-ki(ipal(i))*ki(ipal(j))/(m);
%                 end
%             end
%             Q = Q+2*q;
%         end
        
        
        for i = 1:N
            fprintf('%i/%i %i/%i\n',t,T,i,N)
            icom = S(i,t)==S(:,t);
            Q = Q + sum(corre(i,icom)-ki(i)*ki(icom)/m);
        end
        modularidades(t) = Q/m; % Calcular modularidad
    end
end
