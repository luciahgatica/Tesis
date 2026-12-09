% =====================================================================
% ARCHIVO ORIGINAL (copia sin cambios, solo se agrego esta cabecera).
% =====================================================================
% QUE ES: metrica de post-analisis, independiente del metodo de deteccion
% de comunidades usado (sirve igual para Louvain simple/multicapa o para
% clustering jerarquico) -- cuenta cuantas palabras hay en cada comunidad,
% en cada ventana temporal.
% ENTRADA: S = Particion (N palabras x T ventanas), el indice de comunidad
% (entero 1..k) de cada palabra en cada ventana -- mismo formato que
% produce AuxFuncLouv.HaceLouvainCorrDist/ArmaB o cluster() del jerarquico.
% SALIDA: matriz (n_comunidades x T), tamanosComunidades(c,t) = cantidad
% de palabras en la comunidad c durante la ventana t.
% =====================================================================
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