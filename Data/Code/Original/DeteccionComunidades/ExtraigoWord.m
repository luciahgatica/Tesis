% =====================================================================
% ARCHIVO ORIGINAL (copia sin cambios de codigo, solo se agrego esta
% cabecera; la LOGICA es identica a Sustantivos/Code/ExtraigoWord.m).
% =====================================================================
%
% QUE ES: otra bitacora en celdas (%%), de una etapa mas vieja/exploratoria
% del proyecto (rutas y nombres de archivo distintos a los de
% ArmarTIMELINE.m -- usa TIMELINE_ALL, TIMELINE.words en vez de
% TIMELINE(i), etc; parece ser de antes de que se estandarizara el
% formato TIMELINE_<Base>_3.mat). Se incluye igual porque tiene el
% clustering JERARQUICO POR VENTANA DESLIZANTE (a diferencia de
% AnalisisComsTrends.m, que en su mayoria hace una unica particion
% global) -- si buscas ese caso especifico, es el archivo relevante.
%
% MAPA DE CELDAS:
%   L1     "extraigo una palabra en particular" -- prueba de SSA + pasabajos
%          sobre una sola palabra ('broadcast'), no es parte del clustering
%   L33    "veo coms experimentales"  <-- METODO JERARQUICO POR VENTANA
%          DESLIZANTE: recorre la serie en ventanas de `ancho` anios con
%          solapamiento (`overlap = ancho-5`), y en cada una corre
%            PD = pdist(ventana,'correlation'); Z = linkage(PD,'average');
%            T = cluster(Z,'Cutoff',cutoff,'Criterion','distance');
%          guardando el resultado de cada ventana en `S(...).todo(i)`.
%          cutoff=0.5 aca (sobre `smoothed`/oscilacion, no sobre `trend`;
%          ver comentario en la linea 38 del propio archivo: "0.045
%          data/trend, 0.5 osc -- corte en la distancia entre palabras").
%   L170   "agrego con las IndPAlMonitor" -- arma un subconjunto de
%          palabras a mano alrededor de unas pocas de interes ('monitor',
%          'broadcast', etc.), no es parte del metodo en si
%   L227   "agrego al TIMELINE louvain" -- pega una palabra suelta al
%          TIMELINE recortado para pasarselo a Louvain
%
% ENTRADA ESPERADA: TIMELINE_ALL / TIMELINE.words con campos `word` y
% `smoothed` (oscilacion ya calculada), en las rutas hardcodeadas de cada
% celda (/home/alejandro/Lenguaje/en2020/, ../Data/en2020/).
%
% DEPENDENCIAS: Statistics and Machine Learning Toolbox (pdist/linkage/
% cluster).
%
% Ver Sustantivos/Code/Pipeline/matlab/community_hierarchical.m (modo
% `sliding=true`) para una reimplementacion limpia de este mismo caso
% (jerarquico por ventana deslizante), y Sustantivos/Code/Original/README.md
% para el detalle de formatos.
% =====================================================================

%% extraigo una palabra en particular


clear all
load('/home/alejandro/Lenguaje/en2020/TIMELINE_ALL')
 

word = 'broadcast';
indword = find(ismember({TIMELINE.word},word));

T = TIMELINE(indword);
fcosc = sort(linspace(2*pi./(2*pi*1.001),2*pi/350,40),'ascend');
f = fcosc(13);

freqrel = T(1).freqrel;
trendy = PolarFun.SacoTrend(freqrel);

aux = (freqrel-trendy)-mean(freqrel-trendy);
newsmoothed = lowpass(aux,f);


years = 1700:2019;
figure(1);clf
subplot(2,1,1);hold all
plot(years,T(1).freqrel,'b.','linewidth',2)
plot(years,trendy+newsmoothed,'k','linewidth',2)
plot(years,trendy,'r','linewidth',2)

subplot(2,1,2);hold all
plot(years,freqrel-trendy,'k.','linewidth',2)
plot(years,newsmoothed,'b','linewidth',2)

%% veo coms experimentales

clear all;

language = 'en2020';
%0.045 data/trend,  0.5 osc   corte en la distancia entre palabras

load(['../Data/' language '/TIMELINE'])
% load(['../Data/' language '/clusters_osc2'])
% i_pal = [];
mincom = 9;
% maxcom = 200;
% for i = 1:length(megustan)
%     icom = find(T==megustan(i));
%     ncom = length(icom);
%     if ncom<maxcom && ncom>mincom
%         i_pal(end+1:end+ncom) = icom;
%     end
% end

anios = 1700:2019;
desde = find(anios==1795);
hasta = find(anios==2005);

i_pal = 1:length(TIMELINE.words);
OSC = [TIMELINE.words(i_pal).smoothed]';
OSC = OSC(:,desde:hasta);

indx = regexp({TIMELINE.words.word},'^x');
indxout = cellfun(@(x) ~isempty(x),indx);
{TIMELINE.words(indxout).word}
TIMELINE.words(indxout) = [];
i_pal = 1:length(TIMELINE.words);
OSC = [TIMELINE.words(i_pal).smoothed]';
OSC = OSC(:,desde:hasta);


anchos = [50 75];
cutoff = 0.5;

S = struct([]);
% tstart = tic;
for inda = 1:length(anchos)
    ancho = anchos(inda);

    overlap = ancho-5;
    cuantas = ceil((size(OSC,2)-ancho)/(ancho-overlap));
    nstart = 1;
    M = struct([]);
    
    for i = 1:cuantas
        
        nend = nstart+ancho;
        if nend>size(OSC,2)
            ventana = OSC(:,(nstart:end));
        else
            ventana = OSC(:,(nstart:nend));
        end

        nstart = nend-overlap;
        
        PD = pdist(ventana,'correlation');
        Z = linkage(PD,'average');
        T = cluster(Z,'Cutoff',cutoff,'Criterion','distance');
        size_com = zeros(1,max(T));
        % Comunidades con distancia menor que cutoff y más de minword palabras
        for ind = 1:max(T)
            size_com(ind) = length(find(T==ind));
        end
        megustan = find(size_com>mincom);
        [~,index] = sort(size_com(megustan),'descend');
        megustan = megustan(index);
        M(i).megustan = megustan;
        M(i).T = T;
        M(i).desde = nstart+1750-1;
        M(i).hasta = nend+1750-1;
        fprintf('An = %i/%i  - Ve = %i/%i\n',...
            inda,length(anchos),i,cuantas)
    end
    S(end+1).todo = M;
    S(end).cutoff = cutoff;
    S(end).ancho = ancho;
end


indwords = find(ismember({TIMELINE.words.word},{'gay','broadcast','monitor','record','guy','call'}));
guardo = [];
for i = 2%length(anchos)
    i
   M = S(i).todo; 

   for j = 1:length(M)
       T = M(j).T;
       megustan = M(j).megustan;
       Tshort = T(indwords);
%        Tshort = Tshort(ismember(Tshort,megustan));
       aux = find(ismember(T,Tshort));
       
       guardo(end+1:end+length(aux)) = aux;
   end
   
end
length(unique(guardo))
guardo = unique(guardo);

guardo2 = [];
for i = 1%length(anchos)
    i
   M = S(i).todo; 

   for j = 1:length(M)
       T = M(j).T;
       megustan = M(j).megustan;
       Tshort = T(indwords);
%        Tshort = Tshort(ismember(Tshort,megustan));
       aux = find(ismember(T,Tshort));
       
       guardo2(end+1:end+length(aux)) = aux;
   end
   
end
guardo2 = unique(guardo2);
agrego = find(~ismember(guardo2,guardo));

cota = 7500;
guardo(end+1:end+(cota-length(guardo))) = guardo2(agrego(1:(cota-length(guardo))));
guardo = unique(guardo);

save('/home/alejandro/GenLouvain/IndPalMonitor_sinX','guardo','indxout')


ind = find(ismember({TIMELINE.words.word},'poker'));
find(guardo==ind)




%% agrego con las IndPAlMonitor

clear all
load('../Data/en2020/TIMELINE')
load('/home/alejandro/GenLouvain/IndPalMonitor_sinX')
TIMELINE.words(indxout) = [];
TIMELINEshort = TIMELINE.words(guardo);

T = struct([]);

campos = fields(TIMELINEshort);

for i = 1:length(TIMELINEshort)
    for c = 1:length(campos)
        T(i).(campos{c}) = TIMELINEshort(i).(campos{c});
    end
end

indword = find(ismember({TIMELINE.words.word},'plastic'));
for c = 1:length(campos)
    if c==1
        T(end+1).(campos{c}) = TIMELINE.words(indword).(campos{c});
    else
        T(end).(campos{c}) = TIMELINE.words(indword).(campos{c});
    end
end


load('/home/alejandro/Lenguaje/en2020/TIMELINE_ALL')
word = 'broadcast';
indword = find(ismember({TIMELINE.word},word));

fcosc = sort(linspace(2*pi./(2*pi*1.001),2*pi/350,40),'ascend');
f = fcosc(13);
freqrel = TIMELINE(indword).freqrel;
trendy = PolarFun.SacoTrend(freqrel);

aux = (freqrel-trendy)-mean(freqrel-trendy);
newsmoothed = lowpass(aux,f);

T(end+1).word = word;
T(end).wordorig = TIMELINE(indword).wordorig;
T(end).samples = TIMELINE(indword).samples(51:end);
T(end).tot = TIMELINE(indword).tot;
T(end).freqrel = TIMELINE(indword).freqrel;
T(end).smoothed = newsmoothed;
T(end).trend = trendy;



TIMELINE = T;

save('/home/alejandro/Lenguaje/en2020/TIMELINE_louvain','TIMELINE')




%% agrego al TIMELINE louvain
clear all
load('/home/alejandro/Lenguaje/en2020/TIMELINE_louvain')

T = struct([]);

campos = fields(TIMELINE);

for i = 1:length(TIMELINE)
    for c = 1:length(campos)
        T(i).(campos{c}) = TIMELINE(i).(campos{c});
    end
end

load('/home/alejandro/Lenguaje/en2020/TIMELINE_ALL')
word = 'broadcast';
indword = find(ismember({TIMELINE.word},word));

fcosc = sort(linspace(2*pi./(2*pi*1.001),2*pi/350,40),'ascend');
f = fcosc(13);
freqrel = TIMELINE(indword).freqrel;
trendy = PolarFun.SacoTrend(freqrel);

aux = (freqrel-trendy)-mean(freqrel-trendy);
newsmoothed = lowpass(aux,f);

T(end+1).word = word;
T(end).wordorig = TIMELINE(indword).wordorig;
T(end).samples = TIMELINE(indword).samples(51:end);
T(end).tot = TIMELINE(indword).tot;
T(end).freqrel = TIMELINE(indword).freqrel;
T(end).smoothed = newsmoothed;
T(end).trend = trendy;
TIMELINE = T;

save('/home/alejandro/Lenguaje/en2020/TIMELINE_louvain','TIMELINE')


