% =====================================================================
% ARCHIVO ORIGINAL (copia sin cambios de codigo, solo se agrego esta
% cabecera; la LOGICA es identica a Sustantivos/Code/AnalisisComsTrends.m).
% =====================================================================
%
% QUE ES: una bitacora larga de analisis en celdas (%%), NO un script de
% una sola pasada -- cada celda se corre a mano, muchas dependen de
% variables dejadas por celdas anteriores. Mezcla post-analisis de
% comunidades ya detectadas por Louvain CON el clustering JERARQUICO en
% si (que es lo que probablemente te interesa si llegaste a este archivo
% buscando ese metodo) y varios experimentos exploratorios sueltos.
%
% MAPA DE CELDAS (numero de linea == donde empieza cada `%%`):
%   L1-8    (sin titulo, primera celda) -- carga TIMELINE_<Base>_3 y la
%           particion de Louvain ya calculada (Particion_<Base>_Trends.mat)
%   L9      "size rank para diferentes gammas a ventana fija" -- compara
%           el clustering jerarquico (ver L250) contra Louvain barriendo gamma
%   L54     "ver cambios de significado" -- mira como cambia la comunidad
%           de palabras puntuales (plane, plastic, ...) entre ventanas
%   L116    "ver cuantas comunidades en funcion de gamma"
%   L154    "ver comunidades a gamma y ventana fija"
%   L197    "clustering jerarquico apra todas bases"  <-- METODO JERARQUICO,
%           corrido para las 7 bases (American/COHA/British/German/French/
%           Spanish/Italian), con grafico rank-size comparado
%   L250    "clustering jerarquico"  <-- METODO JERARQUICO para una sola
%           base, el bloque mas simple/directo a mirar si buscas solo eso:
%             PD = pdist(Trends,'correlation'); Z = linkage(PD,'average');
%             T = cluster(Z,'Cutoff',cutoff,'Criterion','distance');
%           (cutoff=0.045 sobre `trend`, ver nota en Sustantivos/Code/
%           Original/FILTRADO.md sobre este parametro)
%   L283+   celdas experimentales comparando distancia de correlacion vs.
%           distancia euclidea (pdist2) como alternativa para el clustering
%           jerarquico, con distintas formas de saturar/normalizar
%   L419+   comparacion final: coherencia de fase de las comunidades
%           experimentales vs. comunidades con palabras mezcladas al azar
%           vs. simulaciones del modelo dinamico (con y sin tendencia)
%
% ENTRADA ESPERADA: ../Data/TIMELINES/TIMELINE_<Base>_3.mat (con `trend` y
% `smoothed` ya calculados) y, para las celdas de comparacion con Louvain,
% ../Data/TIMELINES/Particion_<Base>_Trends.mat (salida de LouvainCluster.m,
% mismo folder) y ../Data/TIMELINES/SimsForzadoTrend_<Base>.mat (salida de
% las simulaciones del modelo dinamico, fuera del alcance de estas dos
% carpetas).
%
% DEPENDENCIAS: Statistics and Machine Learning Toolbox (pdist/linkage/
% cluster), polyfitn.m, sem.m (utilidades sueltas del repo original).
%
% Ver Sustantivos/Code/Pipeline/matlab/community_hierarchical.m para una
% reimplementacion limpia (solo el metodo jerarquico, sin el resto de la
% bitacora) y Sustantivos/Code/Original/README.md para el detalle de
% formatos de entrada/salida.
% =====================================================================

clear all
base = 'American';
load(['../Data/TIMELINES/TIMELINE_' base '_3'])
load(['../Data/TIMELINES/Particion_' base '_Trends'])

Trends = [TIMELINE.trend];


%% size rank para diferentes gammas a ventana fija


cutoff = 0.045;
PD = pdist(Trends','correlation');
Z = linkage(PD,'average');
T = cluster(Z,'Cutoff',cutoff,'Criterion','distance');
size_com = zeros(max(T),1);
for ind = 1:max(T)
    size_com(ind) = length(find(T==ind));
end
megustan = find(size_com>9);
[size_com,index] = sort(size_com(megustan),'descend');
megustan = megustan(index);
% figure(101);clf;
% plot(1:length(size_com),size_com)
% set(gca,'xscale','log','yscale','log')

indv = 2;
ventana = anchos(indv);
Particion = SS([SS.ancho]==ventana).todo;
frames = 1:saltos(indv):(size(Trends,1)-ventana);
figure(1);clf
colores = jet(length(frames));
gammas = 1:0.05:3
for g = 1:length(gammas)-1
    subplot(5,8,g);hold on
    gamma = gammas(g);
    Part = Particion(round([Particion.gamma],2)==round(gamma,2)).Particion;
    tams = calcularTamanosComunidadesPorTiempo(Part);
    tams = sort(tams,'descend');
%     gamma
    for t = 1:length(frames)
        plot(1:size(tams,1),tams(:,t),'linewidth',1.5,'color',colores(t,:))
    end
    plot(1:length(size_com),size_com,'k')
    xlim([1 100])
    ylim([10 1000])
    grid on
    title(sprintf('g=%1.2f - N=%i',gamma,max(tams(:))))
    set(gca,'xscale','log','yscale','log')
    drawnow
end


%% ver cambios de significado
indv = 1;
ventana = anchos(indv);
Particion = SS([SS.ancho]==ventana).todo;
frames = 1:saltos(indv):(size(Trends,1)-ventana);

gamma = 2.5;
Part = Particion(round([Particion.gamma],2)==gamma).Particion;
words_selec = {'plane' 'plastic' 'episode' 'honey' 'record' 'album' 'channel'...
    'signal' 'joint' 'monitor'};
seph = 0.06;
sepv = 0.125;
sepv = 0.08;
bordeizq = 0.05;
bordesup = 0.05;
bordeder = 0.02;
bordeinf = .07;
ncols = 3; nfilas = 3;
ancho = (1-bordeizq-seph*(ncols-1)-bordeder)/ncols;
alto = (1-bordeinf-sepv*(nfilas-1)-bordesup)/nfilas;
for w = [1 7]
    fig = w;
    figure(fig);clf
    clear handles
    for i = 1:ncols
        handles(i)         = axes('position',[bordeizq+(i-1)*(ancho+seph) bordeinf+2*(sepv+alto) ancho alto]);
        handles(i+ncols)   = axes('position',[bordeizq+(i-1)*(ancho+seph) bordeinf+1*(sepv+alto) ancho alto]);
        handles(i+2*ncols) = axes('position',[bordeizq+(i-1)*(ancho+seph) bordeinf+0*(sepv+alto) ancho alto]);
    end
    
    % American: plane, episode, album, channel
    % COHA: monitor, joint, signal, album
    
    word = words_selec{w};
    indword = find(ismember({TIMELINE.word},word));
    for t = 1:length(frames)
        desde = frames(t);
        hasta = desde+ventana;
        
        icom = find(Part(:,t)==Part(indword,t));
        icom(icom==indword) = [];
        icom = [indword icom'];
        words = {TIMELINE(icom).word};
        trends = Trends(desde:hasta,icom);
        trends = trends./max(trends);
        corre = corr(trends)+1;
        corre = corre(1,:);
        corre = corre./max(corre);
        set(gcf,'currentaxes',handles(t))
        wordcloud(words,corre,'maxdisplaywords',30);
        fprintf('Frame %i:',t)
        [~,indsort] = sort(corre,'descend');
        words = words(indsort);
        maxi = min([length(words) 30]);
        for i = 1:maxi
            fprintf('%s,',words{i})
        end
        fprintf('\n')
        title(sprintf('%i - %i - N = %i',desde+1820-1,hasta+1820-1,length(icom)))
    end
end

%% ver cuantas comunidades en funcion de gamma
indv = 2;
ventana = anchos(indv);
Particion = SS([SS.ancho]==ventana).todo;
gammas = [Particion.gamma];
cuantos = [];
meanpargammas = [];
for gamma = gammas
    Part = Particion([Particion.gamma]==gamma).Particion;
    tams = calcularTamanosComunidadesPorTiempo(Part);
    [tams,indsort] = sort(tams,'descend');
    megustan = indsort(tams>10);
    cuantos(end+1) = length(megustan);
    meanpar = zeros(1,length(megustan));
    for j = 1:length(megustan)
        icom = Part==megustan(j);
        osc = [TIMELINE(icom).smoothed]';
        par = LoadFunc.ParOrdenOsc(osc);
        meanpar(j) = mean(par);
    end
    meanpargammas(end+1) = mean(meanpar);
end

figure(100);clf
subplot(2,1,1)
plot(gammas,cuantos,'-o')
xlabel('Gamma')
ylabel('Cuantas Coms')
title('Comunidades > 10')
grid on

subplot(2,1,2)
plot(gammas,meanpargammas)
xlabel('Gamma')
ylabel('Mean Coherencia Fase')
grid on


%% ver comunidades a gamma y ventana fija
close all
indv = 2;
ventana = anchos(indv);
Particion = SS([SS.ancho]==ventana).todo;
gamma = 2.4
Part = Particion(round([Particion.gamma],2)==gamma).Particion;
tams = calcularTamanosComunidadesPorTiempo(Part);
[tams,indsort] = sort(tams,'descend');
megustan = indsort(tams>10);
length(megustan)

%%
years = 1820:2019;
for i = 1:10%length(megustan)
    icom = Part==megustan(i);
    words = {TIMELINE(icom).word};
    trends = [TIMELINE(icom).trend]';
    osc = [TIMELINE(icom).smoothed]';
    par = LoadFunc.ParOrdenOsc(osc);
%     tot = [TIMELINE(icom).tot];
    tot = sum([TIMELINE(icom).freqrel]);
    figure(i);clf
    set(gcf,'color','w','position',[753    31   487   619])
    subplot(4,1,1)
    wordcloud(words,tot);
    title(sprintf('%i - N = %i',i,sum(icom)))
    
    subplot(4,1,2)
    plot(years,trends./max(trends,[],2))
    xlim([1820 2019])
    
    subplot(4,1,3)
    plot(years,osc./max(osc,[],2))
    xlim([1820 2019])
    
    subplot(4,1,4)
    plot(years,par)
    xlim([1820 2019])
    drawnow
%     saveas(gcf,['/home/alejandro/ComunidadesTiempo/Figuras/FigTrend/Fig' num2str(i) '.png'])
end

%% clustering jerarquico apra todas bases

clear all
bases = {'American' 'COHA' 'British' 'German' 'French' 'Spanish' 'Italian'};
figure(101);clf
set(gcf,'color','w')
for indb = 1:length(bases)
    base = bases{indb};
    color = LoadFunc.Colores(base);
    load(['../Data/TIMELINES/TIMELINE_' base '_3'])
    cutoff = 0.045;
    Trends = [TIMELINE.trend]';
    PD = pdist(Trends,'correlation');
    Z = linkage(PD,'average');
    T = cluster(Z,'Cutoff',cutoff,'Criterion','distance');
    size_com = zeros(max(T),1);
    for ind = 1:max(T)
        size_com(ind) = length(find(T==ind));
    end
    megustan = find(size_com>9);
    [size_com,index] = sort(size_com(megustan),'descend');
    megustan = megustan(index);
    subplot(2,1,1);hold on
    plot(1:length(size_com),size_com,'-o','linewidth',1.5,'color',color,'displayname',base)
    set(gca,'xscale','log','yscale','log')
    xlabel('Rank')
    ylabel('Size')
    legend;
    
    xfit = log10(1:length(size_com)); yfit = log10(size_com);
    hasta = (1:length(size_com))<=100;
    xfit = xfit(hasta); yfit = yfit(hasta);
    pars = polyfitn(xfit,yfit,1);
    pend = pars.Coefficients(1); oo = pars.Coefficients(2); r2 = pars.R2;
    fprintf('%s. Pend = %1.3f +/- %1.3f - R2 = %1.3f\n',base,pend,...
        pars.ParameterStd(2),r2)
    
    subplot(2,1,2);hold on
    meanpar = zeros(1,length(megustan));
    for j = 1:length(megustan)
        icom = T==megustan(j);
        osc = [TIMELINE(icom).smoothed]';
        par = LoadFunc.ParOrdenOsc(osc);
        meanpar(j) = mean(par);
    end
    errorbar(indb,mean(meanpar),sem(meanpar),'capsize',0,'color',color,'linewidth',2)
    ylabel('Mean coherence \rho')
    drawnow
end
xticks(1:length(bases))
xticklabels(bases)


%% clustering jerarquico
clear all
base = 'American';
load(['../Data/TIMELINES/TIMELINE_' base '_3'])
cutoff = 0.045;
Trends = [TIMELINE.trend]';
PD = pdist(Trends,'correlation');
Z = linkage(PD,'average');
T = cluster(Z,'Cutoff',cutoff,'Criterion','distance');
size_com = zeros(max(T),1);
for ind = 1:max(T)
    size_com(ind) = length(find(T==ind));
end
megustan = find(size_com>9);
[size_com,index] = sort(size_com(megustan),'descend');
megustan = megustan(index);
figure(101);clf;
plot(1:length(size_com),size_com,'-o','linewidth',1.5)
set(gca,'xscale','log','yscale','log')
xlabel('Rank')
ylabel('Size')
title(base)


meanpar = zeros(1,length(megustan));
for j = 1:length(megustan)
    icom = T==megustan(j);
    osc = [TIMELINE(icom).smoothed]';
    par = LoadFunc.ParOrdenOsc(osc);
    meanpar(j) = mean(par);
end
mean(meanpar)

%%
years = 1820:2019;
for i = 21:48
    icom = T==megustan(i);
    words = {TIMELINE(icom).word};
    trends = [TIMELINE(icom).trend]';
    osc = [TIMELINE(icom).smoothed]';
    par = LoadFunc.ParOrdenOsc(osc);
    tot = [TIMELINE(icom).tot];
%     tot = sum([TIMELINE(icom).freqrel]);
    figure(i);clf
    set(gcf,'color','w','position',[753    31   487   619])
    subplot(4,1,1)
    wordcloud(words,tot)
    title(sprintf('%i - N = %i',i,sum(icom)))
    
    subplot(4,1,2)
    plot(years,trends./max(trends,[],2))
    xlim([1820 2019])
    
    subplot(4,1,3)
    plot(years,osc./max(osc,[],2))
    xlim([1820 2019])
    
    subplot(4,1,4)
    plot(years,par)
    xlim([1820 2019])
    drawnow
    saveas(gcf,['/home/alejandro/ComunidadesTiempo/Figuras/FigTrend/Fig' num2str(i) '.png'])
end

%%
clear all
base = 'American';
load(['../Data/TIMELINES/TIMELINE_' base '_3'])
Trends = [TIMELINE.trend]';
Trends = Trends-mean(Trends,2);
% Trends = Trends-min(Trends,[],2);
Trends = Trends./max(Trends,[],2);
D = pdist2(Trends,Trends,'euclidean');

%%
ind = logical(triu(ones(4958),1));
corre = 1 ./ (0 + D);  % valores altos = más similares
% indmalo = {};
% dif = [];
% for i = 1:size(corre,1)
%     for j = 1:size(corre,2)
%         if isnan(corre(i,j)) || corre(i,j)==Inf
%             indmalo{end+1} = [i j];
%             dif(end+1) = i-j;
%         end 
%     end
% end
corre(isnan(corre)) = 0;
corre(corre==Inf) = 0;
corre = corre-diag(diag(corre));

% corre = corre-min(corre(ind));
% cuantil = quantile(corre(ind),0.99);
% corre(corre>=cuantil) = cuantil;
% corre = corre./cuantil;
corre = corre./max(corre(ind));

corre = corre-diag(diag(corre));
desde = min(corre(ind)); hasta = max(corre(ind));
bins = linspace(desde,hasta,500);
% bins = logspace(log10(desde),log10(hasta),1000);
figure(1);clf;hold on;
subplot(2,1,1);hold on
histogram(corre,bins)
for q = [0.5  0.99]
    line([1 1]*quantile(corre(ind),q),ylim,'color','r')
end
% xlim([min(corre(ind)) quantile(corre(ind),0.99)])
xlim([min(corre(ind)) max(corre(ind))])
title('Sin saturar. Normalizo al maximo')


%%

corre = 1 ./ (0 + D);  % valores altos = más similares
% indmalo = {};
% dif = [];
% for i = 1:size(corre,1)
%     for j = 1:size(corre,2)
%         if isnan(corre(i,j)) || corre(i,j)==Inf
%             indmalo{end+1} = [i j];
%             dif(end+1) = i-j;
%         end 
%     end
% end
corre(isnan(corre)) = 0;
corre(corre==Inf) = 0;
corre = corre-diag(diag(corre));

% corre = corre-min(corre(ind));
cuantil = quantile(corre(ind),0.99);
corre(corre>=cuantil) = cuantil;
corre = corre./cuantil;
% corre = corre./max(corre(ind));

corre = corre-diag(diag(corre));
desde = min(corre(ind)); hasta = max(corre(ind));
bins = linspace(desde,hasta,500);
% bins = logspace(log10(desde),log10(hasta),1000);
subplot(2,1,2)
histogram(corre,bins)
for q = [0.5  0.99]
    line([1 1]*quantile(corre(ind),q),ylim,'color','r')
end
% xlim([min(corre(ind)) quantile(corre(ind),0.99)])
xlim([min(corre(ind)) max(corre(ind))])
title('Saturando al cuantil 0.99')

%%

corre2 = 1 ./ (1 + D);  % valores altos = más similares
corre2(isnan(corre2)) = 0;
corre2(corre2==Inf) = 0;
corre2 = corre2-diag(diag(corre2));
% corre2 = corre2./max(corre2(:));
corre2 = corre2-diag(diag(corre2));

%%
figure(1);clf;hold on;
ind = logical(triu(ones(4958),1));
bins = logspace(log10(1),log10(30000),100);
% bins = linspace(0,30000,1000);
subplot(2,1,1)
histogram(corre(ind),'facealpha',0.5,'displayname','0');
subplot(2,1,2)
histogram(corre2(ind),'facealpha',0.5,'displayname','1');
legend


%%

clear all
bases = {'COHA' 'American' 'British' 'German' 'French' 'Spanish' 'Italian'};
% bases = {'American' 'COHA' 'British' 'French'};
ventana = 199;
gamma = 2.4;
mincom = 10;
nrepes = 100;

figure(1);clf;hold on
set(gcf,'color','w')
figure(2);clf;hold on
set(gcf,'color','w')
for indb = 1:length(bases)
    base = bases{indb};
    color = LoadFunc.Colores(base);
    load(['../Data/TIMELINES/TIMELINE_' base '_3'])
    load(['../Data/TIMELINES/Particion_' base '_Trends'])
    Particion = SS([SS.ancho]==ventana).todo;
    Part = Particion(round([Particion.gamma],2)==gamma).Particion;
   
    tamcoms = calcularTamanosComunidadesPorTiempo(Part);
    [tamcoms,indsort] = sort(tamcoms,'descend');
    megustan = indsort(tamcoms>mincom);
    figure(1)
    plot(1:length(tamcoms),tamcoms,'-o','color',color,...
        'displayname',base,'linewidth',1.5)
    
    xfit = log10(1:length(tamcoms)); yfit = log10(tamcoms);
    hasta = (1:length(tamcoms))<=100;
    xfit = xfit(hasta); yfit = yfit(hasta);
    pars = polyfitn(xfit,yfit,1);
    pend = pars.Coefficients(1); oo = pars.Coefficients(2); r2 = pars.R2;
%     fprintf('%s. Pend = %1.3f +/- %1.3f - R2 = %1.3f\n',base,pend,...
%         pars.ParameterStd(2),r2)
    
    figure(2)
    meanexp = CalculaMeanPar(Part,TIMELINE,megustan);
    h1 = kstest((meanexp-mean(meanexp))/std(meanexp));
%     if h1==1
%         fprintf('%s Exp no es normal\n',base)
%     end
    errorbar(0.7+0.1*(indb-1),mean(meanexp),sem(meanexp),'capsize',0,'color',color,'linewidth',2)
    
    
    meanshuffled = zeros(1,length(megustan));
    for n = 1:nrepes
        Part = Part(randperm(length(Part)));
        meanshuffled = CalculaMeanPar(Part,TIMELINE,megustan)+meanshuffled;
    end
    meanshuffled = meanshuffled/nrepes;
    errorbar(1.7+0.1*(indb-1),mean(meanshuffled),sem(meanshuffled),'capsize',0,'color',color,'linewidth',2)
    
    load(['../Data/TIMELINES/SimsForzadoTrend_' base],'C')
    if length(C)~=length(megustan)
        fprintf('%s Mal simulado\n',base)
    end
    [~,indsort] = sort([C.indcom],'ascend');
    C = C(indsort);
%     load(['/home/alejandro/ComunidadesTiempo/TIMELINES/SimsForzadoTrend2_' base],'C')
    meannotrend = zeros(1,length(megustan));
    meantrendexp = zeros(1,length(megustan));
    meantrendprom = zeros(1,length(megustan));
    meantrendind = zeros(1,length(megustan));
    for i = 1:length(C)
        par = C(i).par(ismember({C(i).par.cond},'NoTrend')).par;
        meannotrend(i) = mean(mean(par,2));
        
        par = C(i).par(ismember({C(i).par.cond},'TrendProm')).par;
        meantrendprom(i) = mean(mean(par,2));
        
        par = C(i).par(ismember({C(i).par.cond},'TrendExp')).par;
        meantrendexp(i) = mean(mean(par,2));
%         
%         par = C(i).par(ismember({C(i).par.cond},'TrendInd')).par;
%         par = mean(par,2);
%         [~,indmin] = min(abs(par-meanexp(i)'));
%         meantrendind(i) = par(indmin);
    end
    
    h2 = kstest((meantrendprom-mean(meantrendprom))/std(meantrendprom));
%     if h2==1
%         fprintf('%s TrendProm no es normal\n',base)
%     end
    if h1==1 || h2 == 1
        fprintf('%s TrendExp usa Wilcoxon\n',base)
        [p, h, stats] = signrank(meanexp, meantrendprom);
    else
        [h, p, ci, stats] = ttest(meanexp, meantrendprom);
    end
    if h == 1
        fprintf('%s TrendProm y Exp son distintas\n',base)
    end    
    
%     h3 = kstest((meantrendind-mean(meantrendind))/std(meantrendind));
% %     if h2==1
% %         fprintf('%s TrendProm no es normal\n',base)
% %     end
%     if h1==1 || h3 == 1
%         fprintf('%s Ind usa Wilcoxon\n',base)
%         [p, h, stats] = signrank(meanexp, meantrendind);
%     else
%         [h, p, ci, stats] = ttest(meanexp, meantrendind);
%     end
%     if h == 1
%         fprintf('%s TrendInd y Exp son distintas\n',base)
%     end    
        
    errorbar(2.7+0.1*(indb-1),mean(meannotrend),sem(meannotrend),'capsize',0,'color',color,'linewidth',2)
    errorbar(3.7+0.1*(indb-1),mean(meantrendprom),sem(meantrendprom),'capsize',0,'color',color,'linewidth',2)
%     errorbar(4.7+0.1*(indb-1),mean(meantrendexp),sem(meantrendexp),'capsize',0,'color',color,'linewidth',2)
%     errorbar(5.7+0.1*(indb-1),mean(meantrendind),sem(meantrendind),'capsize',0,'color',color,'linewidth',2)
    
end

figure(1)
set(gca,'xscale','log','yscale','log')
xlabel('Rank')
ylabel('Size')
legend;

figure(2)
ylabel('Mean coherence \rho')
xticks(1:5)
xticklabels({'Exp' 'Shuffled' 'NoTrend' 'TrendProm' 'TrendExp' 'TrendInd'})
for i = 1.5:1:3.5
    line([i i],ylim,'color',[1 1 1]*.7)
end




