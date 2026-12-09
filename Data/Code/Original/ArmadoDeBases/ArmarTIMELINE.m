% =====================================================================
% ARCHIVO ORIGINAL (copia emprolijada -- solo se agrego esta cabecera y
% se corrigieron caracteres con problemas de codificacion en comentarios;
% la LOGICA es identica a Sustantivos/Code/ArmarTIMELINE.m).
% =====================================================================
%
% QUE ES: el script "driver" principal de la tesis para armar la base
% TIMELINE_<Base>.mat de cada idioma. No es un script limpio de una sola
% pasada: es una bitacora de trabajo en celdas (%%) que se van corriendo
% una por una, a mano, en el orden que aparecen aca abajo. Cada celda
% asume que la anterior ya se corrio y dejo sus variables en el workspace
% (o que ya se guardo/cargo el .mat correspondiente).
%
% ORDEN DE LAS CELDAS RELEVANTES PARA ARMAR LA BASE (hay mas celdas atras
% con analisis de Fourier/LPC y ajustes de un modelo dinamico que no son
% parte del armado de la base en si, se dejaron igual por completitud):
%   1. "script para terminal"       -> genera el comando grep para extraer
%                                       los sustantivos (_NOUN) del corpus
%                                       crudo de Google Ngrams (paso externo,
%                                       se corre en una terminal, no en MATLAB)
%   2. "cargar datos de Google"     -> LoadFunc.CargoListas + SacoChirimbolos +
%                                       ColapsoMinusculas -> TIMELINE_<Base>_1.mat
%   3. "lematizar"                  -> junta lemas (ver Lemmatizer/lemas.py,
%                                       corridos aparte) -> TIMELINE_<Base>_2.mat
%   4. "trends y osc"               -> lee la tendencia SSA calculada en
%                                       Python (HagoSSA.ipynb) y arma la
%                                       oscilacion pasabajos -> TIMELINE_<Base>_3.mat
%   5. "mirar algunas series al azar" -> chequeo visual de que todo salio bien
%   6. "hago Louvain"                -> ya es deteccion de comunidades
%                                        (ver Sustantivos/Code/Original/DeteccionComunidades/)
%
% ENTRADA ESPERADA:
%   - <datadir>/lista_NOUN_*.txt      (ver paso 1; grep sobre el corpus crudo
%                                       de Google Ngrams POS-tagged)
%   - ../Data/Totales/Totales_<lang>.txt (totales anuales de palabras/libros)
%   - ../Data/Lemas_<lang>.txt        (paso 3, generado por afuera con
%                                       Lemmatizer.ipynb/lemas.py)
%   - TIMELINES/Python/<Base>_<indice>.txt (paso 4, generado por HagoSSA.ipynb)
%
% SALIDA: ../Data/TIMELINE_<Base>_1/_2/_3.mat (struct array TIMELINE(i).campo)
%
% DEPENDENCIAS: LoadFunc.m (ver este mismo folder), Statistics Toolbox
% (lowpass), acceso de lectura/escritura a las rutas hardcodeadas abajo.
%
% NOTAS: las rutas son absolutas y personales del autor
% (/home/alejandro/...) -- hay que editarlas a mano antes de correr esto
% en otra maquina. Ver Sustantivos/Code/Original/README.md para el detalle
% completo de formatos de entrada/salida, y Sustantivos/Code/Pipeline/
% para una reimplementacion limpia y parametrizada de este mismo pipeline.
% =====================================================================

%% script para terminal
% clear all
% language = 'ae2020';
% datadir = dir(['C:\Users\Lenovo\Desktop\tesis\1-gramas\' language '/raw/lista*.txt']); %descomentar para que ande
% for i = 1:2
%     fprintf('grep -i -e _NOUN 1-0000%i-of-0000%i > lista_NOUN_%i.txt\n',...
%         i-1,2,i)
% end


%% cargar datos de Google

% clear all
% language = 'it2020';nombre = 'Italian';
% desde = 1820; hasta = 2019;
% datadir = ['/home/alepardo/CodigosLu/1-gramas/' nombre '/raw/']; %descomentar para que ande
% fprintf(datadir);
% cota = 1E6;
% TIMELINE = struct([]);
% TIMELINE = LoadFunc.CargoListas(cota,TIMELINE,datadir,desde,hasta);
% disp('listo')
% fprintf('Me quedan %d palabras después de cargar todo\n',length(TIMELINE))
% TIMELINE = LoadFunc.SacoChirimbolos(language,TIMELINE);
% TIMELINE = LoadFunc.ColapsoMinusculas(TIMELINE);% colapso man y MAN y Man
% 
% TOT = LoadFunc.CargoTotales(nombre);
% index = [TOT.year]>=desde & [TOT.year]<=hasta;
% TOT = TOT(index);
% 
% for indp = 1:length(TIMELINE)
%     TIMELINE(indp).tot = sum(TIMELINE(indp).samples);
%     TIMELINE(indp).freqrel = TIMELINE(indp).samples./[TOT.words]';
% end
% [~,indsorted] = sort([TIMELINE.tot],'descend');
% TIMELINE = TIMELINE(indsorted);
% 
% fid = fopen(['/home/alepardo/CodigosLu/1-gramas/outputMatlab/Words_' language(1:2) '.txt'],'w');
% for i = 1:length(TIMELINE)
%     fprintf(fid,'%s\n',TIMELINE(i).word);
% end
% save(sprintf('/home/alepardo/CodigosLu/1-gramas/outputMatlab/TIMELINE_%s_1',nombre),'TIMELINE')

%% lematizar. previo correr Lemmatizer.ipynb

% clear all
% language = 'it2020';nombre = 'Italian';
% load(sprintf('/home/alepardo/CodigosLu/1-gramas/outputMatlab/TIMELINE_%s_1',nombre))
% 
% fid = fopen(sprintf('/home/alepardo/CodigosLu/1-gramas/outputMatlab/WordsOut_%s.txt',language(1:2)));
% Lemas = cell(1,length(TIMELINE));
% cont = 1;
% while ~feof(fid)
%     lema = fgetl(fid);
%     Lemas{cont} = lema;
%     cont = cont+1;
% end
% 
% desde = 1820; hasta = 2019;
% TOT = LoadFunc.CargoTotales(nombre);
% index = [TOT.year]>=desde & [TOT.year]<=hasta;
% TOT = TOT(index);
% 
% T = struct([]);
% [listalemas,icorto,ilargo] = unique(Lemas);
% indicesacumulados = accumarray(ilargo,1:length(ilargo),[],@(x) {sort(x)});
% 
% for indp = 1:length(indicesacumulados)
%     indlemas = indicesacumulados{indp};
%     samples = [TIMELINE(indlemas).samples];
%     tot = [TIMELINE(indlemas).tot];
%     wordorig = {TIMELINE(indlemas).wordorig};
%     word = listalemas{indp};
%     
%     T(indp).word = word;
%     T(indp).wordorig = wordorig;
%     T(indp).samples = sum(samples,2);
%     T(indp).freqrel = T(indp).samples./[TOT.words]';
%     T(indp).tot = sum(tot,2);
% end
% letras = unique([T.word]);
% 
% letrasout = [letras(1:3) letras(end-4)];
% letrasout = [letras(1:2)];
% indout = [];
% for i = 1:length(T)
%     word = T(i).word;
%     if any(ismember(word,letrasout))
%         indout(end+1) = i;
%     end
% end
% T(indout) = [];
% % if strcmp(nombre,'German')
% %     T(1) = [];
% % end
% 
% TIMELINE = T; 
% save(sprintf('/home/alepardo/CodigosLu/1-gramas/outputMatlab/TIMELINE_%s_2',nombre),'TIMELINE')


%% trends y osc. previo correr HagoSSA.ipynb

clearvars -except folder
base = 'Italian'; asd = 'Google';
T = struct([]);

data = dir(['/home/alepardo/CodigosLu/1-gramas/' base '/SSA/*.txt']);

for i = 1:length(data)
    fid = fopen([data(i).folder '/' data(i).name],'r');
    word = fgetl(fid);
    trend = str2num(fgetl(fid));
    if i~=1 && any(ismember({T.word},word))
        i
    end
    T(i).word = word;
    T(i).trend = trend';
    fclose(fid);
end
% %%
% load(['/home/alepardo/CodigosLu/1-gramas/outputMatlab/TIMELINE_' base '_1.mat'])
% [~,indsort] = ismember({TIMELINE.word},{T.word});
% T = T(indsort);
% for i = 1:length(TIMELINE)
%     TIMELINE(i).trend = T(i).trend;
% end
% fcosc = sort(linspace(2*pi./(2*pi*1.001),2*pi/350,40),'ascend');
% fcosc = fcosc(13);
% DataCruda = [TIMELINE.freqrel];
% Trends = [TIMELINE.trend];
% OscCruda = DataCruda-Trends;
% OscFilt = lowpass(OscCruda,fcosc);
% for i = 1:length(T)
%     TIMELINE(i).smoothed = OscFilt(:,i);
% end
% 
% totales = [TIMELINE.tot];
% [~,indsort] = sort(totales,'descend');
% TIMELINE = TIMELINE(indsort);
% 
% save(sprintf('/home/alepardo/CodigosLu/1-gramas/outputMatlab/TIMELINE_%s_3',base),'TIMELINE')


%% mirar algunas series al azar para ver que todo va bien
% clear all
% base = 'Spanish';
% load(['../Data/TIMELINE_' base '_3'])
% 
% azar = randi(length(TIMELINE),[1 10]);
% years = 1820:2019;
% for i = 1:length(azar)
%     figure(i);clf
%     indp = azar(i);
%     subplot(2,1,1);hold on
%     plot(years,TIMELINE(indp).freqrel,'b')
%     plot(years,TIMELINE(indp).trend,'r')
%     
%     subplot(2,1,2);hold on
%     plot(years,TIMELINE(indp).freqrel-TIMELINE(indp).trend,'.b')
%     plot(years,TIMELINE(indp).smoothed,'k')
% end


%% Fourier

% clearvars -except folder
% bases = {'COHA','Spanish','French','American','British','German','Italian'};
% desde = 1820; hasta = 2019;
% fr = 1/(hasta-desde+1);
% cs = 500;
% cuantasrepe = 50;
% M = struct([]);
% for indb = 1:length(bases)
%     base = bases{indb};
%     load(sprintf('../Data/TIMELINE_%s_3',base))
%     switch base
%         case {'Google'}
%             desdeyear = 1800;
%         otherwise
%             desdeyear = 1820;
%     end
%     N = length(TIMELINE);
%     
%     curvas = zeros(cuantasrepe,N*(hasta-desde+1)/2+1);
%     for i = 1:cuantasrepe
%         OSC = [TIMELINE.freqrel]-[TIMELINE.trend];
%         OSC = OSC(:,randperm(N));
%         OSC = OSC((desde-desdeyear+1):(hasta-desdeyear+1),:);
%         OSC = OSC./std(OSC);
%         OSC = OSC-mean(OSC);
%         [f,P1] = Fourier(OSC,1);
%         for j = 1:50
%             [~,indmin] = min(abs(f-fr*j));
%             P1(indmin) = mean([P1(indmin-1) P1(indmin+1)]);
%         end
%         curvas(i,:) = smooth(P1,cs);
%     end
%     
%     fshort = linspace(f(1),f(end),1E4);
%     x = [fshort fliplr(fshort)];
%     abajo = mean(curvas)-std(curvas); arriba = mean(curvas)+std(curvas);
%     abajo = interp1(f,abajo,fshort); arriba = interp1(f,arriba,fshort);
%     y = [abajo fliplr(arriba)];
%     M(indb).x = x;
%     M(indb).y = y;
%     M(indb).base = base;
% end
% fprintf('Ya calculo\n')
% save('/home/alejandro/ComunidadesTiempo/TIMELINES/DataFourierAll','M')


%% LPC
% clear all
% bases = {'American' 'British' 'COHA' 'French' 'Spanish' 'German' 'Italian'};
% colores = lines(length(bases));
% desde =  1820; hasta = 2019;
% ordenLPC = 50;
% nfft = 512;  % Número de puntos FFT
% fs = 1;
% nrepes = 75;
% load('/home/alejandro/ComunidadesTiempo/TIMELINES/DataFourierAll')
% MM = struct([])
% yds = [1.2 1.2 1.4 1.2 1.5];
% yus = [2.7 3 2.3 2.7 3.3];
% 
% f = figure(1);clf
% set(gcf,'color','w')
% f.WindowState = 'Maximized';
% for indb = 1:length(bases)
%     
%     base = bases{indb};
%     MM(indb).base = base;
%     color = colores(indb,:);
%     load(sprintf('../Data/TIMELINE_%s_3',base))
%     switch base
%         case {'Google'}
%             desdeyear = 1800;
%         otherwise
%             desdeyear = 1820;
%     end
%     N = length(TIMELINE);
%     
%     OSC = [TIMELINE.freqrel]-[TIMELINE.trend];
%     OSC = OSC((desde-desdeyear+1):(hasta-desdeyear+1),:);
%     OSC = OSC./std(OSC);
%     OSC = OSC-mean(OSC);
%     
%     Amps = zeros(nrepes,nfft);
%     for n = 1:nrepes
%         OSC = OSC(:)';
%         coefLPC = lpc(OSC, ordenLPC);
%         [h, w] = freqz(1, coefLPC, nfft, fs);  % Respuesta en frecuencia
%         Amps(n,:) = 20*log10(abs(h));
%     end
%     y = mean(Amps,1);
%     ystd = std(Amps,1);
%     % Graficar el espectro LPC
%     subplot(4,2,indb);hold on
%     yyaxis left
%     plot(w, y, 'LineWidth', 2,'displayname','LPC','color',color);
%     [pks,loks] = findpeaks(y,w);
%     pp = scatter(loks,pks,[],color,'filled');
%     nomuestranlegend(pp);
%     grid on;
%     xlabel('Frecuencia (Hz)');
%     ylabel('Magnitud (dB)');
%     xlim([0 fs/2]);
%     set(gca,'ycolor','k')
%     title([base ' - Npeaks = ' num2str(length(loks(loks<=0.2)))])
%     
% %     yyaxis right
%     indm = strcmp({M.base},base);
%     x = M(indm).x;
%     y = M(indm).y;
% %     patch(x,y,color,'edgecolor','none','facealpha',0.75,'displayname','Fourier')
% %     set(gca,'ycolor','k')
% % %     ylim([yds(indb) yus(indb)]*1E-3)
%     xlim([0 0.2])
%     legend;
%     drawnow
%     
%     MM(indb).xFour = x;
%     MM(indb).yFour = y;
%     MM(indb).xLPC = w;
%     MM(indb).yLPC = mean(Amps,1);
%     MM(indb).yLPCstd = std(Amps,1);
%     indin = loks<=0.2;
%     MM(indb).pks = pks(indin);
%     MM(indb).loks = loks(indin);
%     
% end
% suplabel(sprintf('Orden = %i',ordenLPC),'t');
% 
% M = MM;
% save(sprintf('../Data/DataLPCAll_%i2',ordenLPC),'M')

%% agrego picos LPC

% clear all
% 
% ordenLPC = 50;
% bases = {'American' 'British' 'COHA' 'French' 'Spanish' 'German' 'Italian'};
% colores = lines(length(bases));
% load(sprintf('../Data/DataLPCAll_%i',ordenLPC),'M')
% 
% figure(3);clf
% for indb = 1:length(bases)
%     base = bases{indb};
%     color = colores(ismember(bases,base),:);
%     indm = strcmp({M.base},base);
%     pks = M(indm).pks;
%     loks = M(indm).loks;
%     if strcmp('American',base)
%         pks(end+1) = -1.805;
%         loks(end+1)  = 0.02051;
%         [loks,indsort] = sort(loks,'ascend');
%         pks = pks(indsort);
%     elseif strcmp('British',base)
%         pks(end+1) = 1.204;
%         loks(end+1)  = 0.05078;
%         pks(end+1) = 2.377;
%         loks(end+1)  = 0.1133;
%         [loks,indsort] = sort(loks,'ascend');
%         pks = pks(indsort);
%     elseif strcmp('COHA',base)
%     elseif strcmp('French',base)
%         pks(end+1) = 1.05;
%         loks(end+1) = 0.05176;
%         pks(end+1) = -0.4703;
%         loks(end+1) = 0.01758;
%         [loks,indsort] = sort(loks,'ascend');
%         pks = pks(indsort);
%     elseif strcmp('Spanish',base)
%         pks(end+1) = 0.4226;
%         loks(end+1) = 0.03809;
%         pks(end+1) = 1.78;
%         loks(end+1) = 0.05957;
%         pks(end+1) = 1.315;
%         loks(end+1) = 0.1338;
%         [loks,indsort] = sort(loks,'ascend');
%         pks = pks(indsort);
%     elseif strcmp('German',base)
%         pks(end+1) = 1.52;
%         loks(end+1) = 0.05664;
%         [loks,indsort] = sort(loks,'ascend');
%         pks = pks(indsort);
%     elseif strcmp('Italian',base)
%         pks(end+1) = 2.095;
%         loks(end+1) = 0.05664;
%         
%         pks(end+1) = -0.5702;
%         loks(end+1) = 0.0166;
%         
%         [loks,indsort] = sort(loks,'ascend');
%         pks = pks(indsort);
%     end
%     M(indm).pks = pks;
%     M(indm).loks = loks;
%     
%     subplot(4,2,indb);hold on
%     x = M(indm).xLPC;
%     y = M(indm).yLPC;
%     plot(x, y, 'LineWidth', 2,'displayname','LPC','color',color);
%     pp = scatter(loks,pks,[],color,'filled');
%     nomuestranlegend(pp);
%     grid on;
%     xlabel('Frecuencia (Hz)');
%     ylabel('Magnitud (dB)');
%     xlim([0 0.2]);
%     set(gca,'ycolor','k')
%     title([base ' - Npeaks = ' num2str(length(loks(loks<=0.2)))])
%     drawnow
% end
% save(sprintf('../Data/DataLPCAll_%i',ordenLPC),'M')

%% graficar todos los LPC juntos

% clear all
% ordenLPC = 50;
% load(sprintf('../Data/DataLPCAll_%i',ordenLPC),'M')
% letsize = 12;
% desdex = 1/200;
% hastax = 1/5;
% orden = {'American' 'British' 'COHA' 'French' 'Spanish' 'German' 'Italian'};
% orden = {'COHA' 'American' 'British' 'French' 'Spanish' 'German' 'Italian'};
% ordencolores = {'American' 'British' 'COHA' 'French' 'Spanish' 'German' 'Italian'};
% colores = lines(length(orden));
% desf = [0.75 0.6 0.4 -0.01 -0.25];
% desf = [1.5 .8 .8 -.1 -1.1]*1E-3;
% desf = [1.75 1.1 .65 .45 -.3]*1E-3;
% desf = [4 2 0 -1 -1.8 -3 -4];%[2 0 4 -1 -1.5];
% 
% figure(1);clf;hold on
% set(gcf,'color','w','position',[2088 -129 680 744])
% for i = 1:length(orden)
%     base = orden{i};
%     color = colores(ismember(ordencolores,base),:);
%     indm = ismember({M.base},base);
% 
%     if any(ismember(fields(M),'xLPC'))
%         xtrend = M(indm).xLPC;
%         ytrend = M(indm).yLPC;
%     else
%         xtrend = M(indm).xtrend;
%         ytrend = M(indm).ytrend;
%     end
%     plot(xtrend,ytrend+desf(i),'color',color,'linewidth',2,...
%         'displayname',orden{i})
% end
% set(gca,'ycolor','k','fontsize',letsize,'Xgrid','on','ytick','')
% xlabel('Frequency (1/years)')
% xlim([desdex hastax])
% xticks([1/50 1/18 1/12 1/9 1/7.5 1/6 1/5])
% xticklabels(round([1/50 1/18 1/12 1/9.5 1/7.5 1/6 1/5],2))
% ylim([-5 6])
% box on
% ylabel('Spectral power (arb. units)')
% xt = xticks;
% dx = xt(2)*.1;
% yl = ylim;
% xl = xlim;
% for i = 1:length(xt)
%     text(xt(i),yl(2)*1.025,sprintf('%2.3g',round(1/xt(i),3))...
%         ,'fontsize',letsize,'color',[.15 .15 .15],'HorizontalAlignment','center')
% end
% text(xl(1)+(xl(2)-xl(1))/2,yl(2)*1.075,'Period (years)','color',[.15 .15 .15],...
%     'fontsize',letsize+1,'HorizontalAlignment','center')
% legend({},'location','south');


%% hago Louvain

% clear all
% [~,hostname]= system('hostname');
% switch strtrim(hostname)
%     case {'alejandro' 'alejandro-df'}
%         cd('/home/alejandro/Dropbox/Sustantivos/Code')
%         addpath('/home/alejandro/GenLouvain')
%         savedir = '/home/alejandro/ComunidadesTiempo/TIMELINES/';
%         savepartial = '/home/alejandro/ComunidadesTiempo/TIMELINES/Partial';
%         bases = {'COHA' 'Google'};
%     case {'usuario-B460MDS3H'}
%         addpath(genpath('./GenLouvain'))
%         savepartial = './Partial/';
%         savedir = './';
%         saveaux = './Aux/';
%         bases = {'Google_ae' 'Google_be'};
%         vers = 3;
%     case {'coimbra'}
%         addpath(genpath('./GenLouvain'))
%         savepartial = './Partial/';
%         savedir = './';
%         saveaux = './Aux/';
%         bases = {'German'};
%         vers = 3;
%     case {'usuario-B460MDS3HAC'}
%         addpath(genpath('./GenLouvain'))
%         savepartial = './Partial/';
%         savedir = './';
%         saveaux = './Aux/';
%         bases = {'Italian'};
%         vers = 3;
% 
% end
% anchos = [75 199];% 50 30];
% saltos = [15 36];% 10 5];
% gammas = 1.18;%[1.4 1.45 1.5];
% 
% for indb = 1:length(bases)
%     analizo = bases{indb};
%     load(sprintf('%sTIMELINE_%s_%i',savedir,analizo,vers))
%     
%     OSC = [TIMELINE.smoothed]';
%     yeardesde = 1820;
%     yearhasta = 2019;
%     if strcmp(analizo,'Google')
%         desde = yeardesde-1800+1;
%         hasta = yearhasta-1800+1;
%     else
%         desde = yeardesde-1820+1;
%         hasta = yearhasta-1820+1;
%     end
%     OSC = OSC(:,desde:hasta);
%     OSC = OSC-mean(OSC,2);
%     OSC = OSC./max(abs(OSC),[],2);
%     SS = struct([]);
%     for inda = 1:length(anchos)
%         ancho = anchos(inda);
%         salto = saltos(inda);
%         frames = 1:salto:(size(OSC,2)-ancho);
%         
%         tstart = tic;
%         ParPar = LoadFunc.ParOrdenPares(OSC,frames,ancho);
%         cc = clock;
%         fprintf('Paso ParPar %i/%i - Time %1.2f min - %02g:%02g:%02g\n',inda,...
%             length(anchos),toc(tstart)/60,cc(4),cc(5),round(cc(6)))
%         
%         for ind = 1:numel(gammas)
%             gamma = gammas(ind);
%             tstart = tic;
%             M = LoadFunc.HaceLouvainPar(ParPar,gamma,frames);
%             
%             LoadFunc.parsavePartial(sprintf('%sPartial_%i',savepartial,ind),...
%                 M,gamma,ancho,salto)
%             
%             cc = clock;
%             fprintf('%s An = %i/%i - Ga = %i/%i - Time = %1.1f min - %02g:%02g:%02g\n',...
%                 analizo,inda,length(anchos),ind,numel(gammas),toc(tstart)/60,...
%                 cc(4),cc(5),round(cc(6)))
%         end
%         
%         N = LoadFunc.UneTodo(gammas,savepartial);
%         SS(end+1).todo = N;
%         SS(end).ancho = ancho;
%         SS(end).salto = salto;
% %         save(sprintf('%sParticion_%s_%i_Partial',savedir,analizo,vers),...
% %             'SS','gammas','saltos','anchos')
%     end
%     
%     save(sprintf('%sParticion_%s_%i',savedir,analizo,vers),...
%         'SS','gammas','saltos','anchos')
%     
% end


%% grafico distribución de comunidades

% clear all
% bases = {'American' 'British' 'COHA' 'French' 'Spanish' 'German' 'Italian'};
% bases = {'COHA' 'French' 'Spanish' 'German' 'American' 'British' 'Italian'};
% ordencolores = {'American' 'British' 'COHA' 'French' 'Spanish' 'German' 'Italian'};
% colores = lines(length(bases));
% pp = [];
% figure(2);clf;hold on
% set(gcf,'color','w')
% subplot(1,2,2);hold on
% letsize = 12;
% ventana = 199; gamma = 1.18;
% fprintf('---\n')
% for indb = 1:length(bases)-2
%     base = bases{indb};
%     color = colores(ismember(ordencolores,base),:);
%     load(sprintf('../Data/TIMELINE_%s_3',base))
%     load(sprintf('../Data/Particion_%s_3',base))
%     
%     Part = SS([SS.ancho]==ventana).todo;
%     Part = Part([Part.gamma]==gamma).Particion;
%     tamcoms = calcularTamanosComunidadesPorTiempo(Part);
%     tamcoms = sort(tamcoms,'descend');
%     pp(end+1) = plot(1:length(tamcoms),tamcoms,'-o','linewidth',2,...
%         'color',color,'displayname',base,'markerfacecolor',color);
%     
%     
%     xfit = log10(1:length(tamcoms)); yfit = log10(tamcoms);
%     hasta = (1:length(tamcoms))<=100;
%     xfit = xfit(hasta); yfit = yfit(hasta);
%     pars = polyfitn(xfit,yfit,1);
%     pend = pars.Coefficients(1); oo = pars.Coefficients(2); r2 = pars.R2;
%     fprintf('%s. Pend = %1.3f +/- %1.3f - R2 = %1.3f\n',base,pend,...
%         pars.ParameterStd(2),r2)
%     
% %     plot(10.^xfit,10.^(xfit*pend+oo),'color',color,'linewidth',1.5)
% end
% set(gca,'xscale','log','yscale','log','fontsize',letsize)
% xlabel('Rank')
% ylabel('Com Size')
% legend({},'location','southwest');
% xlim([1 500])
% ylim([5 400])
% yticks(10.^(0:3))
% yticklabels({'' '10^1', '10^2', '10^3'});
% grid on
% box on
% 
% subplot(1,2,1);hold on
% letsize = 12;
% ventana = 199; gamma = 1.18;
% for indb = [4 7]
%     base = bases{indb};
%     color = colores(ismember(ordencolores,base),:);
%     load(sprintf('../Data/TIMELINE_%s_3',base))
%     load(sprintf('../Data/Particion_%s_3',base))
%     
%     Part = SS([SS.ancho]==ventana).todo;
%     Part = Part([Part.gamma]==gamma).Particion;
%     tamcoms = calcularTamanosComunidadesPorTiempo(Part);
%     tamcoms = sort(tamcoms,'descend');
%     pp(end+1) = plot(1:length(tamcoms),tamcoms,'-o','linewidth',2,...
%         'color',color,'displayname',base,'markerfacecolor',color);
%     
%     
%     xfit = log10(1:length(tamcoms)); yfit = log10(tamcoms);
%     hasta = (1:length(tamcoms))<=100;
%     xfit = xfit(hasta); yfit = yfit(hasta);
%     pars = polyfitn(xfit,yfit,1);
%     pend = pars.Coefficients(1); oo = pars.Coefficients(2); r2 = pars.R2;
%     fprintf('%s. Pend = %1.3f +/- %1.3f - R2 = %1.3f\n',base,pend,...
%         pars.ParameterStd(2),r2)
%     
% %     plot(10.^xfit,10.^(xfit*pend+oo),'color',color,'linewidth',1.5)
% end
% set(gca,'xscale','log','yscale','log','fontsize',letsize)
% xlabel('Rank')
% ylabel('Com Size')
% legend({},'location','southwest');
% xlim([1 500])
% ylim([5 400])
% yticks(10.^(0:3))
% yticklabels({'' '10^1', '10^2', '10^3'});
% grid on
% box on


%% miro comunidades mas grandes

% clear all
% close all
% base = 'Spanish';
% load(['../Data/TIMELINE_' base '_3'])
% load(['../Data/Particion_' base '_3'])
% ventana = 199;
% salto = 15;
% gamma = 1.18;
% Particion = SS([SS.ancho]==ventana).todo;
% Particion = Particion(round([Particion.gamma],2)==gamma).Particion;
% tamcoms = calcularTamanosComunidadesPorTiempo(Particion);
% [~,indcoms] = sort(tamcoms,'descend');
% 
% for i = 10:-1:1
%     ipal = Particion==indcoms(i);
%     words = {TIMELINE(ipal).word};
%     if strcmp('COHA',base)
%         tot = sum([TIMELINE(ipal).freqrel]);
%     else
%         tot = [TIMELINE(ipal).tot];
%     end
%     figure(i);clf
%     wordcloud(words,tot)
%     title(sprintf('Com %i - N = %i',i,sum(ipal)))
%     drawnow
% end


%% exporto palabras de comunidades mas grandes

% clear all
% bases = {'American' 'British' 'COHA' 'French' 'Spanish' 'German' 'Italian'};
% ventana = 199;
% salto = 15;
% gamma = 1.18;
% fid = fopen('/home/alejandro/WordsComs_Long.txt','w');
% for indb = 1:length(bases)
%     base = bases{indb};
%     load(['../Data/TIMELINE_' base '_3'])
%     load(['../Data/Particion_' base '_3'])
%     Particion = SS([SS.ancho]==ventana).todo;
%     Particion = Particion(round([Particion.gamma],2)==gamma).Particion;
%     tamcoms = calcularTamanosComunidadesPorTiempo(Particion);
%     [~,indcoms] = sort(tamcoms,'descend');
%     
%     for j = 1:10
%         ipal = Particion==indcoms(j);
%         words = {TIMELINE(ipal).word};
%         fprintf(fid,'%s\t%i\t',base,j);
%         for w = 1:length(words)
%             if w ~=length(words)
%                 fprintf(fid,'%s,',words{w});
%             else
%                 fprintf(fid,'%s\n',words{w});
%             end
%         end
%     end
% end

%% Ajuste Individuales

% [~,hostname]= system('hostname');
% 
% switch strtrim(hostname)
%     case {'alejandro' 'alejandro-df'}
%         base = 'French';
%         datadir = ['/home/alejandro/ComunidadesTiempo/TIMELINES/Fits' base '/'];
%         savedir = './';
%         load(sprintf('/home/alejandro/ComunidadesTiempo/TIMELINES/TIMELINE_%s_3',base))
%         recorro = (round(length(TIMELINE)*2/3)+1):length(TIMELINE);
%     case 'usuario-B460MDS3H'
%         base = 'French';
%         savedir = './';
%         load(sprintf('../Multicapa/TIMELINE_%s_3',base))
%         recorro = 1:(round(length(TIMELINE)*2/3));
%         datadir = ['./Fits' base '/'];
%     case 'coimbra'
%         base = 'German';
%         savedir = './';
%         load(sprintf('../Multicapa/TIMELINE_%s_3',base))
%         recorro = 1:length(TIMELINE);
%         datadir = ['./Fits' base '/'];
%     case 'usuario-B460MDS3HAC'
%         base = 'Italian';
%         savedir = './';
%         load(sprintf('../Multicapa/TIMELINE_%s_3',base))
%         recorro = 1:length(TIMELINE);
%         datadir = ['./Fits' base '/'];
% 
% end
% 
% rs = 0.01:0.01:3;
% taus = 0.1:0.1:12;
% [rs,taus] = meshgrid(rs,taus);
% 
% desde = length(TIMELINE(1).freqrel)-200+1;
% hasta = length(TIMELINE(1).freqrel);
% indicesusar = desde:hasta;
% % warning('off','all')
% parfevalOnAll(@warning,0,'off','all')
% parfor i = 1:length(recorro)%length(TIMELINE)
%     indp = recorro(i);
%     StartWord = tic;
%     
%     outfilename_metricas = sprintf('%s%sFitMetrics_%i.mat',datadir,base,indp);
%     if isfile(outfilename_metricas)
%         continue
%     end
%     
%     try
%         mytrend = TIMELINE(indp).trend(indicesusar);
%         mytrend = reshape(mytrend,1,length(mytrend));
%         OSC = TIMELINE(indp).smoothed(indicesusar);
%         OSC = reshape(OSC,1,length(OSC));
%         myfase = unwrap(angle(hilbert((OSC-mean(OSC))/max(OSC))));
%         
%         years = indicesusar+1820-1;
%         tspan = [years(1) years(end)];
%         
%         %condiciones iniciales
%         initval0 = [mytrend(1); mytrend(1); mytrend(1)];
%         
%         ST = struct([]);
%         
% %         sols = zeros(numel(taus),length(indicesusar));
%         corrosc = zeros(numel(taus),1);
%         disttotal = zeros(numel(taus),1);
%         corrfase = zeros(numel(taus),1);
%         distfase = zeros(numel(taus),1);
%         for indra = 1:numel(taus)
%             StartAlpha = tic;
%             
%             tau0 = taus(indra);
%             r0 = rs(indra);
%             x0 = [tau0,r0,initval0'];
%             
%             [y,t] = LoadFunc.LotkaVolterra(years,mytrend,x0,tspan);
%             y = interp1(t,y(:,1),years);%interpolo en los years
% %             sols(indra,:) = y;
%             oscy = y-mytrend;
%             fasey = unwrap(angle(hilbert((oscy-mean(oscy))/max(oscy))));
%             
%             corrosc(indra) = corr2(oscy,OSC);
%             disttotal(indra) = sqrt(sum((y-(OSC+mytrend)).^2));
%             corrfase(indra) = corr2(fasey,myfase);
%             distfase(indra) = sqrt(sum((fasey-myfase).^2));
%         end
%         
%         ST(1).word = TIMELINE(indp).word;
%         ST.corrosc = corrosc;
%         ST.disttotal = disttotal;
%         ST.corrfase = corrfase;
%         ST.distfase = distfase;
%         ST.rs = rs;
%         ST.taus = taus;
%         ST.base = base;
%         AuxFuncBoc.parsaveST(outfilename_metricas,ST)
% 
%         fprintf('Word %i/%i %1.1f min\n',indp,length(TIMELINE),toc(StartWord)/60)
%     catch ME
%         disp('Ha ocurrido un error:');
%         disp(ME.message); % Mostrar el mensaje de error
%         disp('Identificador del error:');
%         disp(ME.identifier);
%     end
% end
% warning('on','all')


%% analisis ajustes individuales. con trends originales. corro una vez.

% clear all
% 
% base = 'British';
% load(sprintf('../Data/TIMELINE_%s_3',base))
% datadir = ['../../../ComunidadesTiempo/TIMELINES/Fits' base '/'];
% fits = dir([datadir base 'FitMetrics_*.mat']);
% load([fits(1).folder '/' fits(1).name])
% rs = ST.rs;
% taus = ST.taus;
% indr = rs<=3;
% rs = rs(indr);
% taus = taus(indr);
% years = 1820:2019;
% tspan = [years(1) years(end)];
% M = struct([]);
% for i = 1:length(fits)
%     i
%     load([fits(i).folder '/' fits(i).name])
%     word = ST.word;
%     M(i).word = word;
%     indp = find(ismember({TIMELINE.word},word));
%     mytrend = TIMELINE(indp).trend(end-199:end);
%     mytrend = reshape(mytrend,1,length(mytrend));
%     initval0 = [mytrend(1); mytrend(1); mytrend(1)];
%     osc = TIMELINE(indp).smoothed;
% %     fase = unwrap(angle(hilbert(osc)));
%     
%     % suma de corrosc y disttotal
%     corrosc = ST.corrosc(indr);
%     disttotal = ST.disttotal(indr);
%     suma = zscore(log(1-corrosc))+zscore(log(disttotal));
%     [~,minsuma] = min(suma);
%     M(i).ParamsSuma = [rs(minsuma) taus(minsuma)]';
%     tau0 = taus(minsuma);
%     r0 = rs(minsuma);
%     x0 = [tau0,r0,initval0'];
%     [y,t] = AuxFuncBoc.LotkaVolterra(years,mytrend,x0,tspan);
%     y = interp1(t,y(:,1),years);%interpolo en los years
%     oscy = y-mytrend;
%     razon = std(osc)/std(oscy);
%     M(i).SolSuma = y;
%     M(i).RazonSuma = razon;
%     
% %     % corr de la fase
% %     corrfase = ST.corrfase;
% %     [~,mincorrfase] = max(corrfase);
% %     M(i).ParamsCorrFase = [rs(mincorrfase) taus(mincorrfase)]';
% %     tau0 = taus(mincorrfase);
% %     r0 = rs(mincorrfase);
% %     x0 = [tau0,r0,initval0'];
% %     [y,t] = AuxFuncBoc.LotkaVolterra(years,mytrend,x0,tspan);
% %     y = interp1(t,y(:,1),years);%interpolo en los years
% %     oscy = y-mytrend;
% %     razon = std(osc)/std(oscy);
% %     M(i).SolCorrFase = y;
% %     M(i).RazonCorrFase = razon; 
% % 
% %     
% %     distfase = ST.distfase;
% %     [~,mindistfase] = min(distfase);
% %     M(i).ParamsDistFase = [rs(mindistfase) taus(mindistfase)]';
% %     tau0 = taus(mindistfase);
% %     r0 = rs(mindistfase);
% %     x0 = [tau0,r0,initval0'];
% %     [y,t] = AuxFuncBoc.LotkaVolterra(years,mytrend,x0,tspan);
% %     y = interp1(t,y(:,1),years);%interpolo en los years
% %     oscy = y-mytrend;
% %     razon = std(osc)/std(oscy);
% %     M(i).SolDistFase = y;
% %     M(i).RazonDistFase = razon; 
% %     
% %     
% %     % suma de la fase y distancia total
% %     sumafase = zscore(log(1-corrfase))+zscore(log(distfase));
% %     [~,minsumafase] = min(sumafase);
% %     M(i).ParamsSumaFase = [rs(minsumafase) taus(minsumafase)]';
% %     tau0 = taus(minsumafase);
% %     r0 = rs(minsumafase);
% %     x0 = [tau0,r0,initval0'];
% %     [y,t] = AuxFuncBoc.LotkaVolterra(years,mytrend,x0,tspan);
% %     y = interp1(t,y(:,1),years);%interpolo en los years
% %     oscy = y-mytrend;
% %     razon = std(osc)/std(oscy);
% %     M(i).SolSumaFase = y;
% %     M(i).RazonSumaFase = razon;
% 
% end
% 
% save(['../Data/' base 'FitsAnalisis'],'M','rs','taus')


%% ajustes individuales. grafico hopf
% clear all
% bases = {'American' 'German' 'COHA' 'French' 'Spanish' 'British' 'Italian'};
% colores = lines(length(bases));
% base = 'German';
% color = colores(ismember(bases,base),:);
% load(sprintf('../Data/TIMELINE_%s_3',base))
% load(['../Data/' base 'FitsAnalisis2'])
% 
% campos = fields(M);
% elijo = 2;%2 5 %8;
% 
% razon = [M.(campos{elijo+2})];
% Params = [M.(campos{elijo})];
% Sols = [M.(campos{elijo+1})];
% ind = razon>0.75 & razon<4/3;
% rs_fit = Params(1,ind);
% taus_fit = Params(2,ind);
% rmin = 0.1; rmax = 3;
% taumin = 0.5; taumax = 12;
% % ind = razon>0;
% 
% figure(10000);clf
% clear handles
% set(gcf,'color','w','position',[1858 75 700 541])
% bordeizq = 0.15;
% ancho = .65;
% seph = 0; %
% sepv = 0;
% bordeinf = 0.12;
% alto =.65;
% handles(1) = axes('position',[bordeizq bordeinf ancho alto]);
% handles(2) = axes('position',[bordeizq+ancho+seph bordeinf ancho/4 alto]);
% handles(3) = axes('position',[bordeizq bordeinf+alto+sepv ancho alto/4]);
% 
% set(gcf,'currentaxes',handles(1));hold on
% xx = 0:0.01:rmax;
% plot(xx,4./xx,'k','linewidth',1.5)
% scatter(rs_fit,taus_fit,30,color,'filled',...
%     'MarkerFaceAlpha',.5,'MarkerEdgeAlpha',.5)
% xlabel('$r (year^{-1})$','interpreter','latex')
% ylabel('$\bar\tau (year)$','interpreter','latex')
% xlim([rmin rmax])
% ylim([taumin taumax])
% set(gca,'fontsize',14)
% rmean = mean(rs_fit);
% rstd = std(rs_fit);
% taumean = mean(taus_fit);
% taustd = std(taus_fit);
% 
% fprintf('%s r  = %1.4f +/- %1.4f\n',base,rmean,rstd)
% fprintf('%s tau  = %1.4f +/- %1.4f\n',base,taumean,taustd)
% fprintf('%s T = 4pi/r = %1.2f\n',base,4*pi/rmean)
% fprintf('%s T = pi*tau = %1.2f\n',base,pi*taumean)
% 
% set(gcf,'currentaxes',handles(2));hold on
% bins = linspace(taumin,taumax*1.01,15);
% [counts,edges] = histcounts(taus_fit,bins);
% edges = edges(2:end)-(edges(2)-edges(1))/2;
% xq = edges(1):0.001:edges(end);
% plot(spline(edges,counts,xq),xq,'color',color,'linewidth',2)
% set(gca,'xtick','','ytick','','xcolor','w')
% ylim([taumin taumax])
% 
% %     histograma arriba
% set(gcf,'currentaxes',handles(3));hold on
% bins = linspace(rmin,rmax*1.01,15);
% [counts,edges] = histcounts(rs_fit,bins);
% edges = edges(2:end)-(edges(2)-edges(1))/2;
% xq = edges(1):0.001:edges(end);
% plot(xq,spline(edges,counts,xq),'color',color,'linewidth',2)
% set(gca,'xtick','','ytick','','ycolor','w')
% xlim([rmin rmax])
%     
% redondeo = [1 1 1 1;1 1 0 0; 1 1 0 0; 1 1 0 0; 1 1 0 0];
% red = redondeo(ismember(bases,base),:);
% title([base ' - ' num2str(sum(ind)) ' Ajustes - $\bar r = ($' num2str(round(rmean,red(1)))...
%     '$\pm$' num2str(round(rstd,red(2))) '$)year^{-1} - \bar{\bar\tau} = ($'...
%     num2str(round(taumean,red(3))) '$\pm$' num2str(round(taustd,red(4)))...
%     '$) year$'],'interpreter','latex','fontsize',16)

%%

% close all
% years = 1820:2019;
% M2 = M(ind);
% azar = randi(length(M2),[1 10]);
% % COHA: increase body despot
% %German: genius verarbeitung aufmerksamkeit
% for i = 1:length(azar)
%     
%     indm = azar(i);
%     word = M2(indm).word;
%     sol = M2(indm).(campos{elijo+1});
%     
%     indp = find(ismember({TIMELINE.word},word));
%     osc = TIMELINE(indp).smoothed(end-199:end);
%     trend = TIMELINE(indp).trend(end-199:end);
%     
%     f = figure(i);clf;hold on
%     f.WindowState = 'Maximized';
%     subplot(1,2,1);hold on
%     plot(years,osc+trend,'color',color,'displayname','Experimental','linewidth',1.5)
%     plot(years,sol,'k','displayname','Ajuste','linewidth',1.5)
%     title(word)
%     legend;
%     subplot(1,2,2);hold on
%     plot(xx,4./xx,'k','linewidth',1.5)
%     ylim([0 max(taus(:))+1])
%     scatter(rs_fit,taus_fit,30,color,'filled',...
%         'MarkerFaceAlpha',.5,'MarkerEdgeAlpha',.5)
%     scatter(rs_fit(azar(i)),taus_fit(azar(i)),30,'k','filled')
%     
% end
