classdef TimelineBuilder
    %TIMELINEBUILDER Funciones para armar la base TIMELINE_<Base>.mat a
    %partir de las listas de sustantivos ya descargadas y filtradas de
    %Google Books Ngrams (lista_NOUN_*.txt).
    %
    %   Version prolijizada/documentada de LoadFunc.CargoListas,
    %   LoadFunc.ColapsoMinusculas, LoadFunc.SacoChirimbolos y
    %   LoadFunc.CargoTotales (ver Sustantivos/Code/LoadFunc.m), agrupadas
    %   en una sola clase con nombres de metodo explicitos.
    %
    %   El paso de SSA (tendencia/oscilacion) y el de lematizacion/stemming
    %   se hacen en Python (ver Pipeline/python/build_timeline_database.py),
    %   asi que el flujo tipico en MATLAB es:
    %
    %       TIMELINE = TimelineBuilder.BuildRaw(...);           % pasos 1-7
    %       TimelineBuilder.SaveTimeline(rawPath, TIMELINE);     % TIMELINE_<Base>_raw.mat
    %       % en una terminal: python build_timeline_database.py --resume-from
    %       %   TIMELINE_<Base>_raw.mat --enable-stemming --language es2020 --out TIMELINE_<Base>.mat
    %       TIMELINE = TimelineBuilder.LoadTimeline(finalPath);  % TIMELINE_<Base>.mat, con SSA
    %
    %   ver build_timeline_database.m para el script driver completo.

    methods (Static)

        function entries = LoadNounLists(datadir)
            %LOADNOUNLISTS Parsea lista_NOUN_*.txt de `datadir`.
            %   Formato de cada linea (Google Ngrams POS-tagged):
            %     word_NOUN<TAB>year,count,books<TAB>year,count,books...
            %   Devuelve un struct array con campos: wordorig, word, years,
            %   samples, books.
            d = dir(fullfile(datadir, 'lista_NOUN_*.txt'));
            if isempty(d)
                error('TimelineBuilder:NoFiles', 'No se encontraron lista_NOUN_*.txt en %s', datadir);
            end
            entries = struct('wordorig', {}, 'word', {}, 'years', {}, 'samples', {}, 'books', {});
            for indfile = 1:length(d)
                fname = fullfile(d(indfile).folder, d(indfile).name);
                fprintf('[LoadNounLists] %s\n', d(indfile).name);
                fid = fopen(fname, 'r', 'n', 'UTF-8');
                while ~feof(fid)
                    tline = fgetl(fid);
                    if ~ischar(tline) || isempty(tline)
                        continue
                    end
                    indfirstspace = find(isspace(tline), 1, 'first');
                    if isempty(indfirstspace)
                        continue
                    end
                    wordorig = strrep(tline(1:indfirstspace-1), '_NOUN', '');
                    word = lower(wordorig);
                    scanned = textscan(tline(indfirstspace+1:end), '%d,%d,%d');
                    e.wordorig = wordorig;
                    e.word = word;
                    e.years = double(scanned{1});
                    e.samples = double(scanned{2});
                    e.books = double(scanned{3});
                    entries(end+1) = e; %#ok<AGROW>
                end
                fclose(fid);
                fprintf('[LoadNounLists] %d palabras acumuladas\n', length(entries));
            end
        end

        function [years, words, wordorig, matrix, coverage] = AlignToYearGrid(entries, yearFrom, yearTo)
            %ALIGNTOYEARGRID Convierte los (years,samples) dispersos de cada
            %entrada en una matriz densa (N palabras x T anios), rellenando
            %con 0 los anios sin dato -- mismo criterio que el `aux` de
            %LoadFunc.CargoListas.
            years = (yearFrom:yearTo)';
            t = length(years);
            n = length(entries);
            matrix = zeros(n, t);
            coverage = zeros(n, 1);
            words = cell(n, 1);
            wordorig = cell(n, 1);
            for i = 1:n
                e = entries(i);
                mask = e.years >= yearFrom & e.years <= yearTo;
                idx = e.years(mask) - yearFrom + 1;
                matrix(i, idx) = e.samples(mask);
                coverage(i) = sum(mask) / t;
                words{i} = e.word;
                wordorig{i} = e.wordorig;
            end
        end

        function [words, wordorig, matrix, coverage] = FilterByFrequency(words, wordorig, matrix, coverage, minTotal, minYearFrac)
            %FILTERBYFREQUENCY [OPCIONAL] Reimplementa el criterio de
            %LoadFunc.CargoListas/ColapsoNgram: frecuencia total minima,
            %cobertura minima de anios, longitud minima, primer caracter
            %alfabetico, sin puntos. Apagado por defecto en
            %build_timeline_database.m porque se asume que las listas ya
            %vienen filtradas a sustantivos validos.
            totals = sum(matrix, 2);
            n = length(words);
            keep = false(n, 1);
            for i = 1:n
                w = words{i};
                keep(i) = totals(i) >= minTotal ...
                    && coverage(i) >= minYearFrac ...
                    && length(w) >= 2 ...
                    && isstrprop(w(1), 'alpha') ...
                    && ~any(w == '.');
            end
            fprintf('[FilterByFrequency] %d/%d palabras pasan el filtro\n', sum(keep), n);
            words = words(keep); wordorig = wordorig(keep); matrix = matrix(keep, :); coverage = coverage(keep);
        end

        function [newWords, newWordorig, newMatrix] = CollapseCase(words, wordorig, matrix)
            %COLLAPSECASE Une entradas que solo difieren en mayusculas
            %(p.ej. 'Gato'/'gato'), sumando sus series -- equivalente a
            %LoadFunc.ColapsoMinusculas.
            lowerWords = lower(words);
            [uniqueWords, ~, ic] = unique(lowerWords);
            k = length(uniqueWords);
            newWords = uniqueWords;
            newWordorig = cell(k, 1);
            newMatrix = zeros(k, size(matrix, 2));
            for c = 1:k
                idx = find(ic == c);
                newMatrix(c, :) = sum(matrix(idx, :), 1);
                variants = wordorig(idx);
                newWordorig{c} = strjoin(unique(variants), ',');
            end
            fprintf('[CollapseCase] %d -> %d palabras\n', length(words), k);
        end

        function [words, wordorig, matrix] = RemoveSymbols(words, wordorig, matrix, language)
            %REMOVESYMBOLS Descarta palabras con simbolos no deseados para
            %el idioma dado -- equivalente a LoadFunc.SacoChirimbolos,
            %expresado como containers.Map en vez de switch/case.
            patterns = TimelineBuilder.SymbolPatterns();
            if ~isKey(patterns, language)
                warning('TimelineBuilder:NoSymbolPattern', ...
                    'No hay patron de simbolos definido para ''%s'', no se filtra nada', language);
                return
            end
            pattern = patterns(language);
            hasSymbol = ~cellfun(@isempty, regexp(words, pattern, 'once'));
            fprintf('[RemoveSymbols] %d/%d palabras quedan tras sacar simbolos (%s)\n', ...
                sum(~hasSymbol), length(words), language);
            words = words(~hasSymbol); wordorig = wordorig(~hasSymbol); matrix = matrix(~hasSymbol, :);
        end

        function patterns = SymbolPatterns()
            %SYMBOLPATTERNS Mismo criterio que LoadFunc.SacoChirimbolos.
            patterns = containers.Map();
            enPattern = ['[0-9.' char(39) char(230) char(233) ']'];
            for lang = {'en2020','ae2020','be2020','en2012','ae2012','be2012','fe2020'}
                patterns(lang{1}) = enPattern; %#ok<NASGU>
            end
            patterns('es2020') = '[.*]';
            patterns('es2012') = '[.*]';
            patterns('al2020') = '[.*]';
            patterns('it2020') = ['[' char(39) '.\-*]'];
            patterns('fr2020') = ['[0-9.' char(339) ']'];
        end

        function [words, wordorig, matrix] = CollapsePlurals(words, wordorig, matrix, language, exceptionsMap)
            %COLLAPSEPLURALS [OPCIONAL] Colapsa plurales regulares a su
            %singular por reglas de sufijo (best-effort, ver
            %build_timeline_database.py::collapse_plurals para el mismo
            %criterio en Python) y suma las series. `exceptionsMap`
            %(containers.Map, opcional) tiene prioridad sobre la regla de
            %sufijo, para plurales irregulares (p.ej. cargado desde
            %Data/<LANG>_PluralesIrregulares.xlsx con readtable).
            if nargin < 5 || isempty(exceptionsMap)
                exceptionsMap = containers.Map();
            end
            rules = TimelineBuilder.PluralSuffixRules(language);
            if isempty(rules) && exceptionsMap.Count == 0
                warning('TimelineBuilder:NoPluralRules', ...
                    'No hay reglas de plural para ''%s'', no se colapsa nada', language);
                return
            end
            guard = {'ss','us','is','ous'};
            singulars = cell(size(words));
            for i = 1:length(words)
                w = words{i};
                if isKey(exceptionsMap, w)
                    singulars{i} = exceptionsMap(w);
                    continue
                end
                if any(endsWith(w, guard))
                    singulars{i} = w;
                    continue
                end
                singulars{i} = w;
                for r = 1:size(rules, 1)
                    suf = rules{r, 1}; rep = rules{r, 2};
                    if endsWith(w, suf) && (length(w) - length(suf) + length(rep)) >= 2
                        singulars{i} = [w(1:end-length(suf)) rep];
                        break
                    end
                end
            end
            [words, wordorig, matrix] = TimelineBuilder.CollapseCase(singulars, wordorig, matrix);
        end

        function rules = PluralSuffixRules(language)
            %PLURALSUFFIXRULES Reglas de sufijo (orden = prioridad), Nx2 cell
            %{sufijo, reemplazo}. Aproximacion best-effort; idiomas sin
            %reglas conocidas (aleman/italiano/ruso) devuelven {} salvo que
            %se pase un exceptionsMap con CollapsePlurals.
            switch language
                case {'es2020','es2012'}
                    rules = {'ces','z'; 'es',''; 's',''};
                case {'en2020','ae2020','be2020'}
                    rules = {'ies','y'; 'es',''; 's',''};
                otherwise
                    rules = {};
            end
        end

        function totales = CargoTotales(path)
            %CARGOTOTALES Lee Data/Totales/Totales_<lang>.txt: una linea
            %'year,words,pages,books,year,words,pages,books,...' repetida
            %-- identico a LoadFunc.CargoTotales.
            raw = importdata(path);
            if iscell(raw); raw = raw{1}; end
            nums = sscanf(raw, '%f,');
            nums = reshape(nums, 4, [])';
            totales.year = nums(:, 1);
            totales.words = nums(:, 2);
            totales.pages = nums(:, 3);
            totales.books = nums(:, 4);
        end

        function freqrel = ComputeRelativeFrequency(matrix, years, totales)
            %COMPUTERELATIVEFREQUENCY freqrel(i,t) = samples(i,t) / total_palabras_del_anio_t.
            [tf, idx] = ismember(years, totales.year);
            if ~all(tf)
                error('TimelineBuilder:MissingTotales', 'El archivo de totales no cubre todos los anios pedidos');
            end
            denom = totales.words(idx)';
            freqrel = matrix ./ denom;
        end

        function TIMELINE = BuildRaw(datadir, totalesPath, language, baseName, yearFrom, yearTo, varargin)
            %BUILDRAW Corre los pasos 1-7 (todo lo que no requiere Python):
            %carga, [filtro de frecuencia opcional], colapso de mayusculas,
            %saco simbolos, [colapso de plurales opcional], normalizacion.
            %Deja trend/smoothed en cero -- completar con
            %Pipeline/python/build_timeline_database.py --resume-from
            %(stemming + SSA) o con tu propia implementacion de SSA en MATLAB.
            %
            %   Parametros opcionales (nombre-valor):
            %     'EnableFreqFilter' (false), 'MinTotal' (1e6), 'MinYearFrac' (0.95)
            %     'EnablePluralCollapse' (false), 'PluralExceptions' (containers.Map())
            p = inputParser;
            addParameter(p, 'EnableFreqFilter', false);
            addParameter(p, 'MinTotal', 1e6);
            addParameter(p, 'MinYearFrac', 0.95);
            addParameter(p, 'EnablePluralCollapse', false);
            addParameter(p, 'PluralExceptions', containers.Map());
            parse(p, varargin{:});
            opt = p.Results;

            entries = TimelineBuilder.LoadNounLists(datadir);
            [years, words, wordorig, matrix, coverage] = TimelineBuilder.AlignToYearGrid(entries, yearFrom, yearTo);

            if opt.EnableFreqFilter
                [words, wordorig, matrix, coverage] = TimelineBuilder.FilterByFrequency( ...
                    words, wordorig, matrix, coverage, opt.MinTotal, opt.MinYearFrac); %#ok<ASGLU>
            end

            [words, wordorig, matrix] = TimelineBuilder.CollapseCase(words, wordorig, matrix);
            [words, wordorig, matrix] = TimelineBuilder.RemoveSymbols(words, wordorig, matrix, language);

            if opt.EnablePluralCollapse
                [words, wordorig, matrix] = TimelineBuilder.CollapsePlurals( ...
                    words, wordorig, matrix, language, opt.PluralExceptions);
            end

            totales = TimelineBuilder.CargoTotales(totalesPath);
            freqrel = TimelineBuilder.ComputeRelativeFrequency(matrix, years, totales);
            tot = sum(matrix, 2);

            [~, order] = sort(tot, 'descend');
            TIMELINE.base = baseName;
            TIMELINE.years = years(:)';
            TIMELINE.word = words(order);
            TIMELINE.wordorig = wordorig(order);
            TIMELINE.samples = matrix(order, :);
            TIMELINE.freqrel = freqrel(order, :);
            TIMELINE.tot = tot(order);
            TIMELINE.trend = zeros(size(matrix(order, :)));
            TIMELINE.smoothed = zeros(size(matrix(order, :)));
        end

        function SaveTimeline(path, TIMELINE)
            %SAVETIMELINE Guarda TIMELINE (struct de arrays, ver
            %build_timeline_database.m para el esquema de campos) en el
            %mismo formato .mat que lee/escribe Pipeline/python/timeline_io.py.
            save(path, 'TIMELINE', '-v7');
        end

        function TIMELINE = LoadTimeline(path)
            %LOADTIMELINE Carga una base guardada con SaveTimeline (o con
            %timeline_io.save_timeline de Python -- mismo formato).
            S = load(path, 'TIMELINE');
            TIMELINE = S.TIMELINE;
        end

        function TS = ToLegacyStructArray(TIMELINE)
            %TOLEGACYSTRUCTARRAY Convierte el formato columnar TIMELINE
            %(un struct con campos vectoriales, ver arriba) al struct array
            %"viejo" TIMELINE(i).word / TIMELINE(i).trend / ... que usan
            %los scripts originales del repo (AnalisisPaso0.m, ExtraigoWord.m,
            %etc.), por si hace falta reusar alguno tal cual.
            n = length(TIMELINE.word);
            TS = struct([]);
            for i = 1:n
                TS(i).word = TIMELINE.word{i};
                TS(i).wordorig = TIMELINE.wordorig{i};
                TS(i).samples = TIMELINE.samples(i, :)';
                TS(i).freqrel = TIMELINE.freqrel(i, :)';
                TS(i).tot = TIMELINE.tot(i);
                TS(i).trend = TIMELINE.trend(i, :)';
                TS(i).smoothed = TIMELINE.smoothed(i, :)';
            end
        end

    end
end
