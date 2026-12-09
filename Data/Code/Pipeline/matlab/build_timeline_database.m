%% build_timeline_database.m
% Driver: arma la base TIMELINE_<Base>.mat a partir de las listas de
% sustantivos ya descargadas de Google Books Ngrams y ya filtradas a
% sustantivos (lista_NOUN_*.txt), usando TimelineBuilder.m.
%
% Version prolijizada/documentada de la bitacora ArmarTIMELINE.m (bloques
% "cargar datos de Google" + "lematizar" + "trends y osc"). Ver
% Pipeline/README.md para el pipeline completo y el orden de pasos.
%
% Este script hace los pasos 1-7 (todo lo que no requiere Python) y guarda
% un TIMELINE_<Base>_raw.mat con trend/smoothed en cero. Para terminar la
% base (stemming opcional + SSA), correr en una terminal:
%
%   cd Pipeline/python
%   python build_timeline_database.py --resume-from ..\..\Data\TIMELINES\TIMELINE_<Base>_raw.mat ^
%       --enable-stemming --language es2020 --out ..\..\Data\TIMELINES\TIMELINE_<Base>.mat
%
% (windows: usar ^ para continuar linea en cmd, ` en PowerShell, \ en bash)

clear all %#ok<CLALL>
cfg = config_paths();

%% --- parametros a editar por corrida ---
language = 'ae2020';       % codigo de idioma del proyecto (ver TimelineBuilder.SymbolPatterns)
baseName = 'American';       % nombre de la base de salida
yearFrom = 2015; % 1820;
yearTo   = 2019;
datadir     = fullfile(cfg.data_dir, language, 'raw');           % lista_NOUN_*.txt
totalesPath = fullfile(cfg.data_dir, 'Totales', ['Totales_' language '.txt']);

%% --- armado (pasos 1-7) ---
TIMELINE = TimelineBuilder.BuildRaw(datadir, totalesPath, language, baseName, yearFrom, yearTo, ...
    'EnableFreqFilter', false, ...       % prender si las listas NO vienen ya filtradas
    'EnablePluralCollapse', false);      % prender para colapsar plurales regulares por sufijo

rawPath = fullfile(cfg.timelines_dir, sprintf('TIMELINE_%s_raw.mat', baseName));
TimelineBuilder.SaveTimeline(rawPath, TIMELINE);
fprintf('Guardado %s (%d palabras x %d anios) -- falta stemming/SSA, ver encabezado de este script\n', ...
    rawPath, length(TIMELINE.word), length(TIMELINE.years));
