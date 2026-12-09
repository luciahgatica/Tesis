% =====================================================================
% ARCHIVO ORIGINAL (copia sin cambios, solo se agrego esta cabecera).
% =====================================================================
% QUE ES: clase chica que representa una palabra dentro de la base,
% usada por Corpus.m (mismo folder) como alternativa al struct plano que
% usa LoadFunc.m. Cada instancia guarda: la palabra normalizada (`word`),
% sus variantes de mayusculas/minusculas originales (`wordorig`), los
% anios con datos (`years`) y el conteo por anio (`samples`); los campos
% `tot`, `freqrel`, `smoothed` y `trend` se completan mas adelante en el
% pipeline (normalizacion y SSA).
% =====================================================================

classdef Word
    properties
        word
        wordorig
        years
        samples
        tot
        freqrel
        smoothed
        trend
    end
    methods
        function obj=Word(varargin)%Word(word,wordorig,years,samples)
            obj.word=varargin{1};
            obj.wordorig=varargin{2};
            obj.years=varargin{3};
            obj.samples=varargin{4};
            
        end
        
    end
end