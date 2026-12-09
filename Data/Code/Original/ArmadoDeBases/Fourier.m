function [f,P1] = Fourier(vec,Fs)

%normalizo cada palabra por su amplitud (medida con std)
%     redmat = redmat./repmat(std(redmat),filas,1);
%     vec = redmat(:,randperm(columnas));%shuffleo las palabras

% Necesito que no todas las series tengan justo 270
% corto todas las series en un numero aleatorio 1:100, los primeros datos
% Para cortarlos, primero los hago nan, despues concateno, y borro nans
% for indvec = 1 : size(vec,2)
%     hastadonde = randi(100)-1;
%     vec(1:hastadonde,indvec) = nan; %pongo nans para borrar
% end

%concateno todo
vec = vec(:)';
vec(isnan(vec))=[];
vec = vec - mean(vec);
vec = detrend(vec);
L = length(vec);

Y = fft(vec);
P2 = abs(Y/L);
P1 = P2(round(1:L/2+1));
P1(2:end-1) = 2*P1(2:end-1);
f = Fs*(0:(L/2))/L;




end