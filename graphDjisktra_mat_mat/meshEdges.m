function [E,EL] = meshEdges( M , XYZ )
% (COMENTADO LINEA POR LINEA)
% Aristas unicas de una malla y, opcionalmente, sus longitudes.
%   E = meshEdges( M )             aristas (k x 2)
%   [E,EL] = meshEdges( M )        aristas y longitudes
%   EL = meshEdges( M , XYZ )      solo longitudes, usando las coordenadas XYZ

  % asMESH indica si se recibio una malla (struct) o solo la matriz tri.
  asMESH = true;
  % Si M no es struct, es la matriz de elementos: se envuelve en un struct.
  if ~isstruct( M )
    asMESH = false;
    M = struct( 'tri' , M );
  end

  % Lista de aristas, empieza vacia.
  E = [];
  % Para cada par de nodos locales (i, j) con i < j: en un tetraedro son los
  % 6 pares (1,2) (1,3) (1,4) (2,3) (2,4) (3,4)...
  for i = 1:size( M.tri , 2 )
    for j = i+1:size( M.tri , 2 )
      % ...agrega esas aristas de todos los elementos.
      E = [ E ; M.tri(:,[i,j]) ];
    end
  end
  % Si los elementos tienen mas de 2 nodos (hay aristas repetidas entre
  % elementos vecinos), se ordena cada arista (menor, mayor) y se quitan
  % las repetidas. Quedan ordenadas por filas.
  if size( M.tri ,2) > 2
    E = unique( sort( E , 2 ) , 'rows' );
  end

  % Si se piden 2 salidas, la segunda son las longitudes.
  if nargout > 1
    % Con XYZ dado se usan esas coordenadas.
    if nargin > 1
      M.xyz = XYZ;
    end
    % Longitud = norma de (nodo2 - nodo1).
    EL = sqrt( sum( ( M.xyz( E(:,2) ,:)-M.xyz( E(:,1) ,:) ).^2 ,2) );
  % Con una sola salida pero con XYZ, la salida E pasa a ser las longitudes.
  elseif nargin > 1
    % Si XYZ no es struct, se crea uno con esas coordenadas.
    % (Ojo: si XYZ SI es struct, M no se actualiza y M.xyz no existe.)
    if ~isstruct( XYZ )
      M = struct( 'xyz' , XYZ );
    end
    E = sqrt( sum( ( M.xyz( E(:,2) ,:)-M.xyz( E(:,1) ,:) ).^2 ,2) );
  end

end
