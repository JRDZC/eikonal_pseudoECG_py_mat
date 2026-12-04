function C = meshFacesCenter( M )
% (COMENTADO LINEA POR LINEA)
% Centro (promedio de los nodos) de cada elemento de la malla M.
% Sirve para tetraedros (4 nodos), triangulos (3) o lineas (2).

  % Por dentro hacia afuera:
  %   M.xyz( M.tri(:) , :)          coordenadas de todos los nodos de todos los
  %                                 elementos, columna por columna de tri:
  %                                 (m*k) x 3, con m elementos de k nodos
  %   reshape(..., [m , k , 3])     m x k x 3: elemento, nodo local, coordenada
  %   permute(..., [1 3 2])         m x 3 x k
  %   mean(..., 3)                  promedio sobre los k nodos -> m x 3
  C = mean( permute( reshape( M.xyz( M.tri(:) , :) , [ size( M.tri , 1 ) , size(M.tri,2) , size( M.xyz,2) ] ) , [1 3 2] ) , 3 );


end
