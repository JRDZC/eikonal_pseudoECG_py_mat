function d = distanceToRoots( WA , ROOTS )
% (COMENTADO LINEA POR LINEA)
% Tiempo minimo de cada nodo a cualquiera de las raices (Dijkstra).
%   WA    : malla (struct), { aristas , pesos } o matriz dispersa de adyacencia
%   ROOTS : indices de los nodos raiz
%
% MODIFICADO: ya no usa graphshortestpath, que fue eliminada de MATLAB
% ("GRAPHSHORTESTPATH has been removed. Use SHORTESTPATH or SHORTESTPATHTREE
% instead."). El archivo sigue existiendo pero solo lanza ese error, por eso
% el "if exist('graphshortestpath','file')" del original entraba ahi y fallaba.
% Ahora siempre se usa el objeto graph de MATLAB base (R2015b+) con distances,
% que hace el mismo Dijkstra que shortestpathtree pero para todas las raices
% en una sola llamada.

  % Caso 1: WA es una malla -> se sacan sus aristas y longitudes.
  if isstruct( WA )
    % e: aristas (k x 2), el: longitud de cada arista.
    [e,el] = meshEdges( WA );
    % Matriz de adyacencia n x n: WA(nodo2, nodo1) = longitud (triangulo inferior).
    WA = sparse( e(:,2) , e(:,1) , el , size( WA.xyz ,1) , size( WA.xyz ,1) );
  % Caso 2: WA = { aristas , pesos } (lo que usa ForwardJimena).
  elseif iscell( WA )
    % e = W.tri, el = W.triT; N = numero de nodos (indice maximo usado).
    e = WA{1}; el = WA{2}; N = max( e(:) );
    % Adyacencia N x N con los tiempos como pesos. Como e(:,2) > e(:,1) (aristas
    % ordenadas), todo cae en el triangulo inferior. Nota: sparse descarta los
    % pesos exactamente 0.
    WA = sparse( e(:,2) , e(:,1) , el , N , N );
  % Caso 3: ya es una matriz dispersa -> no hay que hacer nada.
  elseif issparse( WA )
  % Cualquier otra cosa es un error.
  else
    error('invalid input');
  end


  % i, j, w: filas, columnas y pesos del triangulo inferior (cada arista una vez).
  [i,j,w] = find( tril( WA ) );
  % Grafo NO dirigido con N nodos y los tiempos como pesos.
  G = graph( i , j , w , size( WA ,1) );
  % distances(G, ROOTS): matriz (raices x nodos) con el camino mas corto desde
  % cada raiz a cada nodo (Inf si no hay camino). Equivale a llamar
  % [~, D] = shortestpathtree(G, ROOTS(r)) para cada raiz.
  % min(..., [], 1): minimo por columna = tiempo desde la raiz mas cercana.
  % .' : lo deja como vector columna (n x 1).
  d = min( distances( G , ROOTS(:).' ) , [] , 1 ).';


end
