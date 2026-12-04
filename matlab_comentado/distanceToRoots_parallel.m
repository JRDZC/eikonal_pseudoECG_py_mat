function d = distanceToRoots_parallel( WA , ROOTS , useParallel )
% d = distanceToRoots_parallel( WA , ROOTS , useParallel )
% Igual que distanceToRoots.m, pero calcula el camino mas corto desde cada raiz en
% paralelo (parfor) y se queda con el minimo. Sin Parallel Computing Toolbox, o con
% useParallel = false, corre en serie y da el mismo resultado.
%
%   WA    : struct de malla, { aristas , pesos } o matriz dispersa (como distanceToRoots)
%   ROOTS : indices de los nodos raiz
%   d     : tiempo minimo de cada nodo a cualquiera de las raices (Inf si no hay camino)

  if nargin < 3 || isempty( useParallel ), useParallel = true; end

  if isstruct( WA )
    [e,el] = meshEdges( WA );
    WA = sparse( e(:,2) , e(:,1) , el , size( WA.xyz ,1) , size( WA.xyz ,1) );
  elseif iscell( WA )
    e = WA{1}; el = WA{2}; N = max( e(:) );
    WA = sparse( e(:,2) , e(:,1) , el , N , N );
  elseif issparse( WA )
  else
    error('invalid input');
  end

  N     = size( WA , 1 );
  ROOTS = ROOTS(:).';
  d     = Inf( N , 1 );

  G = graph(e(:,1),e(:,2), el);%unidirected

  % Numero maximo de trabajadores para parfor: 0 = en serie
  if useParallel && numel( ROOTS ) > 1, M = Inf; else, M = 0; end

  if exist( 'graphshortestpath' , 'file' )          % Bioinformatics Toolbox (codigo original)
    parfor ( r = 1:numel( ROOTS ) , M )

%       d = min( d , graphshortestpath( WA , ROOTS(r) , 'Directed' , false ).' );   % reduccion


      [TR,dist]=shortestpathtree( G , ROOTS(r));
      d = min( d , dist');
       
       
       %TR = shortestpathtree(G,s) returns a directed graph, TR, that contains the tree 
       % of shortest paths from source node s to all other nodes in the graph. If the graph 
       % is weighted (that is, G.Edges contains a variable Weight), then those weights are 
       % used as the distances along the edges in the graph. Otherwise, all edge distances 
       % are taken to be 1. 
       % [TR,D] = shortestpathtree(___) additionally returns the shortest path distance between nodes in the tree.

 

    end
  else                                              % MATLAB base: graph + distances
    [i,j,w] = find( tril( WA ) );                   % no dirigido: triangulo inferior
    G = graph( i , j , w , N );
    if M == 0
      d = min( distances( G , ROOTS ) , [] , 1 ).';
    else
      parfor ( r = 1:numel( ROOTS ) , M )
        d = min( d , distances( G , ROOTS(r) ).' );   % reduccion
      end
    end
  end

end
