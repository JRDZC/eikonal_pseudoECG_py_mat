function M = MeshBoundary( M , tidyAfter )
% (COMENTADO LINEA POR LINEA)
% Borde de una malla: para tetraedros, los triangulos de la superficie; para
% triangulos, las aristas del borde; para lineas, los extremos.
% Un elemento del borde es una cara que pertenece a UN solo elemento.
%
%
% MeshBoundary( struct('xyz',[0 0;1 0;1 1],'tri',[1 2 3]) ), ans.tri
%    works Ok!!
%
% MeshBoundary( struct('xyz',[0 0;1 0;1 1],'tri',[1 1 2]) ), ans.tri
%    FAILS!!
%
%
%
%

  % Por defecto no se limpia la malla al final.
  if nargin < 2, tidyAfter = false; end

  % asMESH: se recibio un struct (true) o solo la matriz de elementos (false).
  asMESH = true;
  if ~isstruct( M )
    asMESH = false;
    % Envuelve la matriz en un struct para trabajar igual.
    M = struct('tri',M);
  end
%   if ~isfield( M , 'xyz' )
%     M.xyz = zeros( 0 , 3 );
%   end

  % Tipo de celda (3 linea, 5 triangulo, 10 tetraedro).
  M.celltype = meshCelltype( M );


  switch M.celltype
    % --- Lineas: el borde son los nodos que aparecen una sola vez ---
    case 3
      % Todos los extremos de todas las lineas en una columna.
      allF = [ M.tri(:,1) ; M.tri(:,2) ];
      % Para cada extremo, el numero de linea de la que viene.
      IDXs = repmat( (1:size(M.tri,1)).' ,[1 2] ); IDXs = IDXs(:);
      F    = allF;
      % u: nodos distintos; c: a cual de u corresponde cada entrada.
      [u,~,c] = unique( F );
      % Cuantas veces aparece cada nodo.
      c = accumarray( c(:) , 1);
      % Nodos que aparecen una sola vez.
      u = u( c == 1 ,:);
      % Entradas que son esos nodos.
      w = ismember( F , u );
      % Se guarda de que linea viene cada uno...
      IDXs  = IDXs(w);
      % ...y los nodos del borde.
      M.tri = allF( w ,:);

      M.celltype = 3;

    % --- Triangulos: el borde son las aristas que pertenecen a un solo triangulo ---
    case 5
      % Las 3 aristas de cada triangulo (con su orientacion).
      allF = [ M.tri(:,[1,2]) ; M.tri(:,[2,3]) ; M.tri(:,[3,1]) ];
      % Triangulo de origen de cada arista.
      IDXs = repmat( (1:size(M.tri,1)).' ,[1 3] ); IDXs = IDXs(:);
      % Aristas ordenadas (menor, mayor) para reconocer repetidas.
      F    = sort( allF ,2);
      % Aristas distintas y a cual corresponde cada una.
      [u,~,c] = unique( F , 'rows' );
      % Cuantas veces aparece cada arista.
      c = accumarray( c(:) , 1);
      % Las que aparecen una vez son de borde.
      u = u( c == 1 ,:);
      w = ismember( F , u , 'rows' );
      IDXs  = IDXs(w);
      % Se devuelven con la orientacion original.
      M.tri = allF( w ,:);

      % El resultado son lineas.
      M.celltype = 3;


    % --- Tetraedros: el borde son las caras que pertenecen a un solo tetraedro ---
    case 10
      % Las 4 caras de cada tetraedro, con un orden de nodos que (para
      % tetraedros bien orientados) apunta la normal hacia afuera.
      allF = [ M.tri(:,[2,3,4]) ; M.tri(:,[4,3,1]) ; M.tri(:,[1,2,4]) ; M.tri(:,[1,3,2]) ];
      % Tetraedro de origen de cada cara.
      IDXs = repmat( (1:size(M.tri,1)).' ,[1 4] ); IDXs = IDXs(:);
      % Caras con los nodos ordenados, para reconocer la misma cara vista
      % desde los dos tetraedros vecinos.
      F    = sort( allF ,2);
      % Caras distintas.
      [u,~,c] = unique( F , 'rows' );
      % Cuantas veces aparece cada cara (1 = borde, 2 = interior).
      c = accumarray( c(:) , 1);
      % Caras de borde.
      u = u( c == 1 ,:);
      % Cuales de la lista completa son de borde.
      w = ismember( F , u , 'rows' );
      % Tetraedro de origen de cada cara de borde.
      IDXs  = IDXs(w);
      % Triangulos de la superficie, con su orientacion original. Los indices
      % siguen siendo los de M.xyz (no se renumera nada).
      M.tri = allF( w ,:);

      % El resultado son triangulos.
      M.celltype = 5;


  end

  % Si se recibio un struct...
  if asMESH

    % ...los campos por elemento ('triVOL', 'triCENTER', ...) se reducen a
    % los elementos de origen de cada cara de borde.
    for f = fieldnames(M).'
      if ~strncmp( f{1} , 'tri' , 3 ) || strcmp( f{1} , 'tri' ), continue; end
      M.( f{1} ) = M.( f{1} )( IDXs ,:,:,:,:,:,:);
    end
    % Se borra celltype si quedo como triangulo o linea (se puede deducir).
    if      M.celltype == 5
      M = rmfield( M ,'celltype' );
    elseif  M.celltype == 3
      M = rmfield( M ,'celltype' );
    end

    % Opcionalmente se limpia (quita nodos no usados y los renumera).
    if tidyAfter
      M = MeshTidy( M ,NaN);
    end

  % Si se recibio solo la matriz, se devuelve solo la matriz del borde.
  else

    M = M.tri;

  end

end
