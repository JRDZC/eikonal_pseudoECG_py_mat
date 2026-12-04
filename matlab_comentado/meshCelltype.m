function c = meshCelltype( M )
% (COMENTADO LINEA POR LINEA)
% Devuelve el tipo de celda VTK de la malla M (3 linea, 5 triangulo, 10 tetraedro...).
% Si M.celltype existe, lo valida; si no, lo deduce de cuantos nodos tiene cada elemento.

  % EMPTY_CELL                       = 0,
  % VERTEX                           = 1,
  % POLY_VERTEX                      = 2,
  % LINE                             = 3,
  % POLY_LINE                        = 4,
  % TRIANGLE                         = 5,
  % TRIANGLE_STRIP                   = 6,
  % POLYGON                          = 7,
  % PIXEL                            = 8,
  % QUAD                             = 9,
  % TETRA                            = 10,

  % Dimensiones espaciales por defecto: 3.
  nsd = 3;  %default NumberOfSpatialDimensions
  % Si hay coordenadas, son tantas como columnas de xyz (2D o 3D).
  if isfield( M , 'xyz' ), nsd = size( M.xyz ,2); end
  % Nodos por elemento: aun desconocido.
  nnf = []; %default NumberOfNodesPerFace
  % Si hay elementos, son las columnas de tri.
  if isfield( M , 'tri' ), nnf = size( M.tri ,2); end

  % Si la malla ya dice su tipo de celda...
  if isfield( M , 'celltype' )
    c = M.celltype;
    % Si hay un tipo por elemento (vector)...
    if ~isscalar(c)
      % ...debe haber uno por cada elemento...
      if numel(c) ~= size( M.tri ,1)
        error('incorrect number of celltypes specified.');
      end
      % ...y si todos son iguales se reduce a un escalar.
      if all( c == c(1) )
        c = c(1);
      end
    end
    % Si es un solo tipo, revisa que coincida con los nodos por elemento.
    if isscalar( c )
      switch c
        % Tipos no soportados o incoherentes -> error.
        case 0,  error('celltype = 0?');
        case 1,  if ~isempty(nnf) &&  nnf ~= 1, error('celltype is 1 (POINT), then NumberOfNodesPerFace should be 1.'); end
        case 2,  error('celltype = 2?');
        case 3,  if ~isempty(nnf) &&  nnf ~= 2, error('celltype is 3 (LINE), then NumberOfNodesPerFace should be 2.'); end
        case 4,  error('celltype = 4?');
        case 5,  if ~isempty(nnf) &&  nnf ~= 3, error('celltype is 5 (TRIANGLE), then NumberOfNodesPerFace should be 3.'); end
        case 6,  error('celltype = 6?');
        case 7,  error('celltype = 7?');
        case 8,  error('celltype = 8?');
        case 9,  if ~isempty(nnf) &&  nnf ~= 4, error('celltype is 9 (QUAD), then NumberOfNodesPerFace should be 4.'); end
        case 10, if ~isempty(nnf) &&  nnf ~= 4, error('celltype is 10 (TETRA), then NumberOfNodesPerFace should be 4.'); end
      end
    end
  % Si no hay celltype, se deduce de [nodos por elemento , dimensiones].
  else
    Mtype = [ nnf , nsd ];
    % "if 0" vacio: solo permite alinear los elseif de abajo.
    if     0
    % 1 nodo -> punto.
    elseif isequal( Mtype , [1 3] ) || isequal( Mtype , [1 2] )
      c = 1;
    % 2 nodos -> linea.
    elseif isequal( Mtype , [2 3] ) || isequal( Mtype , [2 2] )
      c = 3;
    % 3 nodos -> triangulo.
    elseif isequal( Mtype , [3 3] ) || isequal( Mtype , [3 2] )
      c = 5;
    % 4 nodos en 2D -> cuadrilatero.
    elseif isequal( Mtype , [4 2] )
      c = 9;
    % 4 nodos en 3D -> tetraedro.
    elseif isequal( Mtype , [4 3] )
      c = 10;
    % Cualquier otra combinacion -> desconocido (0).
    else
      c = 0;
      %error('unknown type of mesh');
    end
  end

end
