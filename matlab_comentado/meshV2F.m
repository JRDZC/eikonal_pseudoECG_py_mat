function F = meshV2F( M , V , mode )
% (COMENTADO LINEA POR LINEA)
% Pasa un campo por nodo (V, n x c) a un campo por elemento (F, m x c).
%   mode texto  : suma, promedio o promedio ponderado (longitud, area, volumen...)
%   mode funcion: se aplica a los valores de los nodos de cada elemento con
%                 accumarray (lo que usa ForwardJimena: all(v==v(1))*v(1))

  % Por defecto: ponderado por area.
  if nargin < 3, mode = 'area'; end

  % Numero de elementos, nodos por elemento y numero de nodos.
  nF = size( M.tri ,1);
  nS = size( M.tri ,2);
  nV = size( M.xyz ,1);

  % V puede ser una funcion: se evalua sobre la malla o sobre las coordenadas.
  if isa( V , 'function_handle' )
    try, V = feval( V , M ); catch
    try, V = feval( V , M.xyz ); catch
      error('invalid function to evaluate on mesh');
    end; end
  % V puede ser el nombre de un campo ('Algo' -> M.xyzAlgo, o el nombre completo).
  elseif ischar( V )
    try, V = M.(['xyz',V]); catch
    try, V = M.(V); catch
      error('invalid attribute name.');
    end; end
  end
  % Debe haber un valor por nodo.
  if size( V ,1) ~= nV
    error('invalid per-vertices-field');
  end

  % Tamano de la salida: como V pero con nF filas.
  sz = size( V );
  sz(1) = nF;
  % V como matriz 2D (n x columnas).
  V = V(:,:);

  % --- Modos por nombre ---
  if ischar( mode )

    % W: pesos; N: normalizacion.
    N = []; W = [];
    switch lower(mode)
      % Suma de los valores de los nodos.
      case {'s','sum'}
        W = 1;
        N = 1;

      % Promedio simple: cada nodo pesa 1/(nodos por elemento).
      case {'m','mean','average'}
        W = 1/size( M.tri ,2);
        N = 1;
        %N = accumarray(  M.tri(:) , 1 );


      % Ponderado por longitud (solo lineas).
      case {'l','length'}
        if meshCelltype(M) ~= 3, error('invalid weighting for the celltype'); end
        W = meshQuality( M , 'length' );
        N = 1;

      % Ponderado y normalizado por longitud.
      case {'nl','nlength','normalizedl','normalizedlength'}
        if meshCelltype(M) ~= 3, error('invalid weighting for the celltype'); end
        W = meshQuality( M , 'length' );

      % Ponderado por area (solo triangulos).
      case {'a','area'}
        if meshCelltype(M) ~= 5, error('invalid weighting for the celltype'); end
        W = meshQuality( M , 'area' );
        N = 1;

      case {'na','narea','normalizeda','normalizedarea'}
        if meshCelltype(M) ~= 5, error('invalid weighting for the celltype'); end
        W = meshQuality( M , 'area' );

      % Ponderado por volumen (solo tetraedros).
      case {'v','vol','volume'}
        if meshCelltype(M) ~= 10, error('invalid weighting for the celltype'); end
        W = meshQuality( M , 'volume' );
        N = 1;

      case {'nv','nvol','nvolume','normalizedv','normalizedvol','normalizedvolume'}
        if meshCelltype(M) ~= 10, error('invalid weighting for the celltype'); end
        W = meshQuality( M , 'volume' );

      % Ponderado por angulos (triangulos).
      case {'g','angles'}
        if meshCelltype(M) ~= 5, error('invalid weighting for the celltype'); end
        W = meshQuality( M , 'angles' );
        N = 1;

      otherwise, error('invalid weighting option');
    end

    % Aplica los pesos segun su forma.
    if     isempty( W )
    % W ya es una matriz dispersa elementos x nodos. (Ojo: nT no esta
    % definida en esta funcion; esta rama daria error si se alcanza.)
    elseif issparse( W ) && size( W ,2) == nT && size( W ,1) == nF
      F = W * V;
      if isempty(N), N = sum( W ,2); end
    % W escalar: matriz dispersa con W en (elemento, cada uno de sus nodos).
    elseif isscalar( W )
      Tid = ( 1:nF ).';
      W = sparse( repmat( Tid ,nS,1) , double( M.tri ) , W ,nF,nV);
      % F = suma ponderada de los valores de los nodos de cada elemento.
      F = W * double( V );
      if isempty(N), N = sum( W ,2); end
    % W con un peso por elemento.
    elseif size( W ,1) == nF
      Tid = ( 1:nF ).';
      W = repmat(W,1,nS/size(W,2));
      % (Ojo: esta matriz queda nodos x elementos, al reves que la de arriba.)
      W = sparse( M.tri , repmat( Tid ,nS,1) , W ,nV,nF);
      F = W * V;
      if isempty(N), N = sum( W ,2); end
    else
      error('incorrect W matrix');
    end

    %if required, normalized by N
    % Normaliza si hace falta.
    if 0
    % N = 1: nada.
    elseif isscalar( N ) && N == 1
    elseif size( N ,1) == nV && size( N ,2) == 2 && all( N == 1 )
    % Un N por fila: divide cada fila.
    elseif size( N ,1) == nV && size( N ,2) == 1
      F = bsxfun( @rdivide , F , N );
    % N escalar distinto de 1.
    elseif isscalar( N )
      F = F * (1/N);
    else
      error('incorrect normalization step');
    end

  % --- Modo funcion (el de ForwardJimena) ---
  elseif isa( mode , 'function_handle' )

    % Numero de columnas de V.
    nC = size( V ,2);
    % Salida inicial en NaN.
    F = NaN( nF , nC );

    % Numero de elemento repetido para cada uno de sus nodos, en el mismo
    % orden que M.tri(:) (primero todos los nodos 1, luego los 2...).
    Fid = ( 1:nF ).';
    Fid = repmat( Fid , nS , 1 );

    % Para cada columna de V: accumarray agrupa los valores de los nodos de
    % cada elemento y les aplica la funcion mode (p. ej. all(v==v(1))*v(1)).
    % Es comodo pero lento con millones de elementos.
    for c = 1:nC
      F(:,c) = accumarray( Fid , V( M.tri(:) ,c) , [nF,1] , mode );
    end

  end

  % Devuelve con la forma original (por si V tenia mas dimensiones).
  F = reshape( F , sz );
end
