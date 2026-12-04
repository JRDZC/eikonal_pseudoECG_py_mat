function G = meshGradient( M , V )
% (COMENTADO LINEA POR LINEA)
% Gradiente de un campo nodal en una malla de tetraedros.
%   G = meshGradient( M )      operador disperso (3*m x n): reshape(G*V,[],3) es el
%                              gradiente (m x 3) de cualquier V (n x 1)
%   G = meshGradient( M , V )  directamente el gradiente (m x 3) de V
%
% H.xyzV = randn( size(H.xyz,1) ,1); maxnorm( reshape( meshGradient( H ) * H.xyzV ,[],3) , meshGradient( H , H.xyzV ) )
%

  % Si se dio V, se valida.
  if nargin > 1

    % V puede ser el nombre de un campo: 'xyzAlgo'...
    if ischar( V ) && strncmp( V , 'xyz' , 3 )
      V = M.(V);
    % ...o 'Algo' (se le antepone 'xyz').
    elseif ischar( V )
      V = M.([ 'xyz' , V ]);
    end

    % Un valor por nodo.
    if size( V , 1 ) ~= size( M.xyz , 1 )
      error('Number of nodes and number of scalar values must coincide.');
    end
    % Solo campos escalares (una columna).
    if size( V , 2 ) ~= 1
      error('Only scalar values are allowed.');
    end

  end

  % Fuerza tetraedros: con esto el caso 5 de abajo nunca se usa.
  M.celltype = 10;
  % Los indices como double (sparse los necesita asi).
  M.tri = double( M.tri );


  switch M.celltype
    % Lineas: no implementado.
    case 3
      error('not implemented yet');

    % Triangulos (nunca se alcanza por la linea M.celltype = 10).
    case 5

      nV = size( M.xyz ,1);
      nT = size( M.tri ,1);

      % Normal y doble del area de cada triangulo (funciones no incluidas).
      N = meshNormals( M );
      A2 = meshQuality( M , 'area' ) * 2;

      G = sparse(0);

      % Gradiente de la funcion de forma de cada vertice: (arista opuesta x N) / (2*area).
      G = G + sparse( 1:(3*nT) , M.tri(:,1)*[1 1 1] , bsxfun( @rdivide , cross( M.xyz( M.tri(:,3) ,:) - M.xyz( M.tri(:,2) ,:) , N ) , A2 ) , 3*nT , nV );
      G = G + sparse( 1:(3*nT) , M.tri(:,2)*[1 1 1] , bsxfun( @rdivide , cross( M.xyz( M.tri(:,1) ,:) - M.xyz( M.tri(:,3) ,:) , N ) , A2 ) , 3*nT , nV );
      G = G + sparse( 1:(3*nT) , M.tri(:,3)*[1 1 1] , bsxfun( @rdivide , cross( M.xyz( M.tri(:,2) ,:) - M.xyz( M.tri(:,1) ,:) , N ) , A2 ) , 3*nT , nV );

      % Con V, se aplica el operador.
      if nargin > 1
        G = G * V;
        G = reshape( G , nT , 3 );
      end

    % Tetraedros.
    case 10

      % Coordenadas x, y, z de los nodos 1..4 de cada tetraedro (vectores m x 1).
      X1 = M.xyz( M.tri(:,1) ,1); Y1 = M.xyz( M.tri(:,1) ,2); Z1 = M.xyz( M.tri(:,1) ,3);
      X2 = M.xyz( M.tri(:,2) ,1); Y2 = M.xyz( M.tri(:,2) ,2); Z2 = M.xyz( M.tri(:,2) ,3);
      X3 = M.xyz( M.tri(:,3) ,1); Y3 = M.xyz( M.tri(:,3) ,2); Z3 = M.xyz( M.tri(:,3) ,3);
      X4 = M.xyz( M.tri(:,4) ,1); Y4 = M.xyz( M.tri(:,4) ,2); Z4 = M.xyz( M.tri(:,4) ,3);

      % Matriz 3 x 3 por tetraedro (3 x 3 x m) cuyas FILAS son las aristas
      % P2-P1, P3-P1, P4-P1. El gradiente g cumple MAT*g = [V2-V1; V3-V1; V4-V1].
      MAT = permute( reshape( [ X2-X1 , X3-X1 , X4-X1 , Y2-Y1 , Y3-Y1 , Y4-Y1 , Z2-Z1 , Z3-Z1 , Z4-Z1 ] , [ numel(X1) , 3 , 3 ] ) , [ 2 3 1 ] );
      % Inversa de todas las matrices a la vez (funsym3x3, no incluida)...
      try
        iMAT = funsym3x3( MAT , [] , 'inv' );
      % ...y si no existe, una por una con un ciclo (lento en mallas grandes).
      catch
        iMAT = NaN( size( MAT ) );
        %tic
        for k = 1:size( iMAT ,3)
          % MAT \ eye(3) = inversa de MAT.
          iMAT(:,:,k) = MAT(:,:,k) \ eye(3);
        end
        %toc
      end

      % Con V: gradiente directo.
      if nargin > 1

        % Valor de V en los 4 nodos de cada tetraedro.
        V1 = V( M.tri(:,1) ,1);
        V2 = V( M.tri(:,2) ,1);
        V3 = V( M.tri(:,3) ,1);
        V4 = V( M.tri(:,4) ,1);

        % Diferencias [V2-V1, V3-V1, V4-V1] como 3 x 1 x m.
        V = permute( [V2-V1,V3-V1,V4-V1] , [2 3 1] );

        % g = iMAT * dV para cada tetraedro (producto matriz-vector por paginas);
        % el resultado se acomoda como m x 3.
        G = permute( sum( bsxfun( @times , iMAT , permute( V ,[2 1 3] ) ) , 2 ) , [3 1 2] );

      % Sin V: se arma el operador disperso.
      else

        nV = size( M.xyz , 1 );
        nT = size( M.tri , 1 );

        % Gk (m x n): matriz que "selecciona" el valor del nodo k de cada tetraedro.
        G1 = sparse( 1:nT , double(M.tri(:,1)) , 1 , nT , nV );
        G2 = sparse( 1:nT ,double( M.tri(:,2)) , 1 , nT , nV );
        G3 = sparse( 1:nT ,double( M.tri(:,3)) , 1 , nT , nV );
        G4 = sparse( 1:nT , double(M.tri(:,4)) , 1 , nT , nV );

        % G*V da [V2-V1 ; V3-V1 ; V4-V1] apilados (3m x 1).
        G = [ G2-G1 ; G3-G1 ; G4-G1 ];

        % Permutacion que reordena de "por diferencia" a "por tetraedro":
        % [dV1 dV2 dV3] del tetraedro 1, luego los del tetraedro 2, etc.
        idx = reshape( 1:(3*nT) , [] ,3 );
        G = sparse( idx , idx.' , 1 , 3*nT , 3*nT ) * G;

        S = size(iMAT,3);
        R = 1:S;

        % Matriz por bloques que multiplica cada [dV1 dV2 dV3] por las filas
        % 1, 2 y 3 de iMAT: da gx (m filas), luego gy, luego gz.
        % Por eso reshape(G*V,[],3) da el gradiente m x 3.
        G = [ sparse( [1;1;1]*R , 1:3*S , vec(iMAT(1,:,:)) , S , 3*S ) ;...
              sparse( [1;1;1]*R , 1:3*S , vec(iMAT(2,:,:)) , S , 3*S ) ;...
              sparse( [1;1;1]*R , 1:3*S , vec(iMAT(3,:,:)) , S , 3*S ) ] * G;
      end

  end

end
% Funcion auxiliar: todo en una columna.
function x = vec(x), x = x(:); end

