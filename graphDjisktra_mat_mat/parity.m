function p = parity(P)
% (COMENTADO LINEA POR LINEA)
% Paridad de permutaciones: p(r) = true si la fila r de P es una permutacion
% impar (un numero impar de intercambios). Lo usa MeshTidy para saber si al
% ordenar los nodos de un elemento se invirtio su orientacion.

  % Numero de elementos por permutacion.
  n = size( P , 2);
  % Cada fila ordenada debe ser 1..n.
  F = sort(P,2);
  F = bsxfun( @eq , F , 1:n );
  % Si no, no es una permutacion.
  if ~all( F(:) )
    error('rows of P should be a permutation.');
  end

  % Por defecto, todas pares.
  p = false( size(P,1) ,1);
  switch n
    % Con 1 elemento siempre es par.
    case 1

    % Con 2: impar si estan al reves.
    case 2
      p( P(:,1) > P(:,2) ) = true;

    % Con 3: las 3 permutaciones impares (un solo intercambio).
    case 3
      p( ismember( P , [1,3,2;2,1,3;3,2,1] , 'rows' ) ) = true;

    % Con 4: las 12 permutaciones impares.
    case 4
      p( ismember( P , [1,2,4,3;1,3,2,4;1,4,3,2;2,1,3,4;2,3,4,1;2,4,1,3;3,1,4,2;3,2,1,4;3,4,2,1;4,1,2,3;4,2,3,1;4,3,1,2] , 'rows' ) ) = true;

    % Caso general: el determinante de la matriz de permutacion es -1 si es impar.
    otherwise
%       p = 0;
%       for i = 1:(size(P,2) - 1)
%         p = p + sum( bsxfun( @lt , P(:,i) , P(:, (i+1):end ) ),2);
%       end
%       p = ~~mod(p,2);
      M = speye( n , n );
      for r = 1:size(P,1)
        p(r) = det( M( P(r,:) ,:) ) < 0;
      end
  end
end
