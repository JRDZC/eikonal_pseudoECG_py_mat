function v = vec( v , dim )
% (COMENTADO LINEA POR LINEA)
% Convierte cualquier arreglo en un vector columna (v(:)). Con dim, lo pone
% a lo largo de esa dimension.

  % Todos los elementos en una columna (orden por columnas de MATLAB).
  v= v(:);
  % Si se pidio una dimension...
  if nargin > 1
    % ...y no esta vacia...
    if ~isempty(dim)
      % ...reacomoda como 1 x 1 x ... x N (N en la posicion dim).
      v = reshape( v , [ ones(1,dim-1) , numel(v) , 1 ] );
    % dim = [] no esta implementado.
    else
      error('here, not implemented yet.!');
    end
  end

end
