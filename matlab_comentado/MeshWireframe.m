function M = MeshWireframe( M )
% (COMENTADO LINEA POR LINEA)
% Convierte una malla (tetraedros o triangulos) en una malla de lineas con
% sus aristas unicas. Conserva xyz y los campos por nodo ('xyz...').

  % Reemplaza los elementos por las aristas unicas (k x 2, ordenadas a < b).
  M.tri = meshEdges( M.tri );
  % Tipo de celda VTK 3 = linea.
  M.celltype = 3;

  % Recorre todos los campos de M...
  for f = fieldnames( M ).'
    % ...se salta 'tri' (las nuevas aristas)...
    if strcmp( f{1} , 'tri' ), continue; end
    % ...y los que no empiezan con 'tri'...
    if ~strncmp( f{1} , 'tri' , 3 ), continue; end
    % ...y borra los campos por elemento ('triCENTER', 'triVOL', ...), que
    % ya no corresponden a las aristas.
    M = rmfield( M , f{1} );
  end

end
