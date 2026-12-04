function P = readPointsTxt( f )
% Lee un .txt con una fila "x y z" por punto. Ignora lineas vacias, encabezados y comentarios '#'.
  lines = regexp( fileread( f ) , '\r?\n' , 'split' );
  P = zeros( 0 , 3 );
  for i = 1:numel( lines )
    s = regexprep( lines{i} , '#.*' , '' );
    s = strrep( strrep( s , ',' , ' ' ) , ';' , ' ' );
    v = sscanf( s , '%f' ).';
    if numel( v ) == 3
      P(end+1,:) = v; %#ok<AGROW>
    elseif ~isempty( v )
      error('%s: se esperaban 3 columnas en la linea %d', f, i);
    end
  end
  if isempty( P ), error('%s no tiene puntos.', f); end
end