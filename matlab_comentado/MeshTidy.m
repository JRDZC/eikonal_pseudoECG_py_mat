function [ M , pIDS ] = MeshTidy( M , varargin )
% (COMENTADO)
% Limpia una malla: quita nodos no finitos y no usados, puede fusionar nodos
% repetidos o cercanos (mergeRadius), quitar elementos colapsados/repetidos y
% ordenar nodos y elementos. Mantiene sincronizados todos los campos 'xyz...'
% (por nodo) y 'tri...' (por elemento).
%   MeshTidy( M , -1 ) (como en ForwardJimena): NO fusiona nodos; solo quita
%   los nodos que no usa ningun elemento y RENUMERA M.tri respecto al nuevo M.xyz.
%   [M , pIDS] = ...  pIDS(i) = numero original del nodo i que quedo.
% TODO
% - allow to keep the unused nodes
% - add a white list of no-merge nodes
% - split at non-manifold

% Ejemplo de uso: 'if 0' nunca se ejecuta (lineas hasta el 'end' de abajo).
if 0
%%

  rand('seed',0);
  M.xyz = rand(400,2);
  M.tri = delaunayn( M.xyz(10:200,:) )+10-1;
  M.xyz([17 18],:) = [1;1]*mean( M.xyz([17 18],:) , 1 );
  M.xyzZ = rand(size(M.xyz,1),3);
  
  subplot(121); plotMESH( M ); hplot3d( M.xyz , 'okr' )
  
  [MT,pid] = MeshTidy( M , 0.1 ,false,[1 1 1],'rem' ,'sf','sn')
  subplot(122); plotMESH( MT ); hplot3d( MT.xyz , 'okr' )


%%
end

  % Agrega un campo temporal con el numero original de cada nodo (IDSname = 'xyzIDS_...').
  [M,IDSname] = MeshGenerateIDs( M , 'xyz_' );

  % --- Opciones por defecto ---
  % Radio para fusionar nodos: NaN o <0 = no fusionar; 0 = identicos; >0 = a menos de esa distancia.
  mergeRadius       = NaN;
  % Conservar nodos que no usa ningun elemento (false = quitarlos).
  keepUNUSED        = false;
  % Fusionar con uniquetol (si no, con mergePoints, abajo).
  useUNIQUETOL      = false;
  % Peso de cada columna al comparar nodos.
  metric            = 1;
  % Quitar elementos con algun nodo repetido.
  removeSingular    = false;
  % Quitar elementos con todos sus nodos iguales.
  removeCollapsed   = false;
  % Quitar elementos repetidos (mismos nodos y misma orientacion).
  removeRepeated    = false;
  % Quitar elementos coincidentes (mismos nodos, cualquier orientacion).
  removeCoincident  = false;
  % Eliminar pares de caras iguales con orientacion opuesta.
  combineFaces      = false;
  % Reorganizar la textura (solo mallas con textura).
  organizeTexture   = false;

  % Ordenar los nodos por coordenadas.
  sortNodes         = false;
  % Ordenar los elementos.
  sortFaces         = false;
  % Activar todas las limpiezas (vacio = se decide abajo).
  remALL            = [];
  
  
  % Argumentos posicionales (los que no son texto): 1 mergeRadius, 2 remALL, 3 metric.
  for v = 1:find( ~cellfun( @ischar , varargin ) ,1,'last' )
    switch v
      case 1, mergeRadius = varargin{v};
      case 2, remALL      = varargin{v};
      case 3, metric      = varargin{v};
      otherwise, error('check varargin!!');
    end
  end
  % Quita de varargin los argumentos posicionales ya leidos.
  varargin(1:v) = [];
  % Si remALL no se dio: se activa solo cuando mergeRadius == 0.
  if isempty( remALL )
    if mergeRadius == 0
      remALL = true;
    else
      remALL = false; 
    end
  end
  
  % Opciones por nombre con parseargs. Cada 'try' evita un error si la opcion no aplica.
  % '$FORCE$',{true,valor}: si aparece el nombre -> true; si no -> el valor actual.
  try, [varargin,~,mergeRadius    ] = parseargs(varargin, 'mergeRadius','radius' ,'$DEFS$',mergeRadius ); end
  try, [varargin,useUNIQUETOL     ] = parseargs(varargin, 'useUNIQUETOL'         ,'$FORCE$',{true,useUNIQUETOL     } ); end
  try, [varargin,~,metric         ] = parseargs(varargin, 'Metric'               ,'$DEFS$',metric      ); end
  
  try, [varargin,removeSingular   ] = parseargs(varargin, 'RemoveSingular'       ,'$FORCE$',{true,removeSingular   } ); end
  try, [varargin,removeCollapsed  ] = parseargs(varargin, 'RemoveCollapsed'      ,'$FORCE$',{true,removeCollapsed  } ); end
  try, [varargin,removeRepeated   ] = parseargs(varargin, 'RemoveRepeated'       ,'$FORCE$',{true,removeRepeated   } ); end
  try, [varargin,removeCoincident ] = parseargs(varargin, 'RemovecoiNcident'     ,'$FORCE$',{true,removeCoincident } ); end
  try, [varargin,combineFaces     ] = parseargs(varargin, 'CombineFaces'         ,'$FORCE$',{true,combineFaces     } ); end
  
  try, [varargin,remALL         ] = parseargs(varargin, 'REMoveall'            ,'$FORCE$',{true,remALL  } ); end
  % remALL activa las cuatro limpiezas.
  if remALL
    removeSingular    = true;
    removeCollapsed   = true;
    removeRepeated    = true;
    removeCoincident  = true;
  end

  % Banderas de ordenamiento y de textura.
  try, [varargin,sortNodes ] = parseargs(varargin, 'SortNodes'       ,'$FORCE$',{true,sortNodes } ); end
  try, [varargin,sortFaces ] = parseargs(varargin, 'SortFaces'       ,'$FORCE$',{true,sortFaces } ); end

  try, [varargin,organizeTexture  ] = parseargs(varargin, 'organizeTEXture'      ,'$FORCE$',{true,organizeTexture  } ); end
  

  % Clase original de M.tri (int32, double...) para restaurarla al final.
  classTRI = class( M.tri );
  %classXYZ = class( M.xyz );
  
  % Campos por nodo (empiezan con 'xyz') y por elemento (empiezan con 'tri').
  Fs = fieldnames( M );
  Fxyz = Fs( strncmp( Fs , 'xyz' , 3 ) ); Fxyz = Fxyz(:).';
  Ftri = Fs( strncmp( Fs , 'tri' , 3 ) ); Ftri = Ftri(:).';
  % Si celltype es un vector (uno por elemento) se trata como campo por elemento.
  if isfield( M , 'celltype' ) && ~isscalar( M.celltype )
    Ftri{1,end+1} = 'celltype';
  end

  %remove NaNs and Infs
  % Nodos con coordenadas finitas; keepXYZ quita los demas (y los elementos que los usan).
  w = all( isfinite( M.xyz ) ,2);
  keepXYZ( w );

  %remove unused nodes
  % Quita los nodos que no usa ningun elemento y renumera M.tri.
  % Esto es lo unico que hace MeshTidy(M,-1) en una malla sin NaN.
  if ~keepUNUSED
    keepXYZ( loss( M.tri ) );
  end
  
  % Solo si se van a fusionar nodos (mergeRadius >= 0): arma X = coordenadas y
  % demas campos por nodo, ponderados por metric, para decidir que nodos son 'iguales'.
  % Con -1 o NaN se salta todo hasta la parte de removeCollapsed.
  if mergeRadius >= 0
    X = double( M.xyz );
    % Agrega como columnas los demas campos numericos por nodo (sin xyz ni el ID temporal).
    for f = Fxyz, f = f{1};
      if strcmp( f , 'xyz'   ), continue; end
      if strcmp( f , IDSname ), continue; end
      if ~isnumeric( M.(f) ), continue; end
      thisX = double( M.(f) );
      thisX = thisX(:,:);
      %w = all( bsxfun( @eq , thisX , thisX(1,:) ) ,1);
      %thisX(:, w ) = [];
      X = [ X , thisX ];
    end
    % Ajusta metric al numero de columnas (repitiendo el ultimo valor).
    metric( end+1:size(X,2) ) = metric(end);
    metric = metric( 1:size(X,2) );
    metric = metric(:).';
    metric( ~isfinite( metric ) ) = 0;
    % Quita columnas con peso 0 (o no finito).
    w = metric == 0;
    X(:,w) = []; metric( w ) = [];
    if isempty( X )
      error('Singular metric!!');
    end
    % Pondera cada columna por la raiz de su peso.
    metric = sqrt( metric );
    if any( metric ~= 1 )
      X = bsxfun( @times , X , metric );
    end
    % Quita columnas constantes y columnas con valores no finitos.
    w = all( bsxfun( @eq , X , X(1,:) ) ,1);
    X(:, w ) = [];

    w = any( ~isfinite( X ) ,1);
    X(:, w ) = [];

    % Si no queda nada: una columna de ceros (todos los nodos se consideran iguales).
    if isempty( X )
      X = zeros( size( M.xyz ,1) ,1);
    end
  end
  
  % mergeRadius == 0: fusiona nodos identicos.
  if mergeRadius == 0
    % a: primer nodo de cada grupo de filas iguales; b: grupo de cada nodo.
    [~,a,b] = unique( X , 'rows' );
    % Reordena para que los grupos sigan el orden original de los nodos.
    [a,ord] = sort( a );
    iord = zeros( numel(ord) ,1); iord( ord ) = 1:numel(ord);
    b = iord( b );

    %[~,aa,bb] = unique( X , 'rows' , 'stable' );
    %maxnorm(a,aa),maxnorm(b,bb)
    
    % map(i) = nodo representante del nodo i.
    map = a( b );

    % Renumera tri respetando los 0 ('sin nodo') y quita los nodos sobrantes.
    z = ~M.tri; M.tri(z) = 1; M.tri = map( M.tri ); M.tri(z) = 0;
    if ~keepUNUSED
      keepXYZ( loss( M.tri ) );
    end
  % mergeRadius > 0: fusiona nodos a menos de esa distancia.
  elseif mergeRadius > 0
    % Con uniquetol (tolerancia relativa)...
    if useUNIQUETOL
      [~,a,b] = uniquetol( X , mergeRadius , 'byrows',true);
      [a,ord] = sort( a );
      iord = zeros( numel(ord) ,1); iord( ord ) = 1:numel(ord);
      b = iord( b );
      map = a( b );
    % ...o con mergePoints (abajo).
    else
      map = mergePoints( X , mergeRadius );
    end
    
    % Renumera tri y quita los nodos sobrantes.
    z = ~M.tri; M.tri(z) = 1; M.tri = map( M.tri ); M.tri(z) = 0;
    if ~keepUNUSED
      keepXYZ( loss( M.tri ) );
    end
  end

  % Quita elementos colapsados (todos sus nodos iguales al primero).
  if removeCollapsed && size( M.tri ,2) > 1
    w = any( ~bsxfun( @eq , M.tri , M.tri(:,1) ) ,2);
    keepTRI( w );
    if ~keepUNUSED
      keepXYZ( loss( M.tri ) );
    end
  end
  
  % Quita elementos singulares: algun par de nodos iguales (sin contar ceros).
  if removeSingular
    for i = 1:size( M.tri ,2)-1
      for j = i+1:size( M.tri ,2)
        w = ( M.tri( : ,i) ~= M.tri( : ,j) )  |  ( ~M.tri( : ,i)  &  ~M.tri( : ,j) );
        if ~all(w)
          keepTRI( w );
        end
      end
    end
    if ~keepUNUSED
      keepXYZ( loss( M.tri ) );
    end
  end
  
  % Quita elementos coincidentes: ordena los nodos de cada fila y se queda con la primera aparicion.
  if removeCoincident
    F = sort( M.tri , 2 );
    [~,w] = unique( F , 'rows' , 'first' );
    keepTRI( loss( w ) );
  end
  
  % Quita elementos repetidos con la misma orientacion: ordena los nodos y, si la
  % permutacion fue impar (parity), intercambia los dos ultimos para distinguir orientaciones.
  if removeRepeated   &&  ~removeCoincident
    [F,b] = sort( M.tri , 2 );
    pp = parity(b);
    F( pp , [end-1,end] ) = F( pp , [end,end-1] );

    [~,w] = unique( F , 'rows' , 'first' );
    keepTRI( loss( w ) );
  end
  
  % Ordena los nodos (por z, luego y, luego x), renumera tri y reordena los campos 'xyz...'.
  if sortNodes
    [~,b] = sortrows( M.xyz , size(M.xyz,2):-1:1 );
    M.tri = MAP( b , M.tri );
    for f = Fxyz, f = f{1};
      M.(f) = M.(f)( b ,:,:,:,:,:,:,:,:,:);
    end
  end
  
  % Ordena los elementos: los ceros se mandan al final de cada fila, se ordenan los
  % nodos conservando la orientacion (parity) y luego se ordenan las filas.
  if sortFaces
    z = ~M.tri; M.tri(z) = Inf;
    [M.tri,b] = sort( M.tri , 2 );
    M.tri(z) = 0;
    
    pp = parity(b);
    M.tri( pp , [end-1,end] ) = M.tri( pp , [end,end-1] );

    [~,b] = sortrows( M.tri );
    for f = Ftri, f = f{1};
      M.(f) = M.(f)( b ,:,:,:,:,:,:,:,:,:);
    end
  end


  % Elimina pares de caras iguales con orientaciones opuestas (se cancelan entre si).
  if combineFaces
    %remove the ones with a corresponding with the opposite parity
    [F,p] = sort( M.tri , 2 );
    p = parity(p);
    [~,~,c] = unique( F ,'rows' ,'stable');
    w = p(c); p(w) = 1-p(w);
    
    F = [ F , (p - 0.5)*2 , ( 1:size(M.tri,1) ).' ];
    %[~,w] = sort( F(:,end-1) );       F = F(w,:);
    
    w = F(:,end-1) == -1;
    F = [ F(w,:) ; flip( F(~w,:) ,1) ];
    %F = [ flip( F(w,:) ,1) ; F(~w,:) ];
    
    [~,w] = sortrows( F(:,1:end-2) ); F = F(w,:);
    
    while 1
      w = all( F( 1:end-1 ,1:end-2) == F( 2:end ,1:end-2) ,2) &...
               F( 1:end-1 ,end-1) == -F( 2:end ,end-1);
             
      w = find(w);
      if isempty(w), break; end
      F( [ w ; w+1 ] ,:) = [];
    end
    
    keepTRI( loss( F(:,end) ) );

    if ~keepUNUSED
      keepXYZ( loss( M.tri ) );
    end
  end


  % Quita columnas finales de tri que son todo ceros.
  while ~isempty( M.tri ) && all( ~M.tri(:,end) ,1)
    M.tri(:,end) = [];
  end
  % Pone primero los elementos con mas nodos (menos ceros) y reordena los campos 'tri...'.
  [~,b] = sort( sum( ~M.tri ,2) , 'descend' );
  for f = Ftri, f = f{1};
    M.(f) = M.(f)( b ,:,:,:,:,:,:,:,:,:);
  end
  % Si todos los celltype son iguales, lo deja como un escalar.
  if isfield( M , 'celltype' ) && all( M.celltype == M.celltype(1) )
    M.celltype = M.celltype(1);
  end
  
  
  % Restaura la clase original de tri.
  try, M.tri = feval( classTRI , M.tri ); end
  %try, M.xyz = feval( classXYZ , M.xyz ); end

  
  % Si se pidio, devuelve el numero original de cada nodo que quedo.
  if nargout > 1
    pIDS = M.(IDSname);
  end
  % Borra el campo temporal de IDs.
  M = rmfield( M , IDSname );
  

  % Solo para mallas con textura (organizeTexture): recorta la imagen de textura y
  % ajusta las coordenadas UV. El bloque 'if 0' de adentro es codigo de prueba que nunca
  % corre. Nada de esto se usa en ForwardJimena.
  if organizeTexture && isfield( M ,'texture' ) && isfield( M ,'xyzUV' )
%     if any( M.xyzUV(:,1) < 0 ), warning('U-Texture coords are out of range (-).'); end
%     if any( M.xyzUV(:,1) > 1 ), warning('U-Texture coords are out of range (+).'); end
%     if any( M.xyzUV(:,2) < 0 ), warning('V-Texture coords are out of range (-).'); end
%     if any( M.xyzUV(:,2) > 1 ), warning('V-Texture coords are out of range (+).'); end

if 0
uv2ji = @(uv,T) [ uv(:,1) * size(T,2) + 0.5     , ( 1-uv(:,2) ) * size(T,1) + 0.5 ];
ji2uv = @(ji,T) [ ( ji(:,1) - 0.5 ) / size(T,2) , 1 - ( ji(:,2) - 0.5 )/size(T,1) ];

MS = meshSeparate( MeshTidy(M,0,true) );
for m = 1:numel( MS )
  MS{m} = MeshTidy( MS{m} ,'tex');
  MS{m}.xyzJI = uv2ji( MS{m}.xyzUV , MS{m}.texture );
end
szs = cell2mat( fun( @(M)size(M.texture,[2,1]) , MS ) );

[fn,CLEAN] = sandfile('texture_****.sizes');
printf( -fn , '%d %d\n' , szs.' );
%!pip install rectangle-packer
[~,xys] = system( sprintf( 'python -c "exec(\\"import sys, rpack\\nwith open(sys.argv[1], ''r'') as file: contenido = file.read()\\nsz = []\\nfor linea in contenido.splitlines():\\n\\tpartes = linea.split()\\n\\tsz.append( ( int( partes[0] ) , int( partes[1]) ) )\\nfor xy in rpack.pack(sz): print(f''{xy[0]} {xy[1]}'')\\")" "%s"' ,fn) );
xys = reshape( sscanf( xys ,'%d') ,2,[]).';

T = zeros( [ fliplr( max( xys + szs ,[],1) )  , 3 ] ,'uint8' );
for m = 1:numel( MS )
  T( xys(m,2) + ( 1:szs(m,2) ) , xys(m,1) + ( 1:szs(m,1) ) ,:) = MS{m}.texture;
  MS{m}.xyzJI = MS{m}.xyzJI + xys(m,:);
end
Ma = MeshAppend( MS );
Ma.texture = T;
Ma.xyzUV = ji2uv( Ma.xyzJI , Ma.texture );
Ma = MeshAddTexture( Ma );
plotMESH( Ma ,'ne','rgb','RGB');

%%
end

    uv2ji = @(uv,T) [ uv(:,1) * size(T,2) + 0.5     , ( 1-uv(:,2) ) * size(T,1) + 0.5 ];
    ji2uv = @(ji,T) [ ( ji(:,1) - 0.5 ) / size(T,2) , 1 - ( ji(:,2) - 0.5 )/size(T,1) ];
    %ji2uv( uv2ji( M.xyzUV , M.texture ) , M.texture ) - M.xyzUV
    
    ji = uv2ji( M.xyzUV , M.texture );
    v = min( ji(:,2) );       while v < 0.5, v = v + size(M.texture,1); ji(:,2) = ji(:,2) + size(M.texture,1); M.texture = cat(1,M.texture,M.texture); end
    v = max( ji(:,2) ) - 0.5; while v > size( M.texture ,1), M.texture = cat(1,M.texture,M.texture); end
    v = min( ji(:,1) );       while v < 0.5, v = v + size(M.texture,2); ji(:,1) = ji(:,1) + size(M.texture,2); M.texture = cat(2,M.texture,M.texture); end
    v = max( ji(:,1) ) - 0.5; while v > size( M.texture ,2), M.texture = cat(2,M.texture,M.texture); end


    v = floor( min( ji(:,2) ) - 0.5 ); M.texture(   1:v   ,:,:,:,:) = []; ji(:,2) = ji(:,2) - v;
    v = ceil(  max( ji(:,2) ) + 0.5 ); M.texture(   v:end ,:,:,:,:) = [];

    v = floor( min( ji(:,1) ) - 0.5 ); M.texture(:, 1:v   ,:,:,:,:) = []; ji(:,1) = ji(:,1) - v;
    v = ceil(  max( ji(:,1) ) + 0.5 ); M.texture(:, v:end ,:,:,:,:) = [];
    
    M.xyzUV = ji2uv( ji , M.texture );

%     % second pass, remove unused columns
%     ji = uv2ji( M.xyzUV , M.texture );
%     j = ji(:,1); j = round( j( M.tri ) ); j = [ min( j ,[],2) , max( j ,[],2) ];
%     J = false( 1 , size( M.texture ,2) );
%     for r = 1:size( j ,1), J( j(r,1):j(r,2) ) = true; end
%     while 1
%       j = find( ~J ,1); if isempty( j ), break; end
%       J( j ) = [];
%       M.texture( : , j , :) = [];
%       w = ji(:,1) > j-1;
%       ji( w ,1) = ji( w ,1) - 1;
%     end
%     M.xyzUV = ji2uv( ji , M.texture );
% 
%     % third pass, remove unused rows
%     ji = uv2ji( M.xyzUV , M.texture );
%     j = ji(:,2); j = round( j( M.tri ) ); j = [ min( j ,[],2) , max( j ,[],2) ];
%     J = false( 1 , size( M.texture ,1) );
%     for r = 1:size( j ,1), J( j(r,1):j(r,2) ) = true; end
%     while 1
%       j = find( ~J ,1,'last'); if isempty( j ), break; end
%       J( j ) = [];
%       M.texture( j , : , :) = [];
%       w = ji(:,2) > j-1;
%       ji( w ,2) = ji( w ,2) - 1;
%     end
%     M.xyzUV = ji2uv( ji , M.texture );
  end
  
  
  
  % keepXYZ(nid): se queda con los nodos nid (mascara o indices) en todos los campos
  % 'xyz...', quita los elementos que usaban nodos borrados y renumera tri.
  function keepXYZ( nid )
    %if islogical( nid )  &&  numel( nid ) == size( M.xyz ,1)  &&  all( nid )
    % Si se conservan todos, no hace nada.
    if numel( nid ) == size( M.xyz ,1)  &&  all( nid )
      return;
    end
%     if isnumeric( nid )
%       error('here??');
%       nid = sort( nid(:) );
%       if isequal( nid.' , 1:size( M.xyz ,1) )
%         return;
%       end
%     end
    % Recorta cada campo por nodo.
    for f = Fxyz, f = f{1};
      M.(f) = M.(f)( nid ,:,:,:,:,:,:,:,:,:);
    end
    % Mascara -> indices.
    if islogical( nid ), nid = find( nid ); end

    % Elementos cuyos nodos siguen existiendo (o son 0); los demas se quitan.
    fid = all( ismember( M.tri , nid ) | ~M.tri , 2 );
    if ~all(fid), keepTRI( fid ); end
    
    % Renumera tri con la tabla nodo viejo -> nodo nuevo.
    M.tri = MAP( nid , M.tri );
  end

  % keepTRI(fid): se queda con los elementos fid en todos los campos 'tri...'.
  function keepTRI( fid )
    %if islogical( fid )  &&  numel( fid ) == size( M.tri ,1)  &&  all( fid ) 
    % Si se conservan todos, no hace nada.
    if numel( fid ) == size( M.tri ,1)  &&  all( fid ) 
      return;
    end
%     if isnumeric( fid )
%       error('here??');
%       fid = sort( fid(:) );
%       if isequal( fid.' , 1:size( M.tri ,1) )
%         return;
%       end
%     end
    % Recorta cada campo por elemento.
    for f = Ftri, f = f{1};
      M.(f) = M.(f)( fid ,:,:,:,:,:,:,:,:,:);
    end
%     if isfield( M , 'celltype' ) && ~isscalar( M.celltype )
%       M.celltype = M.celltype( fid ,1);
%     end
  end
  % MAP(id,T): tabla nodo viejo -> nuevo (m(id) = 1..numel(id)); con T, la aplica a T
  % respetando los ceros.
  function m = MAP( id , T )
    m = zeros( size(M.xyz,1) , 1 ); m( id ) = 1:numel( id );
    if nargin > 1
      z = ~T;
      T(z) = 1;
      m = reshape( m( T ) , size(T) );
      m(z) = 0;
    end
  end
  
end


% ===== Version antigua de MeshTidy: NO se llama desde ningun lado. =====
% Se dejo como referencia: quita NaN, nodos no usados, fusiona nodos cercanos con
% una matriz de distancias completa (muy costosa) y quita elementos colapsados.
function [M,pID] = MeshTidy_old( M , th , REMOVE_COLLAPSED , METRIC )

  %first remove nans
  w = find( any( isnan( M.xyz ) ,2 ) );
  M.xyz( w ,:) = -1e+308;
  w = any( ismember( M.tri , w ) ,2);
  M.tri( w ,:) = [];
  if isfield( M , 'celltype' ) && ~isscalar( M.celltype )
    M.celltype( w ,:) = [];
  end
  
  dots = repmat( {':'} , [1,20]);

  if nargin < 2 || isempty( th )
    EL = [];
    for i = 1:size(M.tri,2)
      for j = i+1:size(M.tri,2)
        EL = [ EL ; M.tri(:,[i,j]) ];
      end
    end
    EL = sort( EL , 2 );
    EL = unique( EL ,'rows' );
    EL = M.xyz( EL(:,1) , : ) - M.xyz( EL(:,2) , : );
    EL = sum( EL.^2 , 2 );
    
    EL( ~EL ) = [];
    th = sqrt( min( EL ) )/2;
  end
  if nargin < 3 || isempty( REMOVE_COLLAPSED ), REMOVE_COLLAPSED = true;  end
  if nargin < 4 || isempty( METRIC ),           METRIC = 1;               end
  METRIC = sqrt(METRIC(:).');
  
  
  Fs = fieldnames( M );
  Fxyz = Fs( strncmp( Fs , 'xyz' , 3 ) ); Fxyz = Fxyz(:).';
  Ftri = Fs( strncmp( Fs , 'tri' , 3 ) ); Ftri = Ftri(:).';
  if isfield( M , 'celltype' ) && ~isscalar( M.celltype )
    Ftri{end+1} = 'celltype';
  end
  
  
  
  usedNODES = unique( M.tri(:) , 'sorted' );
  newIDX = zeros( max( usedNODES ) , 1 );
  newIDX( usedNODES ) = 1:numel(usedNODES);
  
  M.tri = reshape( newIDX( M.tri ) , size( M.tri ) );
  for f = Fxyz
    M.(f{1}) = M.(f{1})(usedNODES,dots{:});
  end

  
  
  if th < 0
    %remove the collapsed faces
    if REMOVE_COLLAPSED
      properFaces = all( diff( sort( M.tri , 2 ) , 1 , 2 ) , 2 );
      for f = Ftri
        M.(f{1}) = M.(f{1})( properFaces ,dots{:});
      end
    end    
    return;
  end

  X = [];
  for f = Fxyz
    X = [ X , M.(f{1}) ];
  end
  X = bsxfun(@times, X , METRIC(1:min(end,size(X,2))) );
  X( : , all( isnan( X ) , 1 ) ) = [];

  [~,usedNODES,newIDX] = unique( M.xyz , 'rows' , 'stable' );
  if numel( usedNODES ) ~= size( M.xyz , 1 )
    usedNODES = sort( usedNODES );
    M.tri = newIDX( M.tri );
    for f = Fxyz
      M.(f{1}) = M.(f{1})(usedNODES,dots{:});
    end
    if th > 0, X = X( usedNODES ,:); end
  end  
  
  if th == 0
    %remove the collapsed faces
    if REMOVE_COLLAPSED
      properFaces = all( diff( sort( M.tri , 2 ) , 1 , 2 ) , 2 );
      for f = Ftri
        M.(f{1}) = M.(f{1})( properFaces ,dots{:});
      end
    end    
    return;
  end
  
  
  
  %inter-nodes distance
  D = ipd( X , [] );
  D( D > th ) = Inf;

  %new indexes... on each "cluster" used the node with lower index
  newIDX = double( isfinite( D ) );
  newIDX( ~~newIDX ) = 1:sum( newIDX(:) );
  newIDX(  ~newIDX ) = Inf;
  [~,newIDX] = min( newIDX , [] , 2 );
  
  %remap faces
  M.tri = newIDX( M.tri );
  
  %remove the fullCollapsed faces
  if true
    notCollapsedFaces = ~~var( M.tri , [] , 2 );
    for f = Ftri
      M.(f{1}) = M.(f{1})( notCollapsedFaces ,dots{:});
    end
  end
  
  %remove the collapsed faces
  if REMOVE_COLLAPSED
    properFaces = all( diff( sort( M.tri , 2 ) , 1 , 2 ) , 2 );
    for f = Ftri
      M.(f{1}) = M.(f{1})( properFaces ,dots{:});
    end
  end
  
  usedNODES = unique( M.tri , 'sorted' );
  %average the coordinate and attributes of the "clusters"
  for n = usedNODES(:).'
    w = ~isinf( D(n,:) );
    for f = Fxyz
      M.(f{1})(n,dots{:}) = mean( M.(f{1})(w,dots{:}) , 1 );
    end
  end
  
  %remove unused nodes
  for f = Fxyz
    M.(f{1}) = M.(f{1})(usedNODES,dots{:});
  end
  
  %remap the faces after unused nodes were removed.
  newIDX( usedNODES ) = 1:numel( usedNODES );
  M.tri = newIDX( M.tri );
  
  if nargout > 1
    nX = [];
    for f = Fxyz
      nX = [ nX , M.(f{1}) ];
    end
    nX = bsxfun(@times, nX , METRIC(1:min(end,size(X,2))) );
    nX( : , all( isnan( nX ) , 1 ) ) = [];
    
    %D = bsxfun( @minus , permute( nX , [1 3 2] ) , permute( X , [3 1 2] ) );
    %D = D.^2;
    %D = sum( D , 3 );
    D = ipd( nX , X );

    [~,pID] = min( D , [] , 2 );
  end
  
  
  
if 0
%% find singular non-manifoldness
ED = meshEdges( M.tri );
A = sparse( ED(:,1) , ED(:,2) , true , size( M.xyz,1) , size( M.xyz,1) );
A = A+A.';
arrayfun( @(i)numel( SortChain( find( A(:,i) ) , ED ) ) , 1:size(A,2) ) .* full(~~sum( A ,1))
  
end
  
  
  
  
  
end

% mergePoints: agrupa puntos a menos de 'radius'. En cada vuelta toma el punto con mas
% vecinos dentro del radio, asigna ese grupo a ese punto y lo quita.
% IDS(i) = representante del punto i.
function IDS = mergePoints( X , radius )
  % Al principio cada punto se representa a si mismo.
  IDS       = ( 1:size( X ,1) ).';
  c         = size( X , 2);
  % Guarda el indice original como ultima columna de X.
  X(:,c+1)  = IDS;

  it = 0;
  % Mientras queden puntos por agrupar:
  while size( X ,1) > 1
    % Cada 20 vueltas descarta los puntos sin ningun vecino en el radio (knnsearch, K=2).
    if ~rem(it,20) && size( X ,1) > 10
      Y = X(:,1:c);
      try,    KD = KDTreeSearcher( Y ,'distance','Euclidean');
      catch,  KD = Y;
      end
      [~,d] = knnsearch( KD , Y ,'K',2);
      X( d(:,2) > radius ,:) = [];
    end
    if isempty( X ), return; end
    it = it + 1;

    % Vecinos de cada punto dentro del radio (k-d tree si existe).
    Y = X(:,1:c);
    try,    KD = KDTreeSearcher( Y ,'distance','Euclidean');
    catch,  KD = Y;
    end
    id = rangesearch( KD , Y , radius );

    % Punto con mas vecinos; si ninguno tiene vecinos, termina.
    n  = cellfun( 'prodofsize' , id ); [~,m] = max( n );
    if n(m) == 1, break; end

    
    % Asigna el grupo a su representante y lo quita de X.
    id = id{m};
    IDS( X( id ,c+1) ) = X( m ,c+1);
    X( id ,:) = [];
  end
end
% loss(id): mascara logica con true en las posiciones id (ignora ceros).
function w = loss( id )
  id( ~id ) = [];
  w = false( max(id(:)) , 1 );
  w(id) = true;
end
