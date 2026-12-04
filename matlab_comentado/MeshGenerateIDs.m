function [M,IDSname] = MeshGenerateIDs( M , varargin )
% (COMENTADO LINEA POR LINEA)
% Agrega a la malla un campo con el numero original de cada nodo y/o elemento,
% para poder seguirlos despues de quitar o reordenar nodos (lo usa MeshTidy).
%   MeshGenerateIDs( M )            crea M.xyzID y M.triID
%   MeshGenerateIDs( M , 'xyz_' )   crea un campo TEMPORAL con nombre unico
%                                   (devuelto en IDSname)


%   temp = false;
  % Sin opciones: IDs de nodos y de elementos, permanentes.
  if nargin < 2

    onNODES = true;
    onCELLS  = true;
    temp = false;

  % Con opciones: se leen una por una.
  else

    onNODES = false;
    onCELLS  = false;
    for v = varargin(:).'
      % 'nodes', 'n', 'v', 'xyz' -> IDs de nodos permanentes.
      if any( strcmpi( v{1} , {'nodes','n','v','xyz'} ) )
        onNODES = true; temp = false;
      % 'faces', 'cells', 'f', 'tri' -> IDs de elementos permanentes.
      elseif any( strcmpi( v{1} , {'faces','cells','f','tri'} ) )
        onCELLS  = true; temp = false;
      % Con guion bajo al final -> temporales.
      elseif any( strcmpi( v{1} , {'nodes_','n_','v_','xyz_'} ) )
        onNODES = true; temp = true;
      elseif any( strcmpi( v{1} , {'faces_','cells_','f_','tri_'} ) )
        onCELLS  = true; temp = true;
      else
        error( 'unknown option ''%s''' , v{1} );
      end
    end

  end

  % --- IDs temporales ---
  if temp
    % Solo uno a la vez.
    if onNODES && onCELLS
      error('only one temporary can be generated at this time');
    end
    if onNODES
      % Nombre base del campo.
      IDSname = 'xyzIDS_';
      % Si ya existe, le agrega letras al azar hasta que sea unico.
      while isfield( M , IDSname );
        IDSname = [ IDSname , char( rand(1)*( 'z'-'a') +'a' ) ];
      end
      % Numero de cada nodo: 1, 2, ..., n.
      M.(IDSname) = ( 1:size(M.xyz,1) ).';
    end
    if onCELLS
      IDSname = 'triIDS_';
      while isfield( M , IDSname );
        IDSname = [ IDSname , char( rand(1)*( 'z'-'a') +'a' ) ];
      end
      % Numero de cada elemento.
      M.(IDSname) = ( 1:size(M.tri,1) ).';
    end

    return;
  end



  % --- IDs permanentes ---
  if onNODES
    M.xyzID = ( 1:size( M.xyz ,1) ).';
%   elseif isfield( M , 'xyzID' )
%     M = rmfield( M , 'xyzID' );
  end
  if onCELLS
    M.triID = ( 1:size( M.tri ,1) ).';
%   elseif isfield( M , 'triID' )
%     M = rmfield( M , 'triID' );
  end

end
