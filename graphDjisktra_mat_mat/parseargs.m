function [ varargout ] = parseargs( in , varargin )
% (COMENTADO LINEA POR LINEA)
% Busca opciones con nombre dentro de una lista de argumentos (cell) y las saca.
%   [in, pos, val1, val2...] = parseargs( in , 'Nombre' , 'Alias' , ... , '$DEFS$' , def1 , ... )
%     in   : la lista sin la opcion encontrada (ni sus valores)
%     pos  : posicion donde estaba (0 si no estaba)
%     valk : valores que siguen al nombre (o los defaults de '$DEFS$')
%   '$FORCE$' , {siEsta , siNoEsta} : en lugar de la posicion devuelve esos valores
%     (asi se leen banderas: [in, flag] = parseargs(in,'Opcion','$FORCE$',{true,false}))
% Las mayusculas del nombre definen una abreviatura: 'RemoveSingular' tambien
% acepta 'rs'. La comparacion no distingue mayusculas.

% Bloques de prueba: "if 0" nunca se ejecutan. Solo son ejemplos de uso.
if 0

end
if 0
  %     1  2      3  4  5  6      7 8    9       10   11    12 13
  in = {0,'first',1,'s',2,'third',3,3.1,'second',2.2,'yes','N',Inf};
  [var,pos,val] = parseargs(in,'First','$DEFS$',-1);
  [var,pos,val] = parseargs(in,'Second','sec','$DEFS$',-2);
  [var,pos,val1,val2] = parseargs(in,'third','$DEFS$',-3,-3.1);
  [var,pos] = parseargs(in,'Yes','$FORCE$',{1,2})
  [var,pos] = parseargs(in,'No','$FORCE$',{1,2})
  [var,pos] = parseargs(in,'No')
  [var,pos] = parseargs(in,'maybe')
  [var,pos] = parseargs(in,'maybe','$FORCE$',{1,2})
end
if 0
in = {'-sergio',3,'hola',1,'ho',4,'chau',3,'mig',1,'ernesto',2,'salvador',7,8,'sergio','n',100,'n:200','miguel',6, '-sergio', 79, 'carve', 'bool'};
k1 = rand(3);
%%
parseargs({},'a')       %mal, no debe dar error, corregido
i = parseargs(in,'david','$FORCE$',{1500;-1500})  %que no error, corregido

[out i] = parseargs({}, 'a', '$FORCE$', {'jose', 4}, '$DEFS$', pi)   %cambiar el mensaje
[out i v,b] = parseargs({}, 'a', '$FORCE$', {'jose', 4}, '$DEFS$', pi)  %cambiar el mensaje
parseargs(in,'sergio','$FORCE$',1500)             %no dar error, corregido
i = parseargs(in,'sergio','$FORCE$',uint8(15))   %warning
i = parseargs(in,'sergio','$FORCE$',{uint8(15),uint8(3)})   %warning
i = parseargs(in,'sergio','$FORCE$',{uint8(15)})   %warning
i = parseargs(in,'sergio','$FORCE$',{-1,uint8(15)})   %warning
i = parseargs(in,'-sergio','$FORCE$',{1,uint8(0)})   %warning
[out i v] = parseargs(in,'sergio','$FORCE$',{1,uint8(0)})   %warning


i = parseargs({'-sergio'},'SERGIO')
i = parseargs({'so'},'SergiO')



parseargs({})
i = parseargs({})
[out,i,v] = parseargs({})
[var i v] = parseargs({}, '$FORCE$', {'jose', 4}, '$DEFS$', pi)

 i = parseargs({},'a')
[out,i] = parseargs({}, 'a')
[out,i,v] = parseargs({}, 'a')
[out i v] = parseargs({}, 'a', '$FORCE$', {'jose', 4}, '$DEFS$', pi)
[out,i,v,b] = parseargs({}, 'a')
[out i v,b] = parseargs({}, 'a', '$FORCE$', {'jose', 4}, '$DEFS$', pi, k1)

i = parseargs(in,'hola')
[out,i] = parseargs(in,'hola')
[out,i] = parseargs(in,'hola','ho')       %% aca da mal, i deberia ser 3!!!
[out,i,v] = parseargs(in,'HOla','hol')  %% aca da mal, i deberia ser 3!!!
[out,i,v,b] = parseargs(in,'HOla','hol')  %% aca da mal, i deberia ser 3!!!

[out,i,v] = parseargs(in,'m','mi','migu','MIGuel')

[out,i,v1,v2] = parseargs(in,'SALvador')

[out,i,v1,v2] = parseargs(in,'m','mi','migu','MIGuel')  %%error... despues de miguel se esperan 2 valores

[out,i,v1] = parseargs(in,'matias')
[out,i,v1] = parseargs(in,'matias','$DEFS$',300)
[out,i,v1,v2] = parseargs(in,'matias','$DEFS$',300)   %%error, como se piden 2 salidas, deberia haber 2 $DEFS$
[out,i,v1,v2] = parseargs(in,'matias','$DEFS$',300,rand(8))





i = parseargs(in,'sergio','$FORCE$')
i = parseargs(in,'sergio','$FORCE$','carlitos')
i = parseargs(in,'david','$FORCE$','carlitos')
i = parseargs(in,'david','$FORCE$',1500)

[out,i,v] = parseargs(in,'david','$FORCE$',{1500,-1500},'$DEFS$',333)
[out,i,v] = parseargs(in,'MIGuel','$DEFS$',333,'$FORCE$',{'estaMIGUEL','NONONO_estaMIGUEL'},'$DEFS$',333)
[out,i,v] = parseargs(in,'MATias','$FORCE$',{'estaMATIAS','NONONO_estaMATIAS'},'$DEFS$',666)

[out,i,v] = parseargs(in,'n','$DEFS$',pi)   %devuelve 100, pero estaria perfecto si devuelve 200!!


end


  % Si existe una version compilada (parseargs_mex) la usa, porque es mas rapida.
  try
    [ varargout{1:nargout} ] = parseargs_mex( in , varargin{:} );
    return;
  end

  % La lista de entrada tiene que ser un cell.
  if ~iscell( in ), error( 'IN should be a cell'); end

  % Cuantos valores se piden despues del nombre (salidas menos in y pos).
  Nouts           = max( nargout - 2 , 0 );
  % Valores de '$FORCE$' (vacio = no se uso).
  POSITION_output = [];
  POSITION_set    = false;
  % Defaults de los valores (vacios si no se dan).
  DEFAULTS_output = cell(1,Nouts);

  % Donde empiezan las opciones especiales ('$DEFS$' o '$FORCE$'); antes estan los nombres.
  OPTSid = find( strcmp( varargin , '$DEFS$' ) | strcmp( varargin , '$FORCE$' ) ,1);
  if isempty( OPTSid ), OPTSid = numel( varargin ) + 1; end
  OPTS = varargin( OPTSid:end );

  % Lee las opciones especiales.
  o = 1;
  while o <= numel( OPTS )
    % '$FORCE$': lo que sigue son los valores a devolver en vez de la posicion.
    if strcmp( OPTS{o} , '$FORCE$' )
      POSITION_set = true;
      % Si no sigue nada (o sigue '$DEFS$'), se usa true.
      if numel( OPTS ) < o + 1 || ( numel( OPTS{o+1} ) == 1 && ischar( OPTS{o+1} ) && strcmp( OPTS{o+1} , '$DEFS$' ) )
          POSITION_output = true;
      else
          POSITION_output = OPTS{o+1};
      end

      o = o + 1 + 1;
      continue;
    end
    % '$DEFS$': siguen exactamente Nouts valores por defecto.
    if strcmp( OPTS{o} , '$DEFS$' )
      if numel( OPTS ) ~= o + Nouts
        error('specification of %d defaults is expected',Nouts);
      end
      DEFAULTS_output = OPTS(o+(1:Nouts));
      o = o + Nouts + 1;
      continue;
    end
    error('it is not expected to be here!!');
  end
  % Normaliza '$FORCE$' a un cell {siEsta , siNoEsta}.
  if POSITION_set
    if ~iscell( POSITION_output )
      POSITION_output = { POSITION_output };
    end
    % Si solo se dio un valor, el de "no esta" es false.
    if numel( POSITION_output ) == 1
      POSITION_output{2} = false;
    end
    if numel( POSITION_output ) > 2
      error('invalid $FORCE$ specification');
    end
  end


  % Lista de nombres aceptados: cada nombre en minusculas y su abreviatura
  % (solo las letras que no son minusculas, p. ej. 'RemoveSingular' -> 'rs').
  KEYS = cell( 1 , 2*(OPTSid-1) );
  lk = 0;
  for k = 1:( OPTSid-1 )
    K = varargin{k};
    if ~isstring(K)
      error('only strings are allowed as keys');
    end
    lk = lk + 1; KEYS{ lk } = lower( K );

    % Quita las minusculas para formar la abreviatura.
    K( K >= 'a' & K <= 'z' ) = [];
    if isempty( K ), continue; end
    lk = lk + 1; KEYS{ lk } = lower( K );
  end
  KEYS( (lk+1):end ) = [];


  % Recorre la lista de entrada buscando los nombres.
  toDELETE = [];
  POSITION = 0;
  i = 1;
  while i <= numel( in )
    % Solo los textos pueden ser nombres.
    if ~isstring( in{i} ), i = i+1; continue; end
    % Si no es uno de los nombres, sigue.
    if ~any( strcmpi(  in{i}  , KEYS ) ), i = i+1; continue; end

    % Despues del nombre tienen que venir Nouts valores.
    if numel( in ) < i+Nouts
      error('after key ''%s'', %d inputs are expected.',KEYS{1},Nouts);
    end

    % Marca el nombre y sus valores para borrarlos; si aparece varias veces
    % se queda la ultima.
    toDELETE = [ toDELETE , i:(i+Nouts) ];
    POSITION = i;
    i = i + Nouts + 1;
  end

  % No se encontro y se pidio una sola salida: devuelve 0 (o el "no esta" de $FORCE$).
  if POSITION == 0 && nargout < 2

    if POSITION_set
      varargout{1} = POSITION_output{2};
    else
      varargout{1} = 0;
    end

  % Se encontro y se pidio una sola salida: la posicion (o el "si esta").
  elseif POSITION ~= 0 && nargout < 2

    if POSITION_set
      varargout{1} = POSITION_output{1};
    else
      varargout{1} = POSITION;
    end

  % No se encontro y se piden varias salidas: in sin cambios, 0/"no esta" y los defaults.
  elseif POSITION == 0

    for i = 1:Nouts
      varargout{2+i} = DEFAULTS_output{ i }; %#ok<AGROW>
    end
    if POSITION_set
      varargout{2} = POSITION_output{2};
    else
      varargout{2} = 0;
    end
    varargout{1} = in;

  % Se encontro y se piden varias salidas: los valores que seguian al nombre,
  % la posicion/"si esta", y la lista sin la opcion.
  else

    for i = 1:Nouts
      varargout{2+i} = in{ POSITION + i }; %#ok<AGROW>
    end
    if POSITION_set
      varargout{2} = POSITION_output{1};
    else
      varargout{2} = POSITION;
    end
    in( toDELETE ) = [];
    varargout{1} = in;

  end

end
function s = isstring( x )
% true si x es un texto de una sola fila y no vacio. (Ojo: tapa la funcion
% isstring de MATLAB dentro de este archivo.)
  s = ischar( x ) && ~isempty( x ) && ndims( x ) <= 2 && size( x , 1 ) == 1;
end
