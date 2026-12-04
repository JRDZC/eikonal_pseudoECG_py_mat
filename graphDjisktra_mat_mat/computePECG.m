function [ pECG , I , II , III , aVR , aVL , aVF , V1 , V2 , V3 , V4 , V5 , V6 ] = computePECG( H , E )
% (COMENTADO LINEA POR LINEA)
% Pseudo-ECG de 12 derivaciones.
%   H.triG      : gradiente del voltaje por tetraedro (m x 3, o m x 3 x nt para nt instantes)
%   H.triCENTER : centros de los tetraedros (m x 3)
%   H.triVOL    : volumenes (m x 1)
%   E           : electrodos (10 x 3) en orden LA RA LL RL V1..V6

  % Potencial en cada electrodo: una fila por instante, una columna por electrodo.
  % NaN por defecto (la columna 4, RL, se queda en NaN).
  BSP = NaN( size( H.triG , 3 ) , size( E , 1 ) );
  % Para cada electrodo...
  for e = 1:size( E , 1 )
    % ...menos el 4 (RL, pierna derecha = tierra), que no se usa.
    if e == 4, continue; end
    % Vector desde el electrodo a cada centro de tetraedro (m x 3).
    r  = bsxfun( @plus , H.triCENTER , -E(e,:) );
    % Distancia al cuadrado |r|^2 (m x 1).
    r2 = sum( r.^2 ,2);

%     d1_r = bsxfun( @rdivide , r , realpow( r2 , 3/2) );
    % r / |r|^3 : el gradiente de 1/|r| (con signo cambiado), el "peso" de cada
    % dipolo en el electrodo.
    d1_r = bsxfun( @times , r , sqrt( r2.^( -3 ) ) );

%     for t = 1:size( H.triG , 3 )
%       BSP(t,e) = sum( bsxfun( @times , H.triVOL , dot( d1_r , H.triG(:,:,t) , 2 ) ) );
%     end

    % Por dentro hacia afuera:
    %   d1_r .* H.triG            producto componente a componente (m x 3 x nt)
    %   sum(..., 2)               producto punto por tetraedro (m x 1 x nt)
    %   .* H.triVOL               ponderado por el volumen
    %   sum(..., 1)               suma sobre todos los tetraedros (1 x 1 x nt)
    %   vec(...)                  columna de nt valores = potencial del electrodo e
    BSP(:,e) = vec( sum( bsxfun( @times , sum( bsxfun( @times , d1_r , H.triG ) , 2 ) , H.triVOL ) , 1 ) );

  end



  % Derivaciones bipolares de Einthoven.
  I   = BSP(:,1) - BSP(:,2);     % LA - RA
  II  = BSP(:,3) - BSP(:,2);     % LL - RA
  III = BSP(:,3) - BSP(:,1);     % LL - LA


  % Resta a todos los electrodos la terminal central de Wilson (promedio de LA, RA, LL).
  BSP = bsxfun( @plus , BSP , -mean( BSP(:,[1 2 3]) ,2) );

  % Derivaciones aumentadas (Goldberger): 3/2 del potencial respecto a Wilson.
  aVR = BSP(:,2 ) *3/2;
  aVL = BSP(:,1 ) *3/2;
  aVF = BSP(:,3 ) *3/2;
  % Precordiales: potencial de V1..V6 respecto a Wilson.
  V1  = BSP(:,5 );
  V2  = BSP(:,6 );
  V3  = BSP(:,7 );
  V4  = BSP(:,8 );
  V5  = BSP(:,9 );
  V6  = BSP(:,10);

  % Matriz final nt x 12.
  pECG = [ I , II , III , aVR , aVL , aVF , V1 , V2 , V3 , V4 , V5 , V6 ];

end
