% =========================================================================
% ForwardJimena.m  (COMENTADO LINEA POR LINEA)
% Modelo directo: tiempos de activacion con un grafo (Wallman 2012) y
% pseudo-ECG de 12 derivaciones con un potencial escalon.
% =========================================================================

% Rutas a las carpetas de herramientas (comentadas: hay que agregarlas a
% mano o tener las funciones en la carpeta actual).
% addpath ..\ana\mTools\IO\
% addpath ..\ana\mTools\Tools\
% addpath ..\ana\mTools\MESH\
% addpath ..\ana\mTools\uiTools\
% addpath C:\Work\'Paper Jimena'\Eikonal\Tools\

%% load Meshes
% Carga el .mat: crea en el workspace los structs H (malla tetraedrica) y W
% (en este archivo W solo trae triORTHO, las fibras por arista).
load HeartDTI003_coarse.mat
% Para empezar desde 0
% Copia W en W1 y borra W, para construir un W nuevo mas abajo.
W1=W; clear W
% Igual con H: guarda el original en H1 y borra H.
H1=H; clear H;
% Creamos la malla volumetrica coarse que tiene nodos, tetrahedros, y cada
% una de las partes EPI, ENDO. He añadido AT para comparar al final
% H nuevo con solo 4 campos: coordenadas (xyz, n x 3), tetraedros (tri,
% m x 4, indices de nodos), tiempos de activacion del bidominio (xyzAT) y
% la etiqueta de region de cada nodo (xyzPART).
H.xyz=H1.xyz; H.tri=H1.tri;H.xyzAT=H1.xyzAT; H.xyzPART=H1.xyzPART;

% Coordenadas de los nodos del endocardio (etiquetas 2 o 3).
H.onENDO=H.xyz(H.xyzPART==2 | H.xyzPART==3,:);
% Indices (numero de nodo en H) de esos mismos nodos.
H.onENDOids=find((H.xyzPART==2 | H.xyzPART==3));
% Operador gradiente disperso (3*m x n): reshape(H.Gop*V,[],3) da el
% gradiente de un campo nodal V en cada tetraedro.
H.Gop = meshGradient( H );
% Centro de cada tetraedro (promedio de sus 4 nodos), m x 3.
H.triCENTER = meshFacesCenter( H ); %Coordinates of the centers of each element
% Volumen de cada tetraedro (meshQuality no venia en los archivos).
H.triVOL    = meshQuality( H , 'volume' ); %Volume of each element

% MeshBoundary: triangulos de la superficie (caras que pertenecen a un solo
% tetraedro). MeshTidy(..., -1): sin fusionar nodos, pero QUITA los nodos que
% no usa la superficie y RENUMERA S.tri respecto a S.xyz.
S = MeshTidy( MeshBoundary( H ) , -1 ); %Get surface mesh
% OJO: S.tri esta numerado respecto a S.xyz, no a H.xyz. Funciona aqui solo
% porque en este archivo los nodos de la superficie son los primeros de H.
H.face=S.tri;
% Grafos
%Create mesh with line elements
% W = malla de lineas: las aristas unicas de los tetraedros (W.tri, k x 2).
% Conserva xyz y los campos 'xyz...' de H (incluido xyzPART).
W = MeshWireframe( H );
% Etiqueta de cada arista: si sus 2 nodos tienen la misma etiqueta, esa
% etiqueta; si no, 0. (all(v==v(1))*v(1) se aplica a los valores de los 2 nodos.)
W.triPART = meshV2F( W , W.xyzPART , @(v)all( v == v(1) )*v(1) );
% La arista esta en el endocardio si su etiqueta es 2 o 3.
W.trionENDO = W.triPART == 2 | W.triPART == 3;
% Centro de cada arista (no se usa despues; serviria para la linea comentada).
edgeCenters = meshFacesCenter( W ); %Get coordinates of centers of each element

% hfine es la malla fina de donde sacarías
% (Alternativa: tomar las fibras de la malla fina, del tetraedro mas cercano
% al centro de cada arista.)
% W.triORTHO = Hfine.triORTHO( vtkClosestPoint( struct('xyz',meshFacesCenter( Hfine )) , edgeCenters ) ,:,:);
% Fibras por arista (k x 3 x 3): W.triORTHO(i,:,c) es el vector c
% (1 fibra, 2 sheet, 3 normal) de la arista i, copiado del .mat.
W.triORTHO = W1.triORTHO;
% Longitud de cada arista.
W.triLENGTH0 = meshQuality( W , 'length' ); %Get edge length for each line element

%% Root nodes in the coarse tetrahedral mesh.
% The first 4 locations (in cm) correspond to LV and the last 3 locations correspond to
% the RV root nodes.

% Coordenadas (cm) de los 7 puntos de inicio de la activacion: 4 del VI y 3 del VD.
ROOTSxyz = [ 5.9937   -4.4453   -1.9672   ;...
          5.8995   -5.4886   -8.3225   ;...
          3.6029   -5.4119   -8.1615   ;...
          4.0905   -9.5697   -5.1719   ;...
          0.8769  -11.1474   -4.6612   ;...
          -2.4628  -10.0638   -7.9278  ;...
          2.8824   -9.4293   -6.7404   ];

% Para cada raiz busca el nodo del endocardio mas cercano (closestPoint da
% su posicion dentro de H.onENDO) y lo convierte a numero de nodo de H.
ROOTSid  = H.onENDOids( closestPoint( struct('xyz', H.onENDO ) , ROOTSxyz ) );


%%
% In the endocardium....
% Velocidad isotropa en el endocardio (cm/ms): imita el sistema de Purkinje.
VELonENDO = 0.179;
% Vector de tiempos por arista, inicializado en NaN ("aun sin calcular").
W.triT = NaN( size( W.triLENGTH0 ) );
% Asegura que trionENDO sea logico para usarlo como mascara.
W.trionENDO=logical(W.trionENDO);
% En el endocardio: tiempo = longitud / velocidad.
W.triT( W.trionENDO ) = W.triLENGTH0( W.trionENDO ) / VELonENDO;

% In the resto of the myocardium....
% Matriz diagonal en el sistema (fibra, sheet, normal). Sus valores son
% velocidades AL CUADRADO: velocidad efectiva = sqrt(4/1000) = 0.063 cm/ms, etc.
VEL = diag( [4 1 0.5]/1000 );
% Inversa (diagonal con 1/valor).
iVEL = inv( VEL );
% Recorre las aristas que siguen en NaN (las que no son del endocardio).
for i = find( isnan( W.triT ) ).'

    % Vector de la arista (nodo 2 - nodo 1), como columna 3 x 1.
    % (Mezcla W.xyz y H.xyz, pero son las mismas coordenadas.)
    v = W.xyz( W.tri(i,2) ,:) - H.xyz( W.tri(i,1) ,:); v = v(:);
    % Matriz 3 x 3 con las direcciones de fibra de esa arista en columnas.
    D = squeeze( W.triORTHO( i ,:,:) );
    % Tiempo anisotropo: D'*v son las componentes de v en (fibra, sheet,
    % normal); se pondera cada una por 1/velocidad^2 (ecuacion 4 de Wallman).
    W.triT(i,1) = sqrt( v' * D * iVEL * D' * v );

end

%% ( VEL * ROT )' * ( VEL * ROT )

%%



% Tiempo de activacion de cada nodo = camino mas corto (Dijkstra) desde
% cualquiera de las raices, con los tiempos de arista como pesos.
H.xyzD = distanceToRoots( { W.tri , W.triT } , ROOTSid );


%%

% Posicion (cm) de los 10 electrodos del ECG de 12 derivaciones.
eLA = [ 14.41309000  ,  -3.80047600 ,  13.59785000 ];
eRA = [ -15.74411000 ,  -4.34325800 ,  14.09159000 ];
eLL = [ 12.14477000  ,  -9.14008000 , -25.43759000 ];
eRL = [ -11.02025000 , -12.03128000 , -24.49993000 ];
eV1 = [ -1.78257000  , -14.36168000 ,  -2.99636400 ];
eV2 = [ 0.83096220   , -14.26329000 ,  -3.32246100 ];
eV3 = [ 4.47476800   , -14.48092000 ,  -5.08418200 ];
eV4 = [ 7.88471500   , -13.67258000 ,  -7.50228200 ];
eV5 = [ 13.47446000  ,  -8.68600900 ,  -6.12646600 ];
eV6 = [ 15.52410000  ,  -0.24334610 ,  -3.30821600 ];

% Matriz 10 x 3 en el orden que espera computePECG.
ELECTRODES = [ eLA ; eRA ; eLL ; eRL ; eV1 ; eV2 ; eV3 ; eV4 ; eV5 ; eV6 ];

%Visualize surface mesh and electrodes
% "if 0" = este bloque nunca se ejecuta (cambiar a 1 para ver la malla).
if 0
    % Dibuja la superficie en rojo.
    patch('vertices',H.xyz, 'faces',H.face, 'edgecolor','none', 'facecolor','r')
    % Agrega una luz.
    camlight
    % Misma escala en los 3 ejes.
    axis equal
    % Mantiene lo dibujado para agregar mas.
    hold on,
    % Electrodos como circulos negros.
    plot3( ELECTRODES(:,1), ELECTRODES(:,2), ELECTRODES(:,3) ,'ok','MarkerSize',6,'MarkerFaceColor','k')
end

%H.Gop: gradient,
%H.triCenter: centres of the tetrahedra
%H.triVOL: volume of the tetrahedra


%% Assign a step function for each node swithching on at time H.xyzD

% 50 instantes de 0 al tiempo de activacion maximo.
T = linspace( 0 , max( H.xyzD ) , 50 );

% Matriz del pECG; crece una fila por instante.
pECG = [];
% Para cada instante (disp muestra el numero de paso).
for t = 1:numel(T), disp(t)
  % Todos los nodos en reposo: -87 mV.
  H.xyzV = zeros( size(H.xyz,1) , 1 ) - 87;
  % Los nodos ya activados (tiempo de activacion < T(t)) pasan a 30 mV.
  H.xyzV( H.xyzD < T(t) ) = 30;

  % Gradiente del voltaje en cada tetraedro (m x 3).
  H.triG = reshape( H.Gop * H.xyzV ,[],3);
  % Las 12 derivaciones en este instante.
  pECG(t,:) = computePECG( H , ELECTRODES );
end


% Grafica 8 derivaciones: I, II y V1-V6 (columnas 1, 2, 7..12 de pECG).
figure;
subplot(1,8,1); plot( T , pECG(:,1)   );
subplot(1,8,2); plot( T , pECG(:,2)   );
subplot(1,8,3); plot( T , pECG(:,7)   );
subplot(1,8,4); plot( T , pECG(:,8)   );
subplot(1,8,5); plot( T , pECG(:,9)   );
subplot(1,8,6); plot( T , pECG(:,10)  );
subplot(1,8,7); plot( T , pECG(:,11)  );
subplot(1,8,8); plot( T , pECG(:,12)  );


%Plot activation times in the surface of the mesh
figure
% Izquierda: AT del bidominio (menos 1 ms) sobre la superficie, colores
% interpolados entre vertices.
subplot(121), patch('vertices',H.xyz,'faces',H.face,'edgecolor','none','facecolor','interp','cdata',H.xyzAT-1)
camlight,
axis equal
colorbar

% Derecha: AT del modelo de grafo.
subplot(122), patch('vertices',H.xyz,'faces',H.face,'edgecolor','none','facecolor','interp','cdata',H.xyzD)
camlight,
axis equal
colorbar

%%% To visualize H in Paraview
% Escribiria H en VTK binario para Paraview (comentado).
%write_VTK(H,'kk.vtk','binary')
