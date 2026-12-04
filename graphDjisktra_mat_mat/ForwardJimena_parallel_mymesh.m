%% ForwardJimena_parallel.m
% Version vectorizada/paralela de ForwardJimena.m. Da los mismos resultados.
%
% Cambios respecto a ForwardJimena.m:
%   * Raices (ROOTSxyz) leidas de un .txt (y electrodos opcionalmente de otro .txt).
%   * W.triT: el ciclo for sobre aristas se reemplaza por una operacion vectorizada
%     (mucho mas rapido que un parfor).
%   * W.triPART: comparacion directa de los dos nodos de cada arista, en lugar de
%     meshV2F con accumarray y una funcion anonima (lento en mallas grandes).
%   * Tiempos de activacion: distanceToRoots_parallel (parfor sobre las raices).
%   * pECG: como el pECG es lineal en el voltaje, se calcula UNA vez el "campo de
%     derivacion" L = H.Gop.' * K y luego todos los instantes con una suma acumulada.
%     Opcionalmente se compara contra el ciclo original con computePECG (en parfor).
%   * Revisa que los 3 vectores de W.triORTHO sean ortonormales.
%   * CORRIGE H.face: MeshTidy renumera los nodos de la superficie, asi que S.tri solo
%     sirve con S.xyz, no con H.xyz. En HeartDTI003_coarse funciona por casualidad (los
%     nodos de la superficie son los primeros 19608), pero en otra malla las caras salen
%     mal. Ahora H.face sale de MeshBoundary sin renumerar.
%
% Requiere: MATLAB R2016b o posterior (expansion implicita y funciones locales en scripts).
% Parallel Computing Toolbox es opcional: sin ella los parfor corren en serie.

clear; clc;


%%
patient=40;
FEClayermult=20;

% rootsFileName  = 'LVRVstimulation_mm';
rootsFileName  = 'raices1_mm';
electrodesFileName  = 'electrodes_um';

endoLabels     = [211 212 213 221 222 223 231 232 233];          % etiquetas de xyzPART que son endocardio
VELonENDO      = 0.179;          % velocidad en el endocardio (cm/ms)
VEL            = diag( [4 1 0.5]/1000 );   % fibra, sheet, normal (velocidad efectiva = sqrt)
% Sus valores son velocidades AL CUADRADO: velocidad efectiva = sqrt(4/1000) = 0.063 cm/ms, etc.
nTimes         = 50;             % instantes del pECG
Vrest          = -87;            % mV
Vactive        = 30;             % mV
orthoTol       = 1e-3;           % tolerancia para revisar la ortonormalidad
useParallel    = true;           % usar parfor (si hay Parallel Computing Toolbox)
checkWithLoop  = false;          % true: comparar el pECG rapido contra computePECG en cada instante
FEClayer       = true;

%% General

patpath=strcat('E:\Jimena\HCULB\IHD\Segmentations\MI_MRI_',num2str(patient),'\');

simpathorig=strcat('E:\Jimena\HCULB\IHD\Simulations\MI_MRI_',num2str(patient),'\Grafos\');

meshFile_all={"tetmesh_extracoarseFECini_cm","tetmesh_extracoarseFECelem_cm","tetmesh_extracoarseFECsurf_cm"};


%% Check if folder exists

if isfolder(simpathorig)
    % Folder exists
else
    % Folder does not exist
    mkdir(simpathorig);
end


%% File endings

rootsFile      = strcat(patpath,rootsFileName,'.txt');   % una fila "x y z" por raiz (cm). Acepta espacios, comas y comentarios '#'
    
    
if contains(rootsFileName,'um');rootsFile_units = 'um'; 
elseif contains(rootsFileName,'mm');rootsFile_units = 'mm'; 
elseif contains(rootsFileName,'cm');rootsFile_units = 'cm'; 
else 
    print('Error in rootsflie units');
end


electrodesFile      = strcat(patpath,electrodesFileName,'.txt');

if contains(electrodesFileName,'um');electrodesFile_units = 'um'; 
elseif contains(electrodesFileName,'mm');electrodesFile_units = 'mm'; 
elseif contains(electrodesFileName,'cm');electrodesFile_units = 'cm'; 
else 
    print('Error in rootsflie units');
end





if FEClayer
    FEC_endname = strcat('_FECcomp',num2str(FEClayermult)); 
    fprintf('Fec one %d \n',FEClayermult);
else 
    FEC_endname = ''; 
    disp('Fec diff');
end
    


%% Entradas
%Tet mesh

%Line mesh
% meshFile       = 'tetmesh_extracoarseFECsurf_cm';
for meshnameaux=1:length(meshFile_all)
    meshFile =   meshFile_all{meshnameaux};   

    if contains(meshFile,'FECelem');simpath_aux = 'Elem'; 
    elseif contains(meshFile,'FECsurf');simpath_aux = 'Surf'; 
    elseif contains(meshFile,'FECini');simpath_aux = 'Ini'; 
    else 
        disp('Error in rootsflie units');
    end
    
    simpath=strcat(simpathorig,simpath_aux,'\');
    % simpath=strcat(simpathorig,'NoFEC','\');
    % print(strcat('Result path: ',simpath))
    
    if isfolder(simpath)
        % Folder exists
    else
        % Folder does not exist
        mkdir(simpath);
    end

    
    % Cargar mallas
    tic
    % S0 = load( strcat('E:\Jimena\HCULB\IHD\Segmentations\MI_MRI_6\',meshFile) );
    % H1 = S0.H;  W1 = S0.W;  clear S0
    
    H1= load( strcat(patpath,"mesh\",meshFile,"_tet.mat") );
    H1=H1.H;
    W1= load( strcat(patpath,"mesh\",meshFile,"_line.mat") );
    W1=W1.W;
    % Malla volumetrica coarse: nodos, tetraedros, AT de referencia y regiones (EPI, ENDO...)
    % H = struct( 'xyz' , H1.xyz , 'tri' , H1.tri , 'xyzAT' , H1.xyzAT , 'xyzPART' , H1.xyzPART );
    H = struct( 'xyz' , H1.xyz , 'tri' , H1.tri ,'triPART' , H1.triPART );
    
    % isEndo      = ismember( H.xyzPART , endoLabels );
    % H.onENDO    = H.xyz( isEndo ,:);
    % H.onENDOids = find( isEndo );
    H.Gop       = meshGradient( H );
    H.triCENTER = meshFacesCenter( H );          % centros de los tetraedros
    H.triVOL    = meshQuality( H , 'volume' );   % volumen de cada tetraedro
    
    
    % Superficie (CORREGIDO): indices respecto a H.xyz
    B      = MeshBoundary( struct( 'xyz' , H.xyz , 'tri' , H.tri ) );
    H.face = B.tri;  clear B
    fprintf('Mallas: %d nodos, %d tetraedros, %d triangulos de superficie (%.1f s)\n', ...
            size(H.xyz,1), size(H.tri,1), size(H.face,1), toc);
    
    %% Grafo: malla de lineas
    % W = MeshWireframe( struct( 'xyz' , H.xyz , 'tri' , H.tri , 'xyzPART' , H.xyzPART ) );
    
    W = struct( 'xyz' , W1.xyz , 'tri' , W1.tri ,'triPART' , W1.triPART ,'xyzPART' , W1.xyzPART );
    
    
    isEndo      = ismember( W.xyzPART , endoLabels );
    H.onENDO    = W.xyz( isEndo ,:);
    H.onENDOids = find( isEndo );
    
    
    %Convert from point to elements labels
    % p1 = W.xyzPART( W.tri(:,1) );
    % p2 = W.xyzPART( W.tri(:,2) );
    % W.triPART   = p1 .* ( p1 == p2 );            % = meshV2F( W , W.xyzPART , @(v)all(v==v(1))*v(1) )
    W.trionENDO = ismember( W.triPART , endoLabels );
    W.triORTHO  = W1.triORTHO;
    W.triORTHO = reshape(W.triORTHO, size(W.triORTHO,1), 3, 3);
    W.triLENGTH0 = sqrt( sum( ( W.xyz( W.tri(:,2) ,:) - W.xyz( W.tri(:,1) ,:) ).^2 ,2) );
    
    % Revision de ortonormalidad: columnas k de W.triORTHO(i,:,:) = fibra, sheet, normal
    bad = false( size( W.tri ,1) ,1);  dev = 0;
    for k = 1:3
      for l = k:3
        g   = sum( W.triORTHO(:,:,k) .* W.triORTHO(:,:,l) ,2);
        err = abs( g - (k == l) );
        bad = bad | err > orthoTol;
        dev = max( dev , max( err ) );
      end
    end
    if any( bad )
      fprintf('ATENCION: W.triORTHO NO es ortonormal en %d de %d aristas (max desviacion %.3g, tol %g)\n', ...
              nnz(bad), numel(bad), dev, orthoTol);
    else
      fprintf('W.triORTHO ortonormal en las %d aristas (max desviacion %.1e)\n', numel(bad), dev);
    end
    
    %% Nodos raiz (desde el .txt)
    ROOTSxyz = readPointsTxt( rootsFile );
    
    if strcmp(rootsFile_units,'um'); ROOTSxyz=ROOTSxyz/10000;
    elseif strcmp(rootsFile_units,'mm');ROOTSxyz=ROOTSxyz/10;
    elseif strcmp(rootsFile_units,'cm')%ROOTSxyz=ROOTSxyz;
    else 
        print('Error in root units')
    end
    
    [ idx , dist ] = closestPoint( struct( 'xyz' , H.onENDO ) , ROOTSxyz );
    ROOTSid  = H.onENDOids( idx );
    fprintf('%d raices; distancia maxima al endocardio %.3g cm\n', numel(ROOTSid), max(dist));
    
    %% Tiempo de recorrido de cada arista (VECTORIZADO)
    % v' * D * iVEL * D' * v  para todas las aristas a la vez, con D = squeeze(W.triORTHO(i,:,:))
    iVEL = inv( VEL );
    v    = W.xyz( W.tri(:,2) ,:) - W.xyz( W.tri(:,1) ,:);
    P    = reshape( sum( W.triORTHO .* v , 2 ) , [] , 3 );    % P(i,:) = ( D' * v )'
    W.triT = sqrt( sum( ( P * iVEL ) .* P , 2 ) );
    
    sum(isnan(W.triT))
    
    if FEClayer
        iVELfec = inv( VEL*FEClayermult );
        PFEC    = reshape( sum( W.triORTHO(W.trionENDO,:,:) .* v(W.trionENDO,:) , 2 ) , [] , 3 );
        W.triT( W.trionENDO ) = sqrt( sum( ( PFEC * iVELfec ) .* PFEC , 2 ) ); %Add FEC layers
        disp('FEC 1');
    
    else 
        W.triT( W.trionENDO ) = W.triLENGTH0( W.trionENDO ) / VELonENDO; %Add FEC layers
        disp('FEC 2');
    end
    
    
    clear v P PFEC
    
    sum(isnan(W.triT))
    
    %% Tiempos de activacion
    tic
    H.xyzD = distanceToRoots_parallel( { W.tri , W.triT } , ROOTSid , useParallel );
    fprintf('Tiempos de activacion: max %.2f ms (%.1f s)\n', max( H.xyzD( isfinite(H.xyzD) ) ), toc);
    
    %% Electrodos
    if isempty( electrodesFile )
      ELECTRODES = [ 14.41309000  ,  -3.80047600 ,  13.59785000 ;  ...   % LA
                    -15.74411000  ,  -4.34325800 ,  14.09159000 ;  ...   % RA
                     12.14477000  ,  -9.14008000 , -25.43759000 ;  ...   % LL
                    -11.02025000  , -12.03128000 , -24.49993000 ;  ...   % RL
                     -1.78257000  , -14.36168000 ,  -2.99636400 ;  ...   % V1
                      0.83096220  , -14.26329000 ,  -3.32246100 ;  ...   % V2
                      4.47476800  , -14.48092000 ,  -5.08418200 ;  ...   % V3
                      7.88471500  , -13.67258000 ,  -7.50228200 ;  ...   % V4
                     13.47446000  ,  -8.68600900 ,  -6.12646600 ;  ...   % V5
                     15.52410000  ,  -0.24334610 ,  -3.30821600 ];       % V6
    else
      ELECTRODES = readPointsTxt( electrodesFile );
    end
     
    if strcmp(electrodesFile_units,'um'); ELECTRODES=ELECTRODES/10000;
    elseif strcmp(electrodesFile_units,'mm');ELECTRODES=ELECTRODES/10;
    elseif strcmp(electrodesFile_units,'cm')%ROOTSxyz=ROOTSxyz;
    else 
        print('Error in root units')
    end
    
    % ELECTRODES=ELECTRODES/10000;
    
    %% pECG con el campo de derivacion (sin ciclo sobre el tiempo)
    tic
    nT = size( H.tri ,1);
    K  = zeros( 3*nT , size( ELECTRODES ,1) );
    for e = 1:size( ELECTRODES ,1)
      if e == 4, continue; end                                 % RL no se usa
      r  = H.triCENTER - ELECTRODES(e,:);
      r2 = sum( r.^2 ,2);
      K(:,e) = reshape( H.triVOL .* r .* sqrt( r2.^(-3) ) , [] , 1 );
    end
    L = H.Gop.' * K;                                           % BSP(t,:) = V(:,t)' * L
    clear K r r2
    
    Dfin = H.xyzD;  Dfin( ~isfinite( Dfin ) ) = Inf;
    % T = linspace( 0 , max( H.xyzD( isfinite(H.xyzD) ) ) , nTimes );
    T=0:max( H.xyzD( isfinite(H.xyzD) ) )+1;
    [ Ds , ord ] = sort( Dfin );
    cL  = [ zeros( 1 , size(L,2) ) ; cumsum( L( ord ,:) ,1) ];
    % cnt = zeros( nTimes ,1);
    % for t = 1:nTimes
    %   cnt(t) = nnz( Ds < T(t) );                               % nodos activados (H.xyzD < T(t))
    % end
    % BSP  = Vrest * sum( L ,1) + ( Vactive - Vrest ) * cL( cnt + 1 ,:);
    % pECG = bsp2pecg( BSP );
    % fprintf('pECG (%d instantes): %.2f s\n', nTimes, toc);
    cnt = zeros( numel(T) ,1);
    for t = 1:numel(T)
      cnt(t) = nnz( Ds < T(t) );                               % nodos activados (H.xyzD < T(t))
    end
    BSP  = Vrest * sum( L ,1) + ( Vactive - Vrest ) * cL( cnt + 1 ,:);
    pECG = bsp2pecg( BSP );
    fprintf('pECG (%d instantes): %.2f s\n', numel(T), toc);
    
    
    %% (Opcional) verificacion contra el ciclo original, en paralelo
    % if checkWithLoop
    %   tic
    %   Hs  = struct( 'triCENTER' , H.triCENTER , 'triVOL' , H.triVOL );
    %   Gop = H.Gop;  D = H.xyzD;  E = ELECTRODES;
    %   pECGloop = zeros( nTimes , 12 );
    %   parfor t = 1:nTimes
    %     V  = Vrest * ones( size(D) );
    %     V( D < T(t) ) = Vactive;
    %     Ht = Hs;
    %     Ht.triG = reshape( Gop * V , [] , 3 );
    %     pECGloop(t,:) = computePECG( Ht , E );
    %   end
    %   fprintf('Verificacion: diferencia relativa maxima %.2e (%.1f s)\n', ...
    %           max( abs( pECG(:) - pECGloop(:) ) ) / max( abs( pECGloop(:) ) ), toc);
    % end
    
    if checkWithLoop
      tic
      Hs  = struct( 'triCENTER' , H.triCENTER , 'triVOL' , H.triVOL );
      Gop = H.Gop;  D = H.xyzD;  E = ELECTRODES;
      pECGloop = zeros( numel(T) , 12 );
      parfor t = 1:numel(T)
        V  = Vrest * ones( size(D) );
        V( D < T(t) ) = Vactive;
        Ht = Hs;
        Ht.triG = reshape( Gop * V , [] , 3 );
        pECGloop(t,:) = computePECG( Ht , E );
      end
      fprintf('Verificacion: diferencia relativa maxima %.2e (%.1f s)\n', ...
              max( abs( pECG(:) - pECGloop(:) ) ) / max( abs( pECGloop(:) ) ), toc);
    end
    
    %% Figuras
    
    figure('Position',[603.4    41.8    500    1000]);
    cols = [1 2 7 8 9 10 11 12];
    names = { 'I','II','V1','V2','V3','V4','V5','V6' };
    for k = 1:8
      subplot(8,1,k); plot( T , pECG(:,cols(k)) ); title( names{k} ); hold on
      if checkWithLoop
        subplot(8,1,k); plot( T , pECGloop(:,cols(k)) ); title( names{k} );
      end
    end
    
    outputECGim=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,FEC_endname,".jpg");
    exportgraphics(gcf,outputECGim,'Resolution',1000)
    close 
    
    
    figure('Position',[603.4    41.8    500    500]);
    patch('vertices',H.xyz,'faces',H.face,'edgecolor','none','facecolor','interp','cdata',H.xyzD); hold on
    plot3(ROOTSxyz(:,1),ROOTSxyz(:,2),ROOTSxyz(:,3),'r*')
    title('AT map graph model'), camlight, axis equal, colorbar
    
    outputATim=strcat(simpath,"AT_",meshFile,"_",rootsFileName,FEC_endname,".jpg");
    exportgraphics(gca,outputATim,'Resolution',1000)
    close
    
    figure('Position',[603.4    41.8    500    500]);
    patch('vertices',H.xyz,'faces',H.face,'edgecolor','none',FaceColor=[0.81,0.98,0.88]); hold on
    plot3(ROOTSxyz(:,1),ROOTSxyz(:,2),ROOTSxyz(:,3),'r*')
    title('AT map graph model'), camlight, axis equal
    alpha(0.3)
    
    outputATroot=strcat(simpath,"Root_",meshFile,"_",rootsFileName,FEC_endname,".jpg");
    exportgraphics(gca,outputATroot,'Resolution',1000)
    close
    
    
    
    %%% Para ver H en Paraview
    % write_VTK(H,'kk.vtk','binary')
    
    %% Outputs
    
    outputAT=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,FEC_endname,".txt");
    pECGout=pECG';
    save(outputAT,"pECGout","-ascii")
    
    if checkWithLoop
        outputAT=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,FEC_endname,"_loop.txt");
        pECGloopout=pECGloop';
        save(outputAT,"pECGloopout","-ascii")
    end
    % outputECG=strcat(simpath,"AT_",meshFile,"_",rootsFileName,FEC_endname,".mat");
    % AT=H.xyzD;
    % save(outputECG,"AT","-mat")
    % 
    % 
    % outputMesh=strcat(patpath,"mesh\MeshFace_",meshFile,FEC_endname,".mat");
    outputMesh=strcat(simpath,"ATMap_",meshFile,"_",rootsFileName,FEC_endname,".mat");
    Faces=H.face;
    Points=H.xyz;
    Elems=H.tri;
    AT_map=H.xyzD;
    save(outputMesh,"Faces","Points","Elems","AT_map","-mat")

end

%% ===================== Funciones locales =====================

% function pECG = bsp2pecg( BSP )
% % Parte final de computePECG: de potenciales en los 10 electrodos a 12 derivaciones.
%   BSP(:,4) = NaN;
%   I   = BSP(:,1) - BSP(:,2);
%   II  = BSP(:,3) - BSP(:,2);
%   III = BSP(:,3) - BSP(:,1);
%   BSP = BSP - mean( BSP(:,[1 2 3]) ,2);
%   pECG = [ I , II , III , BSP(:,2)*3/2 , BSP(:,1)*3/2 , BSP(:,3)*3/2 , BSP(:,5:10) ];
% end

% function P = readPointsTxt( f )
% % Lee un .txt con una fila "x y z" por punto. Ignora lineas vacias, encabezados y comentarios '#'.
%   lines = regexp( fileread( f ) , '\r?\n' , 'split' );
%   P = zeros( 0 , 3 );
%   for i = 1:numel( lines )
%     s = regexprep( lines{i} , '#.*' , '' );
%     s = strrep( strrep( s , ',' , ' ' ) , ';' , ' ' );
%     v = sscanf( s , '%f' ).';
%     if numel( v ) == 3
%       P(end+1,:) = v; %#ok<AGROW>
%     elseif ~isempty( v )
%       error('%s: se esperaban 3 columnas en la linea %d', f, i);
%     end
%   end
%   if isempty( P ), error('%s no tiene puntos.', f); end
% end
