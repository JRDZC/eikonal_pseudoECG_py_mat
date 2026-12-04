%%
%Compare AT and ECG results from the graph method

%%

clear; clc;

%% entradas

% patient=6;
% FEClayermult=20;
% electrodesFileName  = 'electrodes_um';
% rootsFileName_all={"raices1_mm","raices2_um","raices3_um","raices4_um","raices5_mm","raices6_mm","raices7_mm"};

% patient=32;
% rootsFileName  = 'LVRVstimulation_mm';
% electrodesFileName  = 'electrodes_um';
% rootsFileName_all  = {'LVRVstimulation_mm'};

patient=40;
FEClayermult=20;
electrodesFileName  = 'electrodes_um';
rootsFileName_all={"raices1_mm"};



% rootsFileName_all={"raices6_mm"};
meshFile_all={"tetmesh_extracoarseFECini_cm","tetmesh_extracoarseFECelem_cm","tetmesh_extracoarseFECsurf_cm"};

%% General

patpath=strcat('E:\Jimena\HCULB\IHD\Segmentations\MI_MRI_',num2str(patient),'\');

simpathorig=strcat('E:\Jimena\HCULB\IHD\Simulations\MI_MRI_',num2str(patient),'\Grafos\');

FEClayer       = true;
checkWithLoop = false;

if FEClayer
    FEC_endname = strcat('_FECcomp',num2str(FEClayermult)); 
    fprintf('Fec one %d \n',FEClayermult);
else 
    FEC_endname = ''; 
    disp('Fec diff');
end


%% Compare electrodes
%Tet mesh

%Line mesh
% meshFile       = 'tetmesh_extracoarseFECini_cm';

for meshnameaux=1:length(meshFile_all)
    meshFile =   meshFile_all{meshnameaux};   

%     load(strcat(patpath,"mesh\MeshFace_",meshFile,".mat"));

    
    
    if contains(meshFile,'FECelem');simpath_aux = 'Elem'; 
    elseif contains(meshFile,'FECsurf');simpath_aux = 'Surf'; 
    elseif contains(meshFile,'FECini');simpath_aux = 'Ini'; 
    else 
        print('Error in rootsflie units');
    end
    
    simpath=strcat(simpathorig,simpath_aux,'\');
    
    
    cols = [1 2 7 8 9 10 11 12];
    names = { 'I','II','V1','V2','V3','V4','V5','V6' };
    figure_generalECG=figure('Name','ECG','Position',[603.4    55.8    500    1000]);
    fig_generalECG=tiledlayout(figure_generalECG,length(cols),1,'TileSpacing','Compact','Padding','Compact');
    fig_generalECG.TileSpacing='compact';
    aux_generalECG=cell(length(cols),1);
    for j=1:length(cols)
        aux_generalECG{j}=nexttile(fig_generalECG,j);
        title( aux_generalECG{j},names{j} );
    end
    %     
    
    figure_generalAT=figure('Name','AT','Position',[603.4    55.8    1000    1000]);
    fig_generalAT=tiledlayout(figure_generalAT,ceil(length(rootsFileName_all)/2),2,'TileSpacing','Compact','Padding','Compact');
    fig_generalAT.TileSpacing='compact';
    aux_generalAT=cell(length(rootsFileName_all),1);
    for j=1:length(rootsFileName_all)
        aux_generalAT{j}=nexttile(fig_generalAT,j);
%         title( aux_generalAT{j},rootsFileName_all{j} );
    end
    
    
    
    % rootsFileName  = 'raices4_um';
    for i=1:length(rootsFileName_all)
        rootsFileName =   rootsFileName_all{i};   
        rootsFilePath  = strcat(patpath,rootsFileName,'.txt');   % una fila "x y z" por raiz (cm). Acepta espacios, comas y comentarios '#'
        
        if contains(rootsFilePath,'um');rootsFile_units = 'um'; 
        elseif contains(rootsFilePath,'mm');rootsFile_units = 'mm'; 
        elseif contains(rootsFilePath,'cm');rootsFile_units = 'cm'; 
        else 
            print('Error in rootsflie units');
        end
        
        % Read AT file
        inputATFile=strcat(simpath,"ATMAP_",meshFile,"_",rootsFileName,FEC_endname,".mat");
%         ATMap_tetmesh_extracoarseFECelem_cm_raices2_um_FECcomp5
        load(inputATFile)
    
        %Read ECG file
        inputECGFile=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,FEC_endname,".txt");
        pECGin=load(inputECGFile);
    
        if checkWithLoop
            inputECGFileLoop=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,FEC_endname,"_loop.txt");
            pECGinLoop=load(inputECGFileLoop);
        end
        
    
        for k = 1:length(cols)
            plot( aux_generalECG{k}, pECGin(cols(k),:) ,'DisplayName',rootsFileName);  hold(aux_generalECG{k},"on")
            title( aux_generalECG{k},names{k} );
            
    %         plot( aux_general{j}, T , pECGloop(:,cols(k)) ); title( names{k} );
        end
        
        patch(aux_generalAT{i},'vertices',Points,'faces',Faces,'edgecolor','none','facecolor','interp','cdata',AT_map); hold on
        colorbar(aux_generalAT{i})
        clim(aux_generalAT{i},[0 90])
        title( aux_generalAT{i},strcat(rootsFileName_all{i}," \newline MaxAT=", num2str(max(AT_map))));
       
    end
    
    %
%     legend(aux_generalECG{k}, 'Location','best')
    legend(aux_generalECG{k},'Location','bestoutside')
    outputECG=strcat(simpath,"ECG_",meshFile,FEC_endname,"_electrodescomp.jpg");
    exportgraphics(figure_generalECG,outputECG,'Resolution',1000)
    
    outputAT=strcat(simpath,"AT_",meshFile,FEC_endname,"_electrodescomp.jpg");
    exportgraphics(figure_generalAT,outputAT,'Resolution',1000)
    
    close all

end


%% Compare layers
%Tet mesh

%Line mesh
% meshFile       = 'tetmesh_extracoarseFECini_cm';

for i=1:length(rootsFileName_all)
    rootsFileName =   rootsFileName_all{i};   
    rootsFilePath  = strcat(patpath,rootsFileName,'.txt');   % una fila "x y z" por raiz (cm). Acepta espacios, comas y comentarios '#'
    
    if contains(rootsFilePath,'um');rootsFile_units = 'um'; 
    elseif contains(rootsFilePath,'mm');rootsFile_units = 'mm'; 
    elseif contains(rootsFilePath,'cm');rootsFile_units = 'cm'; 
    else 
        print('Error in rootsflie units');
    end

    
    cols = [1 2 7 8 9 10 11 12];
    names = { 'I','II','V1','V2','V3','V4','V5','V6' };
    figure_generalECG=figure('Name','ECG','Position',[603.4    41.8    500    1000]);
    fig_generalECG=tiledlayout(figure_generalECG,length(cols),1,'TileSpacing','Compact','Padding','Compact');
    fig_generalECG.TileSpacing='compact';
    aux_generalECG=cell(length(cols),1);
    for j=1:length(cols)
        aux_generalECG{j}=nexttile(fig_generalECG,j);
        title( aux_generalECG{j},names{j} );
    end
    %     
    
    figure_generalAT=figure('Name','AT','Position',[603.4    41.8    1000    1000]);
    fig_generalAT=tiledlayout(figure_generalAT,ceil(length(meshFile_all)/2),2,'TileSpacing','Compact','Padding','Compact');
    fig_generalAT.TileSpacing='compact';
    aux_generalAT=cell(length(meshFile_all),1);
    for j=1:length(meshFile_all)
        aux_generalAT{j}=nexttile(fig_generalAT,j);
%         title( aux_generalAT{j},meshFile_all{j} );
    end
    
    
    
    % rootsFileName  = 'raices4_um';
    for meshnameaux=1:length(meshFile_all)
        meshFile =   meshFile_all{meshnameaux};   
    
%         load(strcat(patpath,"mesh\MeshFace_",meshFile,".mat"));
        
        
        if contains(meshFile,'FECelem');simpath_aux = 'Elem'; 
        elseif contains(meshFile,'FECsurf');simpath_aux = 'Surf'; 
        elseif contains(meshFile,'FECini');simpath_aux = 'Ini'; 
        else 
            print('Error in rootsflie units');
        end
        
        simpath=strcat(simpathorig,simpath_aux,'\');
        
        % Read AT file
        inputATFile=strcat(simpath,"ATMap_",meshFile,"_",rootsFileName,FEC_endname,".mat");
        load(inputATFile)
    
        %Read ECG file
        inputECGFile=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,FEC_endname,".txt");
        pECGin=load(inputECGFile);

        if checkWithLoop
            inputECGFileLoop=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,FEC_endname,"_loop.txt");
            pECGinLoop=load(inputECGFileLoop);
        end
    
        for k = 1:length(cols)
            plot( aux_generalECG{k}, pECGin(cols(k),:) ,'DisplayName',simpath_aux);  hold(aux_generalECG{k},"on")
            title( aux_generalECG{k},names{k} );
            
    %         plot( aux_general{j}, T , pECGloop(:,cols(k)) ); title( names{k} );
        end
        
        patch(aux_generalAT{meshnameaux},'vertices',Points,'faces',Faces,'edgecolor','none','facecolor','interp','cdata',AT_map); hold on
        colorbar(aux_generalAT{meshnameaux})
        clim(aux_generalAT{meshnameaux},[0 90])
        title( aux_generalAT{meshnameaux},strcat(meshFile_all{meshnameaux}," \newline MaxAT=", num2str(max(AT_map))));
       
       
    end
    
    %
    legend(aux_generalECG{k})
    outputECG=strcat(simpathorig,"ECG_",rootsFileName,FEC_endname,"_meshcomp.jpg");
    exportgraphics(figure_generalECG,outputECG,'Resolution',1000)
    
    outputAT=strcat(simpathorig,"AT_",rootsFileName,FEC_endname,FEC_endname,"_meshcomp.jpg");
    exportgraphics(figure_generalAT,outputAT,'Resolution',1000)
    
    close all

end

%% Compare to previous results
%%

PSD_dt20_ana=load('E:\Jimena\HCULB\IHD\Simulations\MI_MRI_6\PSD_dt5_FEClast_2.5stimpts_origGvalues_TT2INa\ecg_phie_recovery_pECG_elec_file_src_torso_solo_Anamethod.txt');
PSD_dt20_ecg=load('E:\Jimena\HCULB\IHD\Simulations\MI_MRI_6\PSD_dt5_FEClast_2.5stimpts_origGvalues_TT2INa\ecg_phie_recovery_phie_PSD_dt5_FEClast_2.5stimpts_origGvalues_TT2INa_torso_final_ML_micrometers_mesh_apex_sinFEC_not_resampled_merged.txt');

MD_dt20_ana_extracoarse=load('E:\Jimena\HCULB\IHD\Simulations\MI_MRI_6\MD_dt20_FEClast_2.5stimpts_origGvalues_TT2INa_extracoarse\ecg_phie_recovery_pECG_elec_file_src_torso_solo_Anamethod.txt');

BD_dt20_ana=load('E:\Jimena\HCULB\IHD\Simulations\MI_MRI_6\BD_dt20_FEClast_2.5stimpts_origGvalues_TT2INa\ecg_phie_recovery_pECG_elec_file_src_torso_solo_Anamethod.txt');
BD_dt20_ecg=load('E:\Jimena\HCULB\IHD\Simulations\MI_MRI_6\BD_dt20_FEClast_2.5stimpts_origGvalues_TT2INa\ecg_phie_recovery_phie_BD_dt20_FEClast_2.5stimpts_origGvalues_TT2INa_torso_final_ML_micrometers_mesh_apex_sinFEC_not_resampled_merged.txt');

BD_dt20_ana_coarse=load('E:\Jimena\HCULB\IHD\Simulations\MI_MRI_6\BD_dt20_FEClast_2.5stimpts_origGvalues_TT2INa_coarse\ecg_phie_recovery_pECG_elec_file_src_torso_solo_Anamethod.txt');
BD_dt20_ecg_coarse=load('E:\Jimena\HCULB\IHD\Simulations\MI_MRI_6\BD_dt20_FEClast_2.5stimpts_origGvalues_TT2INa_coarse\ecg_phie_recovery_phie_BD_dt20_FEClast_2.5stimpts_origGvalues_TT2INa_coarse_torso_final_ML_micrometers_mesh_coarse_apex_sinFEC_not_resampled_merged.txt');



lastime=100;


% E:\Jimena\HCULB\IHD\Simulations\MI_MRI_32\
MD_dt20_ana=load('E:\Jimena\HCULB\IHD\Simulations\MI_MRI_32\MD_dt20_FEClast_2.5stimpts_origGvalues_TT2INa\ecg_phie_recovery_pECG_elec_file_src_torso_solo_Anamethod.txt');


%% Compare electrodes
%Tet mesh

%Line mesh
% meshFile       = 'tetmesh_extracoarseFECini_cm';
lastime=100;

for meshnameaux=1:length(meshFile_all)
    meshFile =   meshFile_all{meshnameaux};   

%     load(strcat(patpath,"mesh\MeshFace_",meshFile,".mat"));

    
    
    if contains(meshFile,'FECelem');simpath_aux = 'Elem'; 
    elseif contains(meshFile,'FECsurf');simpath_aux = 'Surf'; 
    elseif contains(meshFile,'FECini');simpath_aux = 'Ini'; 
    else 
        print('Error in rootsflie units');
    end
    
    simpath=strcat(simpathorig,simpath_aux,'\');
    
    
    cols = [1 2 7 8 9 10 11 12];
    names = { 'I','II','V1','V2','V3','V4','V5','V6' };
    figure_generalECG=figure('Name','ECG','Position',[603.4    41.8    500    1000]);
    fig_generalECG=tiledlayout(figure_generalECG,length(cols),1,'TileSpacing','Compact','Padding','Compact');
    fig_generalECG.TileSpacing='compact';
    aux_generalECG=cell(length(cols),1);
    for j=1:length(cols)
        aux_generalECG{j}=nexttile(fig_generalECG,j);
        title( aux_generalECG{j},names{j} );
    end
    %     
    
%     figure_generalAT=figure('Name','AT','Position',[603.4    41.8    1000    1000]);
%     fig_generalAT=tiledlayout(figure_generalAT,ceil(length(rootsFileName_all)/2),2,'TileSpacing','Compact','Padding','Compact');
%     fig_generalAT.TileSpacing='compact';
%     aux_generalAT=cell(length(rootsFileName_all),1);
%     for j=1:length(rootsFileName_all)
%         aux_generalAT{j}=nexttile(fig_generalAT,j);
% %         title( aux_generalAT{j},rootsFileName_all{j} );
%     end
    
    
    
    % rootsFileName  = 'raices4_um';
    for i=1:length(rootsFileName_all)
        rootsFileName =   rootsFileName_all{i};   
        rootsFilePath  = strcat(patpath,rootsFileName,FEC_endname,'.txt');   % una fila "x y z" por raiz (cm). Acepta espacios, comas y comentarios '#'
        
        if contains(rootsFilePath,'um');rootsFile_units = 'um'; 
        elseif contains(rootsFilePath,'mm');rootsFile_units = 'mm'; 
        elseif contains(rootsFilePath,'cm');rootsFile_units = 'cm'; 
        else 
            print('Error in rootsflie units');
        end
        
        % Read AT file
%         inputATFile=strcat(simpath,"AT_",meshFile,"_",rootsFileName,FEC_endname,".mat");
%         load(inputATFile)
    
        %Read ECG file
        inputECGFile=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,FEC_endname,".txt");
        pECGin=load(inputECGFile);
    
        if checkWithLoop
            inputECGFileLoop=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,FEC_endname,"_loop.txt");
            pECGinLoop=load(inputECGFileLoop);
        end
    
        for k = 1:length(cols)
            plot( aux_generalECG{k}, pECGin(cols(k),:)/max(abs(pECGin(cols(k),:))),'-*' ,'DisplayName',rootsFileName);  hold(aux_generalECG{k},"on")
            title( aux_generalECG{k},names{k} );
            
    %         plot( aux_general{j}, T , pECGloop(:,cols(k)) ); title( names{k} );
        end
        
%         patch(aux_generalAT{i},'vertices',Points,'faces',Faces,'edgecolor','none','facecolor','interp','cdata',AT); hold on
%         colorbar(aux_generalAT{i})
%         clim(aux_generalAT{i},[0 90])
%         title( aux_generalAT{i},strcat(rootsFileName_all{i}," \newline MaxAT=", num2str(max(AT))));
       
    end

%     names = { 'I','II','V1','V2','V3','V4','V5','V6' };
%     pECGLabels = [ "I" , "II" , "III" , "aVR" , "aVL" , "aVF" , "V1" , "V2" , "V3" , "V4" , "V5" , "V6" ];

    for k = 1:length(cols)
        plot( aux_generalECG{k}, PSD_dt20_ana(cols(k),1:lastime)/max(abs(PSD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','PSD_dt20-ana');  hold(aux_generalECG{k},"on")
        plot( aux_generalECG{k}, PSD_dt20_ecg(cols(k),1:lastime)/max(abs(PSD_dt20_ecg(cols(k),1:lastime))) ,'DisplayName','PSD_dt20-ecg');  hold(aux_generalECG{k},"on")
        plot( aux_generalECG{k}, MD_dt20_ana_extracoarse(cols(k),1:lastime)/max(abs(MD_dt20_ana_extracoarse(cols(k),1:lastime))) ,'DisplayName','MD_dt20_extracoarse-ana');  hold(aux_generalECG{k},"on")
        plot( aux_generalECG{k}, BD_dt20_ana(cols(k),1:lastime)/max(abs(BD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','BD_dt20-ana');  hold(aux_generalECG{k},"on")
        plot( aux_generalECG{k}, BD_dt20_ecg(cols(k),1:lastime)/max(abs(BD_dt20_ecg(cols(k),1:lastime))) ,'DisplayName','BD_dt20-ecg');  hold(aux_generalECG{k},"on")
        plot( aux_generalECG{k}, BD_dt20_ana_coarse(cols(k),1:lastime)/max(abs(BD_dt20_ana_coarse(cols(k),1:lastime))) ,'DisplayName','BD_dt20_coarse-ana');  hold(aux_generalECG{k},"on")
        plot( aux_generalECG{k}, BD_dt20_ecg_coarse(cols(k),1:lastime)/max(abs(BD_dt20_ecg_coarse(cols(k),1:lastime))) ,'DisplayName','BD_dt20_coarse-ecg');  hold(aux_generalECG{k},"on")

%         plot( aux_generalECG{k}, MD_dt20_ana(cols(k),1:lastime)/max(abs(MD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','MD_dt20_extracoarse-ana');  hold(aux_generalECG{k},"on")
%         title( aux_generalECG{k},names{k} );
        
%         plot( aux_general{j}, T , pECGloop(:,cols(k)) ); title( names{k} );
    end
    
    %
    legend(aux_generalECG{3},'Location','bestoutside')
    outputECG=strcat(simpath,"ECG_",meshFile,FEC_endname,"_electrodescompMine.jpg");
    exportgraphics(figure_generalECG,outputECG,'Resolution',1000)
    
%     outputAT=strcat(simpath,"AT_",meshFile,FEC_endname,"_electrodescomp.jpg");
%     exportgraphics(figure_generalAT,outputAT,'Resolution',1000)
    
    close all

end

%% Compare electrodes V6
%Tet mesh



for meshnameaux=1:length(meshFile_all)
    meshFile =   meshFile_all{meshnameaux};   

%     load(strcat(patpath,"mesh\MeshFace_",meshFile,".mat"));

    
    
    if contains(meshFile,'FECelem');simpath_aux = 'Elem'; 
    elseif contains(meshFile,'FECsurf');simpath_aux = 'Surf'; 
    elseif contains(meshFile,'FECini');simpath_aux = 'Ini'; 
    else 
        print('Error in rootsflie units');
    end
    
    simpath=strcat(simpathorig,simpath_aux,'\');
    
    
    cols  = 12;
    names = { 'V6' };
    figure_generalECG=figure('Name','ECG','Position',[603.4    41.8    1000    1000]);
    fig_generalECG=tiledlayout(figure_generalECG,length(cols),1,'TileSpacing','Compact','Padding','Compact');
    fig_generalECG.TileSpacing='compact';
    aux_generalECG=cell(length(cols),1);
    for j=1:length(cols)
        aux_generalECG{j}=nexttile(fig_generalECG,j);
        title( aux_generalECG{j},names{j} );
    end
    %     
    
%     figure_generalAT=figure('Name','AT','Position',[603.4    41.8    1000    1000]);
%     fig_generalAT=tiledlayout(figure_generalAT,ceil(length(rootsFileName_all)/2),2,'TileSpacing','Compact','Padding','Compact');
%     fig_generalAT.TileSpacing='compact';
%     aux_generalAT=cell(length(rootsFileName_all),1);
%     for j=1:length(rootsFileName_all)
%         aux_generalAT{j}=nexttile(fig_generalAT,j);
% %         title( aux_generalAT{j},rootsFileName_all{j} );
%     end
    
    
    
    % rootsFileName  = 'raices4_um';
    for i=1:length(rootsFileName_all)
        rootsFileName =   rootsFileName_all{i};   
        rootsFilePath  = strcat(patpath,rootsFileName,FEC_endname,'.txt');   % una fila "x y z" por raiz (cm). Acepta espacios, comas y comentarios '#'
        
        if contains(rootsFilePath,'um');rootsFile_units = 'um'; 
        elseif contains(rootsFilePath,'mm');rootsFile_units = 'mm'; 
        elseif contains(rootsFilePath,'cm');rootsFile_units = 'cm'; 
        else 
            print('Error in rootsflie units');
        end
        
        % Read AT file
%         inputATFile=strcat(simpath,"AT_",meshFile,"_",rootsFileName,FEC_endname,".mat");
%         load(inputATFile)
    
        %Read ECG file
        inputECGFile=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,FEC_endname,".txt");
        pECGin=load(inputECGFile);
    
        if checkWithLoop
            inputECGFileLoop=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,FEC_endname,"_loop.txt");
            pECGinLoop=load(inputECGFileLoop);
        end
    
        for k = 1:length(cols)
            plot( aux_generalECG{k}, pECGin(cols(k),:)/max(abs(pECGin(cols(k),:))),'-*' ,'DisplayName',rootsFileName);  hold(aux_generalECG{k},"on")
            title( aux_generalECG{k},names{k} );
            
    %         plot( aux_general{j}, T , pECGloop(:,cols(k)) ); title( names{k} );
        end
        
%         patch(aux_generalAT{i},'vertices',Points,'faces',Faces,'edgecolor','none','facecolor','interp','cdata',AT); hold on
%         colorbar(aux_generalAT{i})
%         clim(aux_generalAT{i},[0 90])
%         title( aux_generalAT{i},strcat(rootsFileName_all{i}," \newline MaxAT=", num2str(max(AT))));
       
    end

%     names = { 'I','II','V1','V2','V3','V4','V5','V6' };
%     pECGLabels = [ "I" , "II" , "III" , "aVR" , "aVL" , "aVF" , "V1" , "V2" , "V3" , "V4" , "V5" , "V6" ];

    for k = 1:length(cols)
        plot( aux_generalECG{k}, PSD_dt20_ana(cols(k),1:lastime)/max(abs(PSD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','PSD_dt20-ana');  hold(aux_generalECG{k},"on")
        plot( aux_generalECG{k}, PSD_dt20_ecg(cols(k),1:lastime)/max(abs(PSD_dt20_ecg(cols(k),1:lastime))) ,'DisplayName','PSD_dt20-ecg');  hold(aux_generalECG{k},"on")
        plot( aux_generalECG{k}, MD_dt20_ana_extracoarse(cols(k),1:lastime)/max(abs(MD_dt20_ana_extracoarse(cols(k),1:lastime))) ,'DisplayName','MD_dt20_extracoarse-ana');  hold(aux_generalECG{k},"on")
        plot( aux_generalECG{k}, BD_dt20_ana(cols(k),1:lastime)/max(abs(BD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','BD_dt20-ana');  hold(aux_generalECG{k},"on")
        plot( aux_generalECG{k}, BD_dt20_ecg(cols(k),1:lastime)/max(abs(BD_dt20_ecg(cols(k),1:lastime))) ,'DisplayName','BD_dt20-ecg');  hold(aux_generalECG{k},"on")
        plot( aux_generalECG{k}, BD_dt20_ana_coarse(cols(k),1:lastime)/max(abs(BD_dt20_ana_coarse(cols(k),1:lastime))) ,'DisplayName','BD_dt20_coarse-ana');  hold(aux_generalECG{k},"on")
        plot( aux_generalECG{k}, BD_dt20_ecg_coarse(cols(k),1:lastime)/max(abs(BD_dt20_ecg_coarse(cols(k),1:lastime))) ,'DisplayName','BD_dt20_coarse-ecg');  hold(aux_generalECG{k},"on")

%         plot( aux_generalECG{k}, MD_dt20_ana(cols(k),1:lastime)/max(abs(MD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','MD_dt20-ana');  hold(aux_generalECG{k},"on")
%         title( aux_generalECG{k},names{k} );
        
%         plot( aux_general{j}, T , pECGloop(:,cols(k)) ); title( names{k} );
    end
    
    %
    legend(aux_generalECG{k},'Location','bestoutside')
    outputECG=strcat(simpath,"ECG_",meshFile,FEC_endname,"_electrodescompMineV6.jpg");
    exportgraphics(figure_generalECG,outputECG,'Resolution',1000)
    
%     outputAT=strcat(simpath,"AT_",meshFile,FEC_endname,"_electrodescomp.jpg");
%     exportgraphics(figure_generalAT,outputAT,'Resolution',1000)
    
    close all

end

%% %% Compare electrodes same plot
%Tet mesh

%Line mesh
% meshFile       = 'tetmesh_extracoarseFECini_cm';

cols = [1 2 7 8 9 10 11 12];
names = { 'I','II','V1','V2','V3','V4','V5','V6' };
figure_generalECG=figure('Name','ECG','Position',[603.4    41.8    500    1000]);
fig_generalECG=tiledlayout(figure_generalECG,length(cols),1,'TileSpacing','Compact','Padding','Compact');
fig_generalECG.TileSpacing='compact';
aux_generalECG=cell(length(cols),1);
for j=1:length(cols)
    aux_generalECG{j}=nexttile(fig_generalECG,j);
    title( aux_generalECG{j},names{j} );
end

for meshnameaux=1:length(meshFile_all)
    meshFile =   meshFile_all{meshnameaux};   

%     load(strcat(patpath,"mesh\MeshFace_",meshFile,".mat"));

    
    
    if contains(meshFile,'FECelem');simpath_aux = 'Elem'; 
    elseif contains(meshFile,'FECsurf');simpath_aux = 'Surf'; 
    elseif contains(meshFile,'FECini');simpath_aux = 'Ini'; 
    else 
        print('Error in rootsflie units');
    end
    
    simpath=strcat(simpathorig,simpath_aux,'\');
    
    
    
    %     
    
%     figure_generalAT=figure('Name','AT','Position',[603.4    41.8    1000    1000]);
%     fig_generalAT=tiledlayout(figure_generalAT,ceil(length(rootsFileName_all)/2),2,'TileSpacing','Compact','Padding','Compact');
%     fig_generalAT.TileSpacing='compact';
%     aux_generalAT=cell(length(rootsFileName_all),1);
%     for j=1:length(rootsFileName_all)
%         aux_generalAT{j}=nexttile(fig_generalAT,j);
% %         title( aux_generalAT{j},rootsFileName_all{j} );
%     end
    
    
    
    % rootsFileName  = 'raices4_um';
    for i=1:length(rootsFileName_all)
        rootsFileName =   rootsFileName_all{i};   
        rootsFilePath  = strcat(patpath,rootsFileName,FEC_endname,'.txt');   % una fila "x y z" por raiz (cm). Acepta espacios, comas y comentarios '#'
        
        if contains(rootsFilePath,'um');rootsFile_units = 'um'; 
        elseif contains(rootsFilePath,'mm');rootsFile_units = 'mm'; 
        elseif contains(rootsFilePath,'cm');rootsFile_units = 'cm'; 
        else 
            print('Error in rootsflie units');
        end
        
        % Read AT file
%         inputATFile=strcat(simpath,"AT_",meshFile,"_",rootsFileName,FEC_endname,".mat");
%         load(inputATFile)
    
        %Read ECG file
        inputECGFile=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,FEC_endname,".txt");
        pECGin=load(inputECGFile);
    
        if checkWithLoop
            inputECGFileLoop=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,FEC_endname,"_loop.txt");
            pECGinLoop=load(inputECGFileLoop);
        end
    
        for k = 1:length(cols)
            plot( aux_generalECG{k}, pECGin(cols(k),:)/max(abs(pECGin(cols(k),:))) ,'DisplayName',simpath_aux,'Marker','*');  hold(aux_generalECG{k},"on")
            title( aux_generalECG{k},names{k} );
            
    %         plot( aux_general{j}, T , pECGloop(:,cols(k)) ); title( names{k} );
        end
        
%         patch(aux_generalAT{i},'vertices',Points,'faces',Faces,'edgecolor','none','facecolor','interp','cdata',AT); hold on
%         colorbar(aux_generalAT{i})
%         clim(aux_generalAT{i},[0 90])
%         title( aux_generalAT{i},strcat(rootsFileName_all{i}," \newline MaxAT=", num2str(max(AT))));
       
    end

%     names = { 'I','II','V1','V2','V3','V4','V5','V6' };
%     pECGLabels = [ "I" , "II" , "III" , "aVR" , "aVL" , "aVF" , "V1" , "V2" , "V3" , "V4" , "V5" , "V6" ];

    

end

for k = 1:length(cols)
%     plot( aux_generalECG{k}, PSD_dt20_ana(cols(k),1:lastime)/max(abs(PSD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','PSD_dt20');  hold(aux_generalECG{k},"on")
%     plot( aux_generalECG{k}, MD_dt20_ana_extracoarse(cols(k),1:lastime)/max(abs(MD_dt20_ana_extracoarse(cols(k),1:lastime))) ,'DisplayName','MD_dt20_extracoarse');  hold(aux_generalECG{k},"on")
%     plot( aux_generalECG{k}, BD_dt20_ana(cols(k),1:lastime)/max(abs(BD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','BD_dt20');  hold(aux_generalECG{k},"on")
%     plot( aux_generalECG{k}, BD_dt20_ana_coarse(cols(k),1:lastime)/max(abs(BD_dt20_ana_coarse(cols(k),1:lastime))) ,'DisplayName','BD_dt20_coarse');  hold(aux_generalECG{k},"on")


    plot( aux_generalECG{k}, PSD_dt20_ana(cols(k),1:lastime)/max(abs(PSD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','PSD_dt20-ana');  hold(aux_generalECG{k},"on")
    plot( aux_generalECG{k}, PSD_dt20_ecg(cols(k),1:lastime)/max(abs(PSD_dt20_ecg(cols(k),1:lastime))) ,'DisplayName','PSD_dt20-ecg');  hold(aux_generalECG{k},"on")
    plot( aux_generalECG{k}, MD_dt20_ana_extracoarse(cols(k),1:lastime)/max(abs(MD_dt20_ana_extracoarse(cols(k),1:lastime))) ,'DisplayName','MD_dt20_extracoarse-ana');  hold(aux_generalECG{k},"on")
    plot( aux_generalECG{k}, BD_dt20_ana(cols(k),1:lastime)/max(abs(BD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','BD_dt20-ana');  hold(aux_generalECG{k},"on")
    plot( aux_generalECG{k}, BD_dt20_ecg(cols(k),1:lastime)/max(abs(BD_dt20_ecg(cols(k),1:lastime))) ,'DisplayName','BD_dt20-ecg');  hold(aux_generalECG{k},"on")
    plot( aux_generalECG{k}, BD_dt20_ana_coarse(cols(k),1:lastime)/max(abs(BD_dt20_ana_coarse(cols(k),1:lastime))) ,'DisplayName','BD_dt20_coarse-ana');  hold(aux_generalECG{k},"on")
    plot( aux_generalECG{k}, BD_dt20_ecg_coarse(cols(k),1:lastime)/max(abs(BD_dt20_ecg_coarse(cols(k),1:lastime))) ,'DisplayName','BD_dt20_coarse-ecg');  hold(aux_generalECG{k},"on")

%     plot( aux_generalECG{k}, MD_dt20_ana(cols(k),1:lastime)/max(abs(MD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','MD_dt20-ana');  hold(aux_generalECG{k},"on")
    
%         title( aux_generalECG{k},names{k} );
    
%         plot( aux_general{j}, T , pECGloop(:,cols(k)) ); title( names{k} );
end

%
legend(aux_generalECG{3},'Location','bestoutside')
outputECG=strcat(simpathorig,"ECG_",meshFile,FEC_endname,"_electrodescompMine_together.jpg");
exportgraphics(figure_generalECG,outputECG,'Resolution',1000)

%     outputAT=strcat(simpath,"AT_",meshFile,FEC_endname,"_electrodescomp.jpg");
%     exportgraphics(figure_generalAT,outputAT,'Resolution',1000)

close all


%% %% Compare electrodes same plot  v6
%Tet mesh

%Line mesh
% meshFile       = 'tetmesh_extracoarseFECini_cm';

cols = 12;
names = {'V6' };
figure_generalECG=figure('Name','ECG','Position',[603.4    41.8    1000    1000]);
fig_generalECG=tiledlayout(figure_generalECG,length(cols),1,'TileSpacing','Compact','Padding','Compact');
fig_generalECG.TileSpacing='compact';
aux_generalECG=cell(length(cols),1);
for j=1:length(cols)
    aux_generalECG{j}=nexttile(fig_generalECG,j);
    title( aux_generalECG{j},names{j} );
end

for meshnameaux=1:length(meshFile_all)
    meshFile =   meshFile_all{meshnameaux};   

%     load(strcat(patpath,"mesh\MeshFace_",meshFile,".mat"));

    
    
    if contains(meshFile,'FECelem');simpath_aux = 'Elem'; 
    elseif contains(meshFile,'FECsurf');simpath_aux = 'Surf'; 
    elseif contains(meshFile,'FECini');simpath_aux = 'Ini'; 
    else 
        print('Error in rootsflie units');
    end
    
    simpath=strcat(simpathorig,simpath_aux,'\');
    
    
    
    %     
    
%     figure_generalAT=figure('Name','AT','Position',[603.4    41.8    1000    1000]);
%     fig_generalAT=tiledlayout(figure_generalAT,ceil(length(rootsFileName_all)/2),2,'TileSpacing','Compact','Padding','Compact');
%     fig_generalAT.TileSpacing='compact';
%     aux_generalAT=cell(length(rootsFileName_all),1);
%     for j=1:length(rootsFileName_all)
%         aux_generalAT{j}=nexttile(fig_generalAT,j);
% %         title( aux_generalAT{j},rootsFileName_all{j} );
%     end
    
    
    
    % rootsFileName  = 'raices4_um';
    for i=1:length(rootsFileName_all)
        rootsFileName =   rootsFileName_all{i};   
        rootsFilePath  = strcat(patpath,rootsFileName,FEC_endname,'.txt');   % una fila "x y z" por raiz (cm). Acepta espacios, comas y comentarios '#'
        
        if contains(rootsFilePath,'um');rootsFile_units = 'um'; 
        elseif contains(rootsFilePath,'mm');rootsFile_units = 'mm'; 
        elseif contains(rootsFilePath,'cm');rootsFile_units = 'cm'; 
        else 
            print('Error in rootsflie units');
        end
        
        % Read AT file
%         inputATFile=strcat(simpath,"AT_",meshFile,"_",rootsFileName,FEC_endname,".mat");
%         load(inputATFile)
    
        %Read ECG file
        inputECGFile=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,FEC_endname,".txt");
        pECGin=load(inputECGFile);
    
        if checkWithLoop
            inputECGFileLoop=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,FEC_endname,"_loop.txt");
            pECGinLoop=load(inputECGFileLoop);
        end
    
        for k = 1:length(cols)
            plot( aux_generalECG{k}, pECGin(cols(k),:)/max(abs(pECGin(cols(k),:))) ,'DisplayName',simpath_aux,'Marker','*');  hold(aux_generalECG{k},"on")
            title( aux_generalECG{k},names{k} );
            
    %         plot( aux_general{j}, T , pECGloop(:,cols(k)) ); title( names{k} );
        end
        
%         patch(aux_generalAT{i},'vertices',Points,'faces',Faces,'edgecolor','none','facecolor','interp','cdata',AT); hold on
%         colorbar(aux_generalAT{i})
%         clim(aux_generalAT{i},[0 90])
%         title( aux_generalAT{i},strcat(rootsFileName_all{i}," \newline MaxAT=", num2str(max(AT))));
       
    end

%     names = { 'I','II','V1','V2','V3','V4','V5','V6' };
%     pECGLabels = [ "I" , "II" , "III" , "aVR" , "aVL" , "aVF" , "V1" , "V2" , "V3" , "V4" , "V5" , "V6" ];

    

end

for k = 1:length(cols)
%     plot( aux_generalECG{k}, PSD_dt20_ana(cols(k),1:lastime)/max(abs(PSD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','PSD_dt20');  hold(aux_generalECG{k},"on")
%     plot( aux_generalECG{k}, MD_dt20_ana_extracoarse(cols(k),1:lastime)/max(abs(MD_dt20_ana_extracoarse(cols(k),1:lastime))) ,'DisplayName','MD_dt20_extracoarse');  hold(aux_generalECG{k},"on")
%     plot( aux_generalECG{k}, BD_dt20_ana(cols(k),1:lastime)/max(abs(BD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','BD_dt20');  hold(aux_generalECG{k},"on")
%     plot( aux_generalECG{k}, BD_dt20_ana_coarse(cols(k),1:lastime)/max(abs(BD_dt20_ana_coarse(cols(k),1:lastime))) ,'DisplayName','BD_dt20_coarse');  hold(aux_generalECG{k},"on")


    plot( aux_generalECG{k}, PSD_dt20_ana(cols(k),1:lastime)/max(abs(PSD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','PSD_dt20-ana');  hold(aux_generalECG{k},"on")
    plot( aux_generalECG{k}, PSD_dt20_ecg(cols(k),1:lastime)/max(abs(PSD_dt20_ecg(cols(k),1:lastime))) ,'DisplayName','PSD_dt20-ecg');  hold(aux_generalECG{k},"on")
    plot( aux_generalECG{k}, MD_dt20_ana_extracoarse(cols(k),1:lastime)/max(abs(MD_dt20_ana_extracoarse(cols(k),1:lastime))) ,'DisplayName','MD_dt20_extracoarse-ana');  hold(aux_generalECG{k},"on")
    plot( aux_generalECG{k}, BD_dt20_ana(cols(k),1:lastime)/max(abs(BD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','BD_dt20-ana');  hold(aux_generalECG{k},"on")
    plot( aux_generalECG{k}, BD_dt20_ecg(cols(k),1:lastime)/max(abs(BD_dt20_ecg(cols(k),1:lastime))) ,'DisplayName','BD_dt20-ecg');  hold(aux_generalECG{k},"on")
    plot( aux_generalECG{k}, BD_dt20_ana_coarse(cols(k),1:lastime)/max(abs(BD_dt20_ana_coarse(cols(k),1:lastime))) ,'DisplayName','BD_dt20_coarse-ana');  hold(aux_generalECG{k},"on")
    plot( aux_generalECG{k}, BD_dt20_ecg_coarse(cols(k),1:lastime)/max(abs(BD_dt20_ecg_coarse(cols(k),1:lastime))) ,'DisplayName','BD_dt20_coarse-ecg');  hold(aux_generalECG{k},"on")

%     plot( aux_generalECG{k}, MD_dt20_ana(cols(k),1:lastime)/max(abs(MD_dt20_ana(cols(k),1:lastime))) ,'DisplayName','MD_dt20-ana');  hold(aux_generalECG{k},"on")
    
    
%         title( aux_generalECG{k},names{k} );
    
%         plot( aux_general{j}, T , pECGloop(:,cols(k)) ); title( names{k} );
end

%
legend(aux_generalECG{k},'Location','bestoutside')
outputECG=strcat(simpathorig,"ECG_",meshFile,FEC_endname,"_electrodescompMine_togetherV6.jpg");
exportgraphics(figure_generalECG,outputECG,'Resolution',1000)

%     outputAT=strcat(simpath,"AT_",meshFile,FEC_endname,"_electrodescomp.jpg");
%     exportgraphics(figure_generalAT,outputAT,'Resolution',1000)

close all


%% Compare layers, ecg and at maps
%Tet mesh

%Line mesh
% meshFile       = 'tetmesh_extracoarseFECini_cm';

for i=1:length(rootsFileName_all)
    rootsFileName =   rootsFileName_all{i};   
    rootsFilePath  = strcat(patpath,rootsFileName,'.txt');   % una fila "x y z" por raiz (cm). Acepta espacios, comas y comentarios '#'
    
    if contains(rootsFilePath,'um');rootsFile_units = 'um'; 
    elseif contains(rootsFilePath,'mm');rootsFile_units = 'mm'; 
    elseif contains(rootsFilePath,'cm');rootsFile_units = 'cm'; 
    else 
        print('Error in rootsflie units');
    end

    
    cols = [1 2 7 8 9 10 11 12];
    names = { 'I','II','V1','V2','V3','V4','V5','V6' };
    figure_generalECG=figure('Name','ECG','Position',[603.4    41.8    500    1000]);
    fig_generalECG=tiledlayout(figure_generalECG,length(cols),1,'TileSpacing','Compact','Padding','Compact');
    fig_generalECG.TileSpacing='compact';
    aux_generalECG=cell(length(cols),1);
    for j=1:length(cols)
        aux_generalECG{j}=nexttile(fig_generalECG,j);
        title( aux_generalECG{j},names{j} );
    end
    %     
    
    figure_generalAT=figure('Name','AT','Position',[603.4    41.8    1000    1000]);
    fig_generalAT=tiledlayout(figure_generalAT,ceil(length(meshFile_all)/2),2,'TileSpacing','Compact','Padding','Compact');
    fig_generalAT.TileSpacing='compact';
    aux_generalAT=cell(length(meshFile_all),1);
    for j=1:length(meshFile_all)
        aux_generalAT{j}=nexttile(fig_generalAT,j);
%         title( aux_generalAT{j},meshFile_all{j} );
    end
    
    
    
    % rootsFileName  = 'raices4_um';
    for meshnameaux=1:length(meshFile_all)
        meshFile =   meshFile_all{meshnameaux};   
    
        load(strcat(patpath,"mesh\MeshFace_",meshFile,".mat"));
        
        
        if contains(meshFile,'FECelem');simpath_aux = 'Elem'; 
        elseif contains(meshFile,'FECsurf');simpath_aux = 'Surf'; 
        elseif contains(meshFile,'FECini');simpath_aux = 'Ini'; 
        else 
            print('Error in rootsflie units');
        end
        
        simpath=strcat(simpathorig,simpath_aux,'\');
        
        % Read AT file
        inputATFile=strcat(simpath,"ATMap_",meshFile,"_",rootsFileName,".mat");
        load(inputATFile)
    
        %Read ECG file
        inputECGFile=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,".txt");
        pECGin=load(inputECGFile);
    
        if checkWithLoop
            inputECGFileLoop=strcat(simpath,"ECG_",meshFile,"_",rootsFileName,"_loop.txt");
            pECGinLoop=load(inputECGFileLoop);
        end
    
        for k = 1:length(cols)
            plot( aux_generalECG{k}, pECGin(cols(k),:) ,'DisplayName',simpath_aux);  hold(aux_generalECG{k},"on")
            title( aux_generalECG{k},names{k} );
            
    %         plot( aux_general{j}, T , pECGloop(:,cols(k)) ); title( names{k} );
        end
        
        patch(aux_generalAT{meshnameaux},'vertices',Points,'faces',Faces,'edgecolor','none','facecolor','interp','cdata',AT_map); hold on
        colorbar(aux_generalAT{meshnameaux})
        clim(aux_generalAT{meshnameaux},[0 90])
        title( aux_generalAT{meshnameaux},strcat(meshFile_all{meshnameaux}," \newline MaxAT=", num2str(max(AT_map))));
       
       
    end
    
    %
    legend(aux_generalECG{k})
    outputECG=strcat(simpathorig,"ECG_",rootsFileName,"_meshcomp.jpg");
    exportgraphics(figure_generalECG,outputECG,'Resolution',1000)
    
    outputAT=strcat(simpathorig,"AT_",rootsFileName,"_meshcomp.jpg");
    exportgraphics(figure_generalAT,outputAT,'Resolution',1000)
    
    close all

end

