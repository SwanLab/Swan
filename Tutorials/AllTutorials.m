run('Tutorial00_1_Mesh.mlx');
Tutorial00_2_Remeshing();

% Tutorial01_FEMThermal  -- PENDING

run('Tutorial02_FEMElasticity.mlx');
Tutorial02FEMElasticity();
Tutorial02p2FEMElasticityMicro();
Tutorial02p2FEMElasticityMicro3D();
Tutorial02p3ElasticityAMG();

run('Tutorial03_LevelSet.mlx');
run('Tutorial03p2_UnfittedMeshFunction.mlx');

run('Tutorial04_Filters.mlx');

Tutorial05_1_TopOpt2DDensityMacroMMA();
Tutorial05_2_TopOpt2DDensityMacroNullSpace();
Tutorial05_3_TopOpt2DLevelSetMacroNullSpace();
Tutorial05_4_TopOpt2DLevelSetPerimeter();
Tutorial05_5_TopOpt2DLevelSetInfillNullSpace();
Tutorial05_6_TopOpt2DLevelSetMacroGlobalLengthControl();
Tutorial05_7_TopOptDensityMacroGiD();
Tutorial05_8_TopOpt3DDensityMacroMMA();
Tutorial05_9_TopOpt2DDensityMicroNullSpace();
Tutorial05_10_TopOptDensityBoundFormulationMacro();
%TopOptViaHomogenizationTutorial(); % ALEX
Tutorial05_11_TopOpt3DDensityMacroPython();
Tutorial05_12_TopOpt2DDensityNonDesignableDomain();
Tutorial05_13_TopOpt2DLevelSetNonDesignableDomain();
Tutorial05_14_TopOpt2DLevelSetConnectivity();
Tutorial05_15_TopOpt2DLevelSetConnectivityDilation();
Tutorial05_16_TopOpt2DDensityGripper();
Tutorial05_17_TopOpt2DLevelSetInverter();
Tutorial05_18_TopOpt2DDensityFlexures();
Tutorial05_19_TopOpt2DLevelSetFlexures();
Tutorial05_20_TopOpt2DDensity_MultiDofDeformableMirror();

% Tutorial06_ShapeOptimization -- PENDING

Tutorial07_1_PhaseFieldProblemAnalytical();
Tutorial07_2_PhaseFieldProblemHomogenized();
Tutorial07_3_PhaseFieldHomogenization();

Tutorial08_ContinuumDamage();

run('Tutorial09_1_Projectors.mlx');
run('Tutorial09_2_ProjectorsQuadrilaterals.mlx');

run('Tutorial10_AcademicProblem.mlx');

Tutorial11Monitoring();

% Tutorial12_Dehomogenization -- PENDING

Tutorial13_Hyperelasticity();

NullSpaceVerification();

verification_jacobian();
testGenDB();
OptimizeEllipseTutorial();
OptimizeSuperformTutorial();

% Tutorial14- EIFEM Preconditioning
Tutorial14_1_EIFEMpreconditioner2D
Tutorial14_2_EIFEM_DIpreconditioner2D
Tutorial14_3_EIFEMpreconditioner3D
Tutorial14_4_EIFEMparametrization
Tutorial14_5_EIFEMparametricPreconditioner
Tutorial14_parametricMeshJoiner2D


% Tutorial15 - Offline Preconditioning Data
Tutorial15_1_EIFEMfromDataPourous2D
Tutorial15_2_EIFEMfromDataAuxetic2D
Tutorial15_3_EIFEMfromDataPourous3D
Tutorial15_4_EIFEMfromDataAuxetic3D
Tutorial15_5_NNparametrization_1Param
Tutorial15_6_NNparametrization_2Param
Tutorial15_7_EIFEM_NNpreconditioner

close all;

% Output:
clear;
close all;
clc;
fprintf('Congratulations, all tutorials are working!');
fprintf('\n');