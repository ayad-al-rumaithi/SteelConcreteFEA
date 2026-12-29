% Concrete Tension Test
%
% 1. Dimensions: 200 x 200 x 200 mm cube.
% 2. Mesh: Eight-node brick elements (5 x 5 x 5 divisions); 5% reduction in transverse
%    dimensions near mid-height.
% 3. Materials: Concrete (damage plasticity model).
% 4. Boundary conditions: Bottom face fixed axially; top face axially prescribed; minimal
%    lateral restraints at the bottom.
% 5. Loading: Top-face upward displacement up to 0.15 mm.
% 6. Control method: Displacement control.
%
% Units: N, mm, MPa.

clearvars; clc; close all;

% Input
%----------------------------
B=200;    % Width
H=200;    % Height
L=200;    % Length
Nx=5;     % Segments in x-direction
Ny=5;     % Segments in y-direction
Nz=5;     % Segments in z-direction

Material=cell(1,1);
Material{1}.Name='Concrete';                   % Material name
Material{1}.Type='Damage Plasticity Model';    % Constitutive model
Material{1}.E=30000;                           % Elastic modulus
Material{1}.v=0.2;                             % Poisson's ratio

% Plasticity parameters
Material{1}.psi=35;          % Dilation angle (degrees)
Material{1}.ecc=0.1;         % Flow-potential eccentricity
Material{1}.Kc=2/3;          % Tensile/compressive meridian stress ratio
Material{1}.rb0_rc0=1.16;    % Biaxial/uniaxial compressive strength ratio

% Cracking displacement and tensile stress
Material{1}.Tension_Stress_Displacement=[
    0           3.33000
    0.03723724  0.66600
    0.18544157  0.00333
];

% Cracking displacement and tensile damage
Material{1}.Tension_Damage_Displacement=[
    0           0
    0.03723724  0.60
    0.18544157  0.99
];

% Compressive inelastic strain and stress
Material{1}.Compression_Stress=[
    0           11.600
    0.000100    17.400
    0.000300    23.200
    0.000600    27.550
    0.00103333  29.000
    0.001500    27.550
    0.002000    23.200
    0.003000    14.500
    0.004000     7.250
    0.006000     2.900
    0.010000     0.290
];

% Compressive inelastic strain and damage
Material{1}.Compression_Damage=[
    0           0
    0.000100    0
    0.000300    0
    0.000600    0
    0.00103333  0
    0.001500    0.05
    0.002000    0.15
    0.003000    0.35
    0.004000    0.55
    0.006000    0.75
    0.010000    0.90
];

Displacement_Prescribed=0.001*[1:1:30 35:5:150];    % Prescribed displacement history

Analysis_Options.Iteration_Method='Newton-Raphson';    % Iteration method
Analysis_Options.Max_Iterations=10;                    % Maximum iterations
Analysis_Options.Force_Tolerance=100;                  % Force tolerance
Analysis_Options.Disp_Tolerance=0;                     % Displacement tolerance
Analysis_Options.Diverge_Tolerance=20;                 % Maximum consecutive residual increases
Analysis_Options.Line_Search_Used=1;                   % Enable line search
Analysis_Options.Line_Search_In_Iter_0=0;              % Line search in predictor iteration
Analysis_Options.Tolerance_Relative=0;                 % 1: relative; 0: absolute

Analysis_Options.Line_Search_Options.x_min=0.01;     % Minimum line-search factor
Analysis_Options.Line_Search_Options.x_max=10;       % Maximum line-search factor
Analysis_Options.Line_Search_Options.beta=0.8;       % Line-search convergence tolerance
Analysis_Options.Line_Search_Options.Max_Iter=10;    % Maximum line-search iterations

Max_Step_Divisions=3;    % Maximum step divisions

Mag_Factor=100;    % Deformation magnification factor

% Mesh Generation
%----------------------------
z=[0 L];
dx=B/Nx;
dy=H/Ny;
dz=L/Nz;

[Nodes_2D, Quadrilaterals]=Rectangle_Mesh([-B/2:dx:B/2],[-H/2:dy:H/2]);

[Nodes_3D,Bricks] = Mesh2D_to_Mesh3D(Nodes_2D,Quadrilaterals,z(1):dz:z(2));

% Geometric imperfection to promote crack localization
Mask_Reduced_Section=abs(Nodes_3D(:,3)-mean(z))<=dz/2+1e-8;
Nodes_3D(Mask_Reduced_Section,1:2)=0.95*Nodes_3D(Mask_Reduced_Section,1:2);

% Boundary Conditions and Node Selection
%----------------------------
% Top axial constraints
[DOFs_x_Top, DOFs_y_Top, DOFs_z_Top, Nodes_Top]=find_DOF_from_Nodes(Nodes_3D,[],[],z(2));
N_Nodes_Top=length(DOFs_y_Top);
for i=1:1:N_Nodes_Top
    Constraint{i}.DOF=DOFs_z_Top(i);    Constraint{i}.U=0;
end

% Bottom axial constraints
[DOFs_x_Bottom, DOFs_y_Bottom, DOFs_z_Bottom, Nodes_Bottom]=find_DOF_from_Nodes(Nodes_3D,[],[],z(1));
N_Nodes_Bottom=length(DOFs_y_Bottom);
for i=1:1:N_Nodes_Bottom
    Constraint{N_Nodes_Top+i}.DOF=DOFs_z_Bottom(i);    Constraint{N_Nodes_Top+i}.U=0;
end

% Bottom horizontal constraints (x and y)
[DOF_x_Bottom_PosX, DOF_y_Bottom_PosX, DOF_z_Bottom_PosX, Node_Bottom_PosX]=find_DOF_from_Nodes(Nodes_3D,B/2,H/2,z(1));
Constraint{N_Nodes_Top+N_Nodes_Bottom+1}.DOF=DOF_x_Bottom_PosX;    Constraint{N_Nodes_Top+N_Nodes_Bottom+1}.U=0;
Constraint{N_Nodes_Top+N_Nodes_Bottom+2}.DOF=DOF_y_Bottom_PosX;    Constraint{N_Nodes_Top+N_Nodes_Bottom+2}.U=0;

% Bottom horizontal constraint (y)
[DOF_x_Bottom_NegX, DOF_y_Bottom_NegX, DOF_z_Bottom_NegX, Node_Bottom_NegX]=find_DOF_from_Nodes(Nodes_3D,-B/2,H/2,z(1));
Constraint{N_Nodes_Top+N_Nodes_Bottom+3}.DOF=DOF_y_Bottom_NegX;    Constraint{N_Nodes_Top+N_Nodes_Bottom+3}.U=0;

% Model Definition
%----------------------------
Model.Node=cell(1,size(Nodes_3D,1));
for i=1:1:size(Nodes_3D,1)
    Model.Node{i}.x=Nodes_3D(i,1);
    Model.Node{i}.y=Nodes_3D(i,2);
    Model.Node{i}.z=Nodes_3D(i,3);

    Model.Node{i}.DOFx=3*i-2;
    Model.Node{i}.DOFy=3*i-1;
    Model.Node{i}.DOFz=3*i;
end

Model.Element=cell(1,size(Bricks,1));
for i=1:1:size(Bricks,1)
    Model.Element{i}.Nodes=Bricks(i,:);

    Model.Element{i}.Type='brick8';      % Element type
    Model.Element{i}.No_Int_Points=8;    % Number of integration points
    Model.Element{i}.Material=1;         % Material index
end

Model.Material=Material;
Model.Constraint=Constraint;

% Model Initialization
%----------------------------
Model=Model_Initialize(Model);

% Loading Steps
%----------------------------
U_s=zeros(N_Nodes_Top+N_Nodes_Bottom+3,1);

Loading_Steps=cell(1,length(Displacement_Prescribed));
for i=1:1:length(Displacement_Prescribed)
    U_s(1:1:N_Nodes_Top)=Displacement_Prescribed(i);

    Loading_Steps{i}.Force=[];
    Loading_Steps{i}.U_s=U_s;
end

% Solver
%----------------------------
Job=Run_Job(Model,Loading_Steps,Analysis_Options,Max_Step_Divisions);

% Plot Results
%----------------------------
Plot_Results(Job{end}.Model,Mag_Factor,3,1);
title('Normal Strain \epsilon_{zz}');

Plot_Results(Job{end}.Model,Mag_Factor,9,1);
title('Normal Stress \sigma_{zz} (MPa)');

Plot_Results(Job{end}.Model,Mag_Factor,13,1);
title('Plastic Internal Variable');

Plot_Results(Job{end}.Model,Mag_Factor,18,1);
title('Tensile Damage');

Plot_Results(Job{end}.Model,Mag_Factor,19,1);
title('Compressive Damage');

Reaction=zeros(1,length(Job));
Displacement=zeros(1,length(Job));
Convergence=zeros(1,length(Job));
Force_Error=zeros(1,length(Job));
for i=1:1:length(Job)
    Reaction(i)=0;

    for j=1:1:N_Nodes_Top
        Reaction(i)=Reaction(i)+Job{i}.Model.Constraint{j}.F;
    end

    Displacement(i)=Job{i}.Model.Constraint{1}.U;
    Convergence(i)=Job{i}.Model.Analysis_Status.Convergance;
    Force_Error(i)=Job{i}.Model.Analysis_Status.e_F;
end

figure;

plot([0 Displacement],[0 Reaction],'-',Displacement(Convergence==0),Reaction(Convergence==0),'*r',...
                                   Displacement(Convergence==1),Reaction(Convergence==1),'*b');
xlabel('Axial Displacement (mm)');
ylabel('Load (N)');
