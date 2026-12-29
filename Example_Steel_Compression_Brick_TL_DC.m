% Steel Column in Compression
%
% 1. Dimensions: 50 x 50 mm cross-section; 2000 mm length.
% 2. Mesh: Eight-node total Lagrangian brick elements (4 x 4 x 100 divisions); initial lateral
%    imperfection of up to 2 mm.
% 3. Materials: Steel (elastic-plastic model).
% 4. Boundary conditions: Both end faces restrained laterally; bottom face fixed axially; top
%    face axially prescribed.
% 5. Loading: Top-face downward displacement up to 20 mm.
% 6. Control method: Displacement control.
%
% Units: N, mm, MPa.

clearvars; clc; close all;

% Input
%----------------------------
B=50;      % Width
H=50;      % Height
L=2000;    % Length
Nx=4;      % Segments in x-direction
Ny=4;      % Segments in y-direction
Nz=100;    % Segments in z-direction

Material=cell(1,1);
Material{1}.Name='Steel';                    % Material name
Material{1}.Type='Elastic Plastic Model';    % Constitutive model
Material{1}.E=200000;                        % Elastic modulus
Material{1}.v=0.3;                           % Poisson's ratio
% Equivalent plastic strain and yield stress
Material{1}.Yield_Stress=[0 400;0.2 440];                       %Plastic strain and yield stress

Displacement_Prescribed=-[0.2:0.2:10]*L/1000;    % Prescribed displacement history

Analysis_Options.Iteration_Method='Newton-Raphson';    % Iteration method
Analysis_Options.Max_Iterations=10;                    % Maximum iterations
Analysis_Options.Force_Tolerance=10000;                % Force tolerance
Analysis_Options.Disp_Tolerance=0;                     % Displacement tolerance
Analysis_Options.Diverge_Tolerance=20;                 % Maximum consecutive residual increases
Analysis_Options.Line_Search_Used=1;                   % Enable line search
Analysis_Options.Line_Search_In_Iter_0=0;              % Line search in predictor iteration
Analysis_Options.Tolerance_Relative=0;                 % 1: relative; 0: absolute

Analysis_Options.Line_Search_Options.x_min=0.001;    % Minimum line-search factor
Analysis_Options.Line_Search_Options.x_max=10;       % Maximum line-search factor
Analysis_Options.Line_Search_Options.beta=0.8;       % Line-search convergence tolerance
Analysis_Options.Line_Search_Options.Max_Iter=10;    % Maximum line-search iterations

Max_Step_Divisions=3;    % Maximum step divisions

Mag_Factor=1;    % Deformation magnification factor

% Mesh Generation
%----------------------------
z=[0 L];
dx=B/Nx;
dy=H/Ny;
dz=L/Nz;

[Nodes_2D, Quadrilaterals]=Rectangle_Mesh([-B/2:dx:B/2],[-H/2:dy:H/2]);

[Nodes_3D,Bricks] = Mesh2D_to_Mesh3D(Nodes_2D,Quadrilaterals,z(1):dz:z(2));

Imperfection=1*(1-cos([0:Nz]*2*pi/Nz));    % Initial geometric imperfection profile
Imperfection=reshape(repmat(Imperfection,(Nx+1)*(Ny+1),1),(Nx+1)*(Ny+1)*(Nz+1),1);
Nodes_3D(:,1)=Nodes_3D(:,1)+Imperfection;    % Geometric imperfection

% Boundary Conditions and Node Selection
%----------------------------
% Top hinge constraints
[DOFs_x_Top, DOFs_y_Top, DOFs_z_Top, Nodes_Top]=find_DOF_from_Nodes(Nodes_3D,[],[],L);
N_Nodes_Top=length(DOFs_y_Top);
for i=1:1:N_Nodes_Top
    Constraint{3*i-2}.DOF=DOFs_x_Top(i);    Constraint{3*i-2}.U=0;
    Constraint{3*i-1}.DOF=DOFs_y_Top(i);    Constraint{3*i-1}.U=0;
    Constraint{3*i}.DOF=DOFs_z_Top(i);      Constraint{3*i}.U=0;
end

% Bottom hinge constraints
[DOFs_x_Bottom, DOFs_y_Bottom, DOFs_z_Bottom, Nodes_Bottom]=find_DOF_from_Nodes(Nodes_3D,[],[],0);
N_Nodes_Bottom=length(DOFs_y_Bottom);
for i=1:1:N_Nodes_Bottom
    Constraint{3*N_Nodes_Top+3*i-2}.DOF=DOFs_x_Bottom(i);    Constraint{3*N_Nodes_Top+3*i-2}.U=0;
    Constraint{3*N_Nodes_Top+3*i-1}.DOF=DOFs_y_Bottom(i);    Constraint{3*N_Nodes_Top+3*i-1}.U=0;
    Constraint{3*N_Nodes_Top+3*i}.DOF=DOFs_z_Bottom(i);      Constraint{3*N_Nodes_Top+3*i}.U=0;
end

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

    Model.Element{i}.Type='brick8 TL';    % Element type
    Model.Element{i}.No_Int_Points=8;     % Number of integration points
    Model.Element{i}.Material=1;          % Material index
end

Model.Material=Material;
Model.Constraint=Constraint;

% Model Initialization
%----------------------------
Model=Model_Initialize(Model);

% Loading Steps
%----------------------------
U_s=zeros(3*N_Nodes_Top+3*N_Nodes_Bottom,1);

Loading_Steps=cell(1,length(Displacement_Prescribed));
for i=1:1:length(Displacement_Prescribed)
    U_s(3:3:3*N_Nodes_Top)=Displacement_Prescribed(i);

    Loading_Steps{i}.Force=[];
    Loading_Steps{i}.U_s=U_s;
end

% Solver
%----------------------------
Job=Run_Job(Model,Loading_Steps,Analysis_Options,Max_Step_Divisions);

% Plot Results
%----------------------------
Plot_Results(Job{end}.Model,Mag_Factor,3,1);
title('Green-Lagrange Strain E_{zz}');

Plot_Results(Job{end}.Model,Mag_Factor,9,1);
title('Second Piola-Kirchhoff Stress S_{zz} (MPa)');

Plot_Results(Job{end}.Model,Mag_Factor,13,1);
title('Plastic Internal Variable');

% Axial displacement measurement nodes
[DOF_x_Gauge_Bottom, DOF_y_Gauge_Bottom, DOF_z_Gauge_Bottom, Node_Gauge_Bottom]=find_DOF_from_Nodes(Nodes_3D,0,0,0);
[DOF_x_Gauge_Top, DOF_y_Gauge_Top, DOF_z_Gauge_Top, Node_Gauge_Top]=find_DOF_from_Nodes(Nodes_3D,0,0,L);

Reaction=zeros(1,length(Job));
Displacement=zeros(1,length(Job));
Convergence=zeros(1,length(Job));
Force_Error=zeros(1,length(Job));
for i=1:1:length(Job)
    Reaction(i)=0;

    for j=1:1:N_Nodes_Top
        Reaction(i)=Reaction(i)+Job{i}.Model.Constraint{3*j}.F;
    end

    Displacement(i)=Job{i}.Model.Node{Node_Gauge_Top}.Uz-Job{i}.Model.Node{Node_Gauge_Bottom}.Uz;
    Convergence(i)=Job{i}.Model.Analysis_Status.Convergance;
    Force_Error(i)=Job{i}.Model.Analysis_Status.e_F;
end

figure;

plot([0 -Displacement],[0 -Reaction],'-',-Displacement(Convergence==0),-Reaction(Convergence==0),'*r',...
                                     -Displacement(Convergence==1),-Reaction(Convergence==1),'*b');
xlabel('Axial Displacement (mm)');
ylabel('Load (N)');
