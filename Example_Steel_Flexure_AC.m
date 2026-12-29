% Steel Beam in Flexure
%
% 1. Dimensions: 200 x 200 mm cross-section; 2000 mm length.
% 2. Mesh: Eight-node brick elements (5 x 20 x 5 divisions).
% 3. Materials: Steel (elastic-plastic model).
% 4. Boundary conditions: Right hinge and left roller along the bottom support lines.
% 5. Loading: Downward midspan reference line load of 1500 kN.
% 6. Control method: Arc-length control (5 increments of arc length 100).
%
% Units: N, mm, MPa.

clearvars; clc; close all;

% Input
%----------------------------
B=200;     % Width
H=200;     % Height
L=2000;    % Length
Nx=5;      % Segments in x-direction
Ny=20;     % Segments in y-direction
Nz=5;      % Segments in z-direction

Material=cell(1,1);
Material{1}.Name='Steel';                    % Material name
Material{1}.Type='Elastic Plastic Model';    % Constitutive model
Material{1}.E=200000;                        % Elastic modulus
Material{1}.v=0.3;                           % Poisson's ratio
% Equivalent plastic strain and yield stress
Material{1}.Yield_Stress=[0 400;0.2 440];                       %Plastic strain and yield stress

Load_Reference=-15*10^5;    % Reference load
Arc_Length=100;    % Arc-length increment
N_Steps=5;    % Number of arc-length steps

Analysis_Options.Iteration_Method='Newton-Raphson';    % Iteration method
Analysis_Options.Max_Iterations=50;                    % Maximum iterations
Analysis_Options.Force_Tolerance=100;                  % Force tolerance
Analysis_Options.Disp_Tolerance=0;                     % Displacement tolerance
Analysis_Options.Diverge_Tolerance=20;                 % Maximum consecutive residual increases
Analysis_Options.Line_Search_Used=0;                   % Enable line search
Analysis_Options.Line_Search_In_Iter_0=0;              % Line search in predictor iteration
Analysis_Options.Tolerance_Relative=0;                 % 1: relative; 0: absolute
Analysis_Options.psi=0;                                % Arc-length load scaling parameter

Analysis_Options.Line_Search_Options.x_min=0.1;      % Minimum line-search factor
Analysis_Options.Line_Search_Options.x_max=10;       % Maximum line-search factor
Analysis_Options.Line_Search_Options.beta=0.8;       % Line-search convergence tolerance
Analysis_Options.Line_Search_Options.Max_Iter=10;    % Maximum line-search iterations

Max_Step_Divisions=3;    % Maximum step divisions

Mag_Factor=1;    % Deformation magnification factor

% Mesh Generation
%----------------------------
y=[0 L];
dx=B/Nx;
dy=L/Ny;
dz=H/Nz;

[Nodes_2D, Quadrilaterals]=Rectangle_Mesh([-B/2:dx:B/2],[-H/2:dz:H/2]);

[Nodes_3D,Bricks] = Mesh2D_to_Mesh3D(Nodes_2D,Quadrilaterals,y(1):dy:y(2));
Coordinates_Temp=Nodes_3D(:,2); Nodes_3D(:,2)=Nodes_3D(:,3); Nodes_3D(:,3)=Coordinates_Temp; Nodes_3D=Nodes_3D(end:-1:1,:);    % Swap y and z; reverse node order

% Boundary Conditions and Node Selection
%----------------------------
% Right hinge constraints
[DOFs_x_Hinge, DOFs_y_Hinge, DOFs_z_Hinge, Nodes_Hinge]=find_DOF_from_Nodes(Nodes_3D,[],y(2),-H/2);
N_Nodes_Hinge=length(DOFs_y_Hinge);
for i=1:1:N_Nodes_Hinge
    Constraint{3*i-2}.DOF=DOFs_x_Hinge(i);    Constraint{3*i-2}.U=0;
    Constraint{3*i-1}.DOF=DOFs_y_Hinge(i);    Constraint{3*i-1}.U=0;
    Constraint{3*i}.DOF=DOFs_z_Hinge(i);      Constraint{3*i}.U=0;
end

% Left roller constraints
[DOFs_x_Roller, DOFs_y_Roller, DOFs_z_Roller, Nodes_Roller]=find_DOF_from_Nodes(Nodes_3D,[],y(1),-H/2);
N_Nodes_Roller=length(DOFs_y_Roller);
for i=1:1:N_Nodes_Roller
    Constraint{3*N_Nodes_Hinge+2*i-1}.DOF=DOFs_x_Roller(i);    Constraint{3*N_Nodes_Hinge+2*i-1}.U=0;
    Constraint{3*N_Nodes_Hinge+2*i}.DOF=DOFs_z_Roller(i);      Constraint{3*N_Nodes_Hinge+2*i}.U=0;
end

% Midspan loading nodes
[DOFs_x_Load, DOFs_y_Load, DOFs_z_Load, Nodes_Load]=find_DOF_from_Nodes(Nodes_3D,[],(y(1)+y(2))/2,H/2);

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
U_s=zeros(3*N_Nodes_Hinge+2*N_Nodes_Roller,1);

N_Nodes_Load=length(DOFs_z_Load);
Force_hat=cell(1,N_Nodes_Load);
for j=1:1:N_Nodes_Load
    Force_hat{j}.DOF=DOFs_z_Load(j); Force_hat{j}.Magnitude=Load_Reference/(N_Nodes_Load-1);
end
Force_hat{1}.Magnitude=Force_hat{1}.Magnitude/2; Force_hat{N_Nodes_Load}.Magnitude=Force_hat{N_Nodes_Load}.Magnitude/2;

Loading_Steps=cell(1,N_Steps);
for i=1:1:N_Steps
    Loading_Steps{i}.Force_hat=Force_hat;
    Loading_Steps{i}.Arc_Length=Arc_Length;
end

% Solver
%----------------------------
Job=Run_Job_AC(Model,Loading_Steps,Analysis_Options,Max_Step_Divisions);

% Plot Results
%----------------------------
Plot_Results(Job{end}.Model,Mag_Factor,2,1);
title('Normal Strain \epsilon_{yy}');

Plot_Results(Job{end}.Model,Mag_Factor,8,1);
title('Normal Stress \sigma_{yy} (MPa)');

Plot_Results(Job{end}.Model,Mag_Factor,13,1);
title('Plastic Internal Variable');

Load=zeros(1,length(Job));
Displacement=zeros(1,length(Job));
Convergence=zeros(1,length(Job));
Force_Error=zeros(1,length(Job));
for i=1:1:length(Job)
    Load(i)=0;
    for j=1:1:N_Nodes_Load
        Load(i)=Load(i)+Job{i}.Model.Force{j}.Magnitude;
    end

    Displacement(i)=Job{i}.Model.Node{Nodes_Load(ceil(end/2))}.Uz;
    Convergence(i)=Job{i}.Model.Analysis_Status.Convergance;
    Force_Error(i)=Job{i}.Model.Analysis_Status.e_F;
end

figure;

plot([0 -Displacement],[0 -Load],'-',-Displacement(Convergence==0),-Load(Convergence==0),'*r',...
                                     -Displacement(Convergence==1),-Load(Convergence==1),'*b');
xlabel('Deflection (mm)');
ylabel('Load (N)');
