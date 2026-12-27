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
nx=5;      % Segments in x-direction
ny=20;     % Segments in y-direction
nz=5;      % Segments in z-direction

Material=cell(1,1);
Material{1}.Name='Steel';                    % Material name
Material{1}.Type='Elastic Plastic Model';    % Constitutive model
Material{1}.E=200000;                        % Elastic modulus
Material{1}.v=0.3;                           % Poisson's ratio
% Equivalent plastic strain and yield stress
Material{1}.Yield_Stress=[0 400;0.2 440];                       %Plastic strain and yield stress

Load=-15*10^5;    % Reference load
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
dx=B/nx;
dy=L/ny;
dz=H/nz;

[Nodes, Rectangles]=Rectangle_Mesh([-B/2:dx:B/2],[-H/2:dz:H/2]);

[Nodes3D,Bricks] = Mesh2D_to_Mesh3D(Nodes,Rectangles,y(1):dy:y(2));
junk=Nodes3D(:,2); Nodes3D(:,2)=Nodes3D(:,3); Nodes3D(:,3)=junk; Nodes3D=Nodes3D(end:-1:1,:);    % Swap y and z; reverse node order

% Boundary Conditions and Node Selection
%----------------------------
% Right hinge constraints
[DOFx1, DOFy1, DOFz1, Node1]=find_DOF_from_Nodes(Nodes3D,[],y(2),-H/2);
M1=length(DOFy1);
for i=1:1:M1
    Constraint{3*i-2}.DOF=DOFx1(i);    Constraint{3*i-2}.U=0;
    Constraint{3*i-1}.DOF=DOFy1(i);    Constraint{3*i-1}.U=0;
    Constraint{3*i}.DOF=DOFz1(i);      Constraint{3*i}.U=0;
end

% Left roller constraints
[DOFx2, DOFy2, DOFz2, Node2]=find_DOF_from_Nodes(Nodes3D,[],y(1),-H/2);
M2=length(DOFy2);
for i=1:1:M2
    Constraint{3*M1+2*i-1}.DOF=DOFx2(i);    Constraint{3*M1+2*i-1}.U=0;
    Constraint{3*M1+2*i}.DOF=DOFz2(i);      Constraint{3*M1+2*i}.U=0;
end

% Midspan loading nodes
[DOFx3, DOFy3, DOFz3, Node3]=find_DOF_from_Nodes(Nodes3D,[],(y(1)+y(2))/2,H/2);

% Model Definition
%----------------------------
Model.Node=cell(1,size(Nodes3D,1));
for i=1:1:size(Nodes3D,1)
    Model.Node{i}.x=Nodes3D(i,1);
    Model.Node{i}.y=Nodes3D(i,2);
    Model.Node{i}.z=Nodes3D(i,3);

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
U_s=zeros(3*M1+2*M2,1);

LL=length(DOFz3);
Force_hat=cell(1,LL);
for j=1:1:LL
    Force_hat{j}.DOF=DOFz3(j); Force_hat{j}.Magnitude=Load/(LL-1);
end
Force_hat{1}.Magnitude=Force_hat{1}.Magnitude/2; Force_hat{LL}.Magnitude=Force_hat{LL}.Magnitude/2;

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
Convergance=zeros(1,length(Job));
e_F=zeros(1,length(Job));
for i=1:1:length(Job)
    Load(i)=0;
    for j=1:1:LL
        Load(i)=Load(i)+Job{i}.Model.Force{j}.Magnitude;
    end

    Displacement(i)=Job{i}.Model.Node{Node3(ceil(end/2))}.Uz;
    Convergance(i)=Job{i}.Model.Analysis_Status.Convergance;
    e_F(i)=Job{i}.Model.Analysis_Status.e_F;
end

figure;

plot([0 -Displacement],[0 -Load],'-',-Displacement(Convergance==0),-Load(Convergance==0),'*r',...
                                     -Displacement(Convergance==1),-Load(Convergance==1),'*b');
xlabel('Deflection (mm)');
ylabel('Load (N)');
