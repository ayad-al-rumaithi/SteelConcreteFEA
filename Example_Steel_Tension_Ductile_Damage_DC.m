% Steel Tension Test with Ductile Damage
%
% 1. Dimensions: Cylindrical specimen; area-equivalent diameter 12 mm; nominal length 260 mm
%    with 100 mm extensions at both ends.
% 2. Mesh: Eight-node bricks and six-node wedges; 2 radial, 8 circumferential and 26 nominal
%    axial divisions, plus 10 at each end.
% 3. Materials: Steel (elastic-plastic ductile damage model).
% 4. Boundary conditions: Lower ring fixed axially; upper ring axially prescribed; minimal
%    lateral restraints at the bottom.
% 5. Loading: Upper-ring upward displacement up to 46.8 mm.
% 6. Control method: Displacement control.
%
% Units: N, mm, MPa.

clearvars; clc; close all;

% Input
%----------------------------
Diameter=12;    % Specimen diameter
L=260;          % Specimen length
Nr=2;           % Radial segments
Nt=8;           % Circumferential segments
nz=26;          % Axial segments
Ex=10;          % Extra elements at each end

Material=cell(1,1);
Material{1}.Name='Steel';                                   % Material name
Material{1}.Type='Elastic Plastic Ductile Damage Model';    % Constitutive model
Material{1}.E=200000;                                       % Elastic modulus
Material{1}.v=0.3;                                          % Poisson's ratio
Material{1}.Yield_Stress=[0 400;0.2 440];                   % Equivalent plastic strain and yield stress
Material{1}.Ep_eqv_0=0.1;                                   % Equivalent plastic strain at damage initiation
% Plastic displacement after initiation and damage
Material{1}.Damage_Displacement=[
    0.000   0.0000;
    0.200   0.6754;
    1.200   0.9999];

Displacement=[1:1:4 5:5:100 102:2:130]*(L+Ex*(L/nz))/1000;    % Prescribed displacement history

Analysis_Options.Iteration_Method='Newton-Raphson';    % Iteration method
Analysis_Options.Max_Iterations=20;                    % Maximum iterations
Analysis_Options.Force_Tolerance=100;                  % Force tolerance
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
dz=L/nz;
z=[-Ex*dz L+Ex*dz];
R=sqrt(pi/4*Diameter^2/(Nt*cosd(360/(2*Nt))*sind(360/(2*Nt))));    % Area-equivalent polygon radius
[Nodes, Triangles, Quads]=Circle_Mesh(R,Nr,Nt);
[Nodes3D,Prisms,Bricks] = Mesh2D_to_Mesh3D_2(Nodes,Triangles,Quads,z(1):dz:z(2));

% Boundary Conditions and Node Selection
%----------------------------
% Upper ring axial constraints
Constraint=cell(1,2*Nt+3);
XX=zeros(1,Nt);
for i=1:1:Nt
    [DOFx, DOFy, DOFz, Node]=find_DOF_from_Nodes(Nodes3D,R*cosd(360*(i-1)/Nt),R*sind(360*(i-1)/Nt),L+(Ex-2)*dz);
    Constraint{i}.DOF=DOFz;    Constraint{i}.U=0;
    XX(i)=Nodes3D(Node,1);
end

% Lower ring axial constraints
for i=1:1:Nt
    [DOFx, DOFy, DOFz, Node]=find_DOF_from_Nodes(Nodes3D,R*cosd(360*(i-1)/Nt),R*sind(360*(i-1)/Nt),(-Ex+2)*dz);
    Constraint{Nt+i}.DOF=DOFz;    Constraint{Nt+i}.U=0;
end

% Bottom horizontal constraints (x and y)
[DOFx1, DOFy1, DOFz1, Node1]=find_DOF_from_Nodes(Nodes3D,R,0,-Ex*dz);
Constraint{2*Nt+1}.DOF=DOFx1;    Constraint{2*Nt+1}.U=0;
Constraint{2*Nt+2}.DOF=DOFy1;    Constraint{2*Nt+2}.U=0;

% Bottom horizontal constraint (y)
[DOFx2, DOFy2, DOFz2, Node2]=find_DOF_from_Nodes(Nodes3D,-R,0,-Ex*dz);
Constraint{2*Nt+3}.DOF=DOFy2;    Constraint{2*Nt+3}.U=0;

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

NPrisms=size(Prisms,1);
Model.Element=cell(1,NPrisms+size(Bricks,1));
for i=1:1:NPrisms
    Model.Element{i}.Nodes=Prisms(i,:);
    Model.Element{i}.Type='wdg6';        % Element type
    Model.Element{i}.No_Int_Points=6;    % Number of integration points
    Model.Element{i}.Material=1;         % Material index
end

for i=1:1:size(Bricks,1)
    Model.Element{NPrisms+i}.Nodes=Bricks(i,:);
    Model.Element{NPrisms+i}.Type='brick8';      % Element type
    Model.Element{NPrisms+i}.No_Int_Points=8;    % Number of integration points
    Model.Element{NPrisms+i}.Material=1;         % Material index
end

Model.Material=Material;
Model.Constraint=Constraint;

% Model Initialization
%----------------------------
Model=Model_Initialize(Model);

% Loading Steps
%----------------------------
U_s=zeros(2*Nt+3,1);

Loading_Steps=cell(1,length(Displacement));
for i=1:1:length(Displacement)
    for j=1:1:Nt
        U_s(j)=Displacement(i);
    end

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

Plot_Results(Job{end}.Model,Mag_Factor,15,1);
title('Ductile Damage');

% Gauge nodes
[DOFxg1, DOFyg1, DOFzg1, Nodeg1]=find_DOF_from_Nodes(Nodes3D,0,0,L/2-100);
[DOFxg2, DOFyg2, DOFzg2, Nodeg2]=find_DOF_from_Nodes(Nodes3D,0,0,L/2+100);

Load=zeros(1,length(Job));
Displacement=zeros(1,length(Job));
Gauge_Extension=zeros(1,length(Job));
Convergance=zeros(1,length(Job));
e_F=zeros(1,length(Job));
for i=1:1:length(Job)
    Load(i)=0;

    for j=1:1:Nt
        Load(i)=Load(i)+Job{i}.Model.Constraint{j}.F;
    end

    Displacement(i)=Job{i}.Model.Constraint{1}.U;
    Gauge_Extension(i)=Job{i}.Model.Node{Nodeg2}.Uz-Job{i}.Model.Node{Nodeg1}.Uz;
    Convergance(i)=Job{i}.Model.Analysis_Status.Convergance;
    e_F(i)=Job{i}.Model.Analysis_Status.e_F;
end

figure;

plot([0 Displacement],[0 Load],'-',Displacement(Convergance==0),Load(Convergance==0),'*r',...
                                   Displacement(Convergance==1),Load(Convergance==1),'*b');
xlabel('Axial Displacement (mm)');
ylabel('Load (N)');

figure;

plot([0 Gauge_Extension],[0 Load],'-',Gauge_Extension(Convergance==0),Load(Convergance==0),'*r',...
                                      Gauge_Extension(Convergance==1),Load(Convergance==1),'*b');
xlabel('Gauge Extension (mm)');
ylabel('Load (N)');
