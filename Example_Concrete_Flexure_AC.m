% Notched Concrete Beam in Flexure
%
% 1. Dimensions: 50 x 200 mm cross-section; 2000 mm length; bottom notch at midspan.
% 2. Mesh: Eight-node brick elements; grid divisions 2 x 81 x 8 in x, y and z.
% 3. Materials: Concrete (damage plasticity model).
% 4. Boundary conditions: Right hinge and left roller along the bottom support lines.
% 5. Loading: Downward reference line loads of 200 kN each, adjacent to midspan.
% 6. Control method: Arc-length control (15 increments of arc length 2).
%
% Units: N, mm, MPa.

clearvars; clc; close all;

% Input
%----------------------------
B=50;      % Width
H=200;     % Height
L=2000;    % Length
Nx=2;      % Segments in x-direction
Ny=81;     % Segments in y-direction
Nz=8;      % Segments in z-direction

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

Load_Reference=-2*10^5;    % Reference load per loading line
Arc_Length=2;    % Arc-length increment
N_Steps=15;    % Number of arc-length steps

Analysis_Options.Iteration_Method='Newton-Raphson';    % Iteration method
Analysis_Options.Max_Iterations=50;                    % Maximum iterations
Analysis_Options.Force_Tolerance=100;                  % Force tolerance
Analysis_Options.Disp_Tolerance=0;                     % Displacement tolerance
Analysis_Options.Diverge_Tolerance=20;                 % Maximum consecutive residual increases
Analysis_Options.Line_Search_Used=1;                   % Enable line search
Analysis_Options.Line_Search_In_Iter_0=0;              % Line search in predictor iteration
Analysis_Options.Tolerance_Relative=0;                 % 1: relative; 0: absolute
Analysis_Options.psi=0;                                % Arc-length load scaling parameter

Analysis_Options.Line_Search_Options.x_min=0.1;      % Minimum line-search factor
Analysis_Options.Line_Search_Options.x_max=10;       % Maximum line-search factor
Analysis_Options.Line_Search_Options.beta=0.8;       % Line-search convergence tolerance
Analysis_Options.Line_Search_Options.Max_Iter=10;    % Maximum line-search iterations

Max_Step_Divisions=3;    % Maximum step divisions

Mag_Factor=100;    % Deformation magnification factor

% Mesh Generation
%----------------------------
y=[0 L];
dx=B/Nx;
dy=L/Ny;
dz=H/Nz;

[Nodes_2D, Quadrilaterals]=Rectangle_Mesh([-B/2:dx:B/2],[-H/2:dz:H/2]);

[Nodes_3D,Bricks] = Mesh2D_to_Mesh3D(Nodes_2D,Quadrilaterals,y(1):dy:y(2));
Coordinates_Temp=Nodes_3D(:,2); Nodes_3D(:,2)=Nodes_3D(:,3); Nodes_3D(:,3)=Coordinates_Temp; Nodes_3D=Nodes_3D(end:-1:1,:);    % Swap y and z; reverse node order

% Create notch
N_Elements_Notch=0;
for i=1:1:size(Bricks,1)
    x_c=0; y_c=0; z_c=0;
    for j=1:1:8
        x_c=x_c+Nodes_3D(Bricks(i,j),1)/8;
        y_c=y_c+Nodes_3D(Bricks(i,j),2)/8;
        z_c=z_c+Nodes_3D(Bricks(i,j),3)/8;
    end
    if z_c<0 && y_c>40/81*L && y_c<41/81*L
        N_Elements_Notch=N_Elements_Notch+1;
        Elements_Notch(N_Elements_Notch)=i;
    end
end
Bricks(Elements_Notch,:)=[];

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

% First loading line: nodes
[DOFs_x_Load_1, DOFs_y_Load_1, DOFs_z_Load_1, Nodes_Load_1]=find_DOF_from_Nodes(Nodes_3D,[],40/81*L,H/2);
% Second loading line: nodes
[DOFs_x_Load_2, DOFs_y_Load_2, DOFs_z_Load_2, Nodes_Load_2]=find_DOF_from_Nodes(Nodes_3D,[],41/81*L,H/2);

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

N_Nodes_Load_1=length(DOFs_z_Load_1);
Force_hat=cell(1,N_Nodes_Load_1+length(DOFs_z_Load_2));
for j=1:1:N_Nodes_Load_1
    Force_hat{j}.DOF=DOFs_z_Load_1(j); Force_hat{j}.Magnitude=Load_Reference/(N_Nodes_Load_1-1);
end
Force_hat{1}.Magnitude=Force_hat{1}.Magnitude/2; Force_hat{N_Nodes_Load_1}.Magnitude=Force_hat{N_Nodes_Load_1}.Magnitude/2;

N_Nodes_Load_2=length(DOFs_z_Load_2);
for j=1:1:N_Nodes_Load_2
    Force_hat{N_Nodes_Load_1+j}.DOF=DOFs_z_Load_2(j); Force_hat{N_Nodes_Load_1+j}.Magnitude=Load_Reference/(N_Nodes_Load_2-1);
end
Force_hat{N_Nodes_Load_1+1}.Magnitude=Force_hat{N_Nodes_Load_1+1}.Magnitude/2; Force_hat{N_Nodes_Load_1+N_Nodes_Load_2}.Magnitude=Force_hat{N_Nodes_Load_1+N_Nodes_Load_2}.Magnitude/2;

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

Plot_Results(Job{end}.Model,Mag_Factor,18,1);
title('Tensile Damage');

Plot_Results(Job{end}.Model,Mag_Factor,19,1);
title('Compressive Damage');

Load=zeros(1,length(Job));
Displacement=zeros(1,length(Job));
Convergence=zeros(1,length(Job));
Force_Error=zeros(1,length(Job));
for i=1:1:length(Job)
    Load(i)=0;
    for j=1:1:N_Nodes_Load_1+N_Nodes_Load_2
        Load(i)=Load(i)+Job{i}.Model.Force{j}.Magnitude;
    end

    Displacement(i)=Job{i}.Model.Node{Nodes_Load_1(ceil(end/2))}.Uz;
    Convergence(i)=Job{i}.Model.Analysis_Status.Convergance;
    Force_Error(i)=Job{i}.Model.Analysis_Status.e_F;
end

figure;

plot([0 -Displacement],[0 -Load],'-',-Displacement(Convergence==0),-Load(Convergence==0),'*r',...
                                     -Displacement(Convergence==1),-Load(Convergence==1),'*b');
xlabel('Deflection (mm)');
ylabel('Load (N)');
