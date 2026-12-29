% Reinforced Concrete Beam with Bond Slip
%
% 1. Dimensions: 50 x 200 mm cross-section; 2000 mm length; one reinforcement bar (78.5 mm^2).
% 2. Mesh: Eight-node concrete bricks (2 x 81 x 8 divisions), two-node reinforcement trusses
%    and two-node bond/transverse springs.
% 3. Materials: Concrete (damage plasticity), steel (1D elastic-plastic), longitudinal bond (1D
%    traction-separation) and transverse springs (1D elastic).
% 4. Boundary conditions: Right hinge and left roller along the bottom support lines.
% 5. Loading: Equal downward displacements along two lines adjacent to midspan, up to 10 mm.
% 6. Control method: Displacement control.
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

Material=cell(1,4);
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
    3*0           3.33000
    3*0.03723724  0.66600
    3*0.18544157  0.00333
];

% Cracking displacement and tensile damage
Material{1}.Tension_Damage_Displacement=[
    3*0           0
    3*0.03723724  0.60
    3*0.18544157  0.99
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

Material{2}.Name='Reinforcement Steel';         % Material name
Material{2}.Type='Elastic Plastic Model 1D';    % Constitutive model
Material{2}.E=200000;                           % Elastic modulus
% Accumulated plastic strain and yield stress
Material{2}.Yield_Stress=[
    0    400;
    0.2  440];

Material{3}.Name='Bond';                            % Material name
Material{3}.Type='Traction Separation Model 1D';    % Constitutive model
Material{3}.Traction=[0 0;1 4000;8 0];              % Absolute separation and traction magnitude

Material{4}.Name='Stiff Spring';        % Material name
Material{4}.Type='Elastic Model 1D';    % Constitutive model
Material{4}.E=100000000;                % Spring stiffness

Displacement_Prescribed=-0.01*[20:20:1000];    % Prescribed displacement history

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

Mag_Factor=10;    % Deformation magnification factor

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

% First loading line: displacement constraints
[DOFs_x_Load_1, DOFs_y_Load_1, DOFs_z_Load_1, Nodes_Load_1]=find_DOF_from_Nodes(Nodes_3D,[],40/81*L,H/2);
N_Nodes_Load_1=length(DOFs_y_Load_1);
for i=1:1:N_Nodes_Load_1
    Constraint{3*N_Nodes_Hinge+2*N_Nodes_Roller+i}.DOF=DOFs_z_Load_1(i);    Constraint{3*N_Nodes_Hinge+2*N_Nodes_Roller+i}.U=0;
end

% Second loading line: displacement constraints
[DOFs_x_Load_2, DOFs_y_Load_2, DOFs_z_Load_2, Nodes_Load_2]=find_DOF_from_Nodes(Nodes_3D,[],41/81*L,H/2);
N_Nodes_Load_2=length(DOFs_y_Load_2);
for i=1:1:N_Nodes_Load_2
    Constraint{3*N_Nodes_Hinge+2*N_Nodes_Roller+N_Nodes_Load_1+i}.DOF=DOFs_z_Load_2(i);    Constraint{3*N_Nodes_Hinge+2*N_Nodes_Roller+N_Nodes_Load_1+i}.U=0;
end

% Reinforcement
[DOFs_x_Concrete_Bond, DOFs_y_Concrete_Bond, DOFs_z_Concrete_Bond, Nodes_Concrete_Bond]=find_DOF_from_Nodes(Nodes_3D,0,[],-H/2+dz);
Nodes_3D=[Nodes_3D ; Nodes_3D(Nodes_Concrete_Bond,:)];
N_Nodes_3D=length(Nodes_3D);
N_Bond_Pairs=length(Nodes_Concrete_Bond);
Nodes_Reinforcement=[N_Nodes_3D-N_Bond_Pairs+1:N_Nodes_3D];

% Model Definition
%----------------------------
Model.Node=cell(1,N_Nodes_3D);
for i=1:1:N_Nodes_3D
    Model.Node{i}.x=Nodes_3D(i,1);
    Model.Node{i}.y=Nodes_3D(i,2);
    Model.Node{i}.z=Nodes_3D(i,3);

    Model.Node{i}.DOFx=3*i-2;
    Model.Node{i}.DOFy=3*i-1;
    Model.Node{i}.DOFz=3*i;
end

% Concrete elements
N_Bricks=size(Bricks,1);
Model.Element=cell(1,N_Bricks+length(Nodes_Reinforcement)-1+3*N_Bond_Pairs);
for i=1:1:N_Bricks
    Model.Element{i}.Nodes=Bricks(i,:);

    Model.Element{i}.Type='brick8';      % Element type
    Model.Element{i}.No_Int_Points=8;    % Number of integration points
    Model.Element{i}.Material=1;         % Material index
end

% Steel reinforcement elements
N_Elements_Steel=length(Nodes_Reinforcement)-1;
for i=1:1:N_Elements_Steel
    Model.Element{N_Bricks+i}.Nodes=Nodes_Reinforcement([i i+1]);

    Model.Element{N_Bricks+i}.Type='truss2';      % Element type
    Model.Element{N_Bricks+i}.No_Int_Points=1;    % Number of integration points
    Model.Element{N_Bricks+i}.Material=2;         % Material index
    Model.Element{N_Bricks+i}.A=78.5;             % Cross-sectional area
end

% Bond and transverse spring elements
for i=1:1:N_Bond_Pairs
    % Longitudinal bond spring
    Model.Element{N_Bricks+N_Elements_Steel+3*i-2}.Nodes=[Nodes_Concrete_Bond(i) Nodes_Reinforcement(i)];
    Model.Element{N_Bricks+N_Elements_Steel+3*i-2}.Type='spring2';       % Element type
    Model.Element{N_Bricks+N_Elements_Steel+3*i-2}.No_Int_Points=1;      % Number of integration points
    Model.Element{N_Bricks+N_Elements_Steel+3*i-2}.Material=3;           % Material index
    Model.Element{N_Bricks+N_Elements_Steel+3*i-2}.Direction=[0 1 0];    % Spring direction (unit vector)
    % Transverse spring
    Model.Element{N_Bricks+N_Elements_Steel+3*i-1}.Nodes=[Nodes_Concrete_Bond(i) Nodes_Reinforcement(i)];
    Model.Element{N_Bricks+N_Elements_Steel+3*i-1}.Type='spring2';       % Element type
    Model.Element{N_Bricks+N_Elements_Steel+3*i-1}.No_Int_Points=1;      % Number of integration points
    Model.Element{N_Bricks+N_Elements_Steel+3*i-1}.Material=4;           % Material index
    Model.Element{N_Bricks+N_Elements_Steel+3*i-1}.Direction=[1 0 0];    % Spring direction (unit vector)
    % Transverse spring
    Model.Element{N_Bricks+N_Elements_Steel+3*i}.Nodes=[Nodes_Concrete_Bond(i) Nodes_Reinforcement(i)];
    Model.Element{N_Bricks+N_Elements_Steel+3*i}.Type='spring2';       % Element type
    Model.Element{N_Bricks+N_Elements_Steel+3*i}.No_Int_Points=1;      % Number of integration points
    Model.Element{N_Bricks+N_Elements_Steel+3*i}.Material=4;           % Material index
    Model.Element{N_Bricks+N_Elements_Steel+3*i}.Direction=[0 0 1];    % Spring direction (unit vector)
end

Model.Material=Material;
Model.Constraint=Constraint;

% Model Initialization
%----------------------------
Model=Model_Initialize(Model);

% Loading Steps
%----------------------------
U_s=zeros(3*N_Nodes_Hinge+2*N_Nodes_Roller+N_Nodes_Load_1+N_Nodes_Load_2,1);

Loading_Steps=cell(1,length(Displacement_Prescribed));
for i=1:1:length(Displacement_Prescribed)
    U_s(3*N_Nodes_Hinge+2*N_Nodes_Roller+1:1:3*N_Nodes_Hinge+2*N_Nodes_Roller+N_Nodes_Load_1+N_Nodes_Load_2)=Displacement_Prescribed(i);

    Loading_Steps{i}.Force=[];
    Loading_Steps{i}.U_s=U_s;
end

% Solver
%----------------------------
Job=Run_Job(Model,Loading_Steps,Analysis_Options,Max_Step_Divisions);

% Plot Results
%----------------------------
Plot_Results(Job{end}.Model,Mag_Factor,0,[1 2]);
title('Concrete and Reinforcement');

Plot_Results(Job{end}.Model,Mag_Factor,2,1);
title('Normal Strain \epsilon_{yy}');

Plot_Results(Job{end}.Model,Mag_Factor,1,2);
title('Axial Strain');

Plot_Results(Job{end}.Model,Mag_Factor,8,1);
title('Normal Stress \sigma_{yy} (MPa)');

Plot_Results(Job{end}.Model,Mag_Factor,7,2);
title('Axial Stress (MPa)');

Plot_Results(Job{end}.Model,Mag_Factor,13,1);
title('Concrete Plastic Internal Variable');

Plot_Results(Job{end}.Model,Mag_Factor,13,2);
title('Reinforcement Plastic Internal Variable');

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

    for j=1:1:N_Nodes_Load_1+N_Nodes_Load_2
        Reaction(i)=Reaction(i)+Job{i}.Model.Constraint{3*N_Nodes_Hinge+2*N_Nodes_Roller+j}.F;
    end

    Displacement(i)=Job{i}.Model.Constraint{3*N_Nodes_Hinge+2*N_Nodes_Roller+1}.U;
    Convergence(i)=Job{i}.Model.Analysis_Status.Convergance;
    Force_Error(i)=Job{i}.Model.Analysis_Status.e_F;
end

figure;

plot([0 -Displacement],[0 -Reaction],'-',-Displacement(Convergence==0),-Reaction(Convergence==0),'*r',...
                                     -Displacement(Convergence==1),-Reaction(Convergence==1),'*b');
xlabel('Deflection (mm)');
ylabel('Load (N)');
