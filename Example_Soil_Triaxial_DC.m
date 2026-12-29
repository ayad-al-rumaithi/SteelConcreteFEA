% Soil Triaxial Compression Test
%
% 1. Dimensions: Cylindrical specimen; area-equivalent diameter 50 mm; length 100 mm.
% 2. Mesh: Eight-node bricks and six-node wedges; 2 radial, 16 circumferential and 8 axial
%    divisions.
% 3. Materials: Soil (Mohr-Coulomb model).
% 4. Boundary conditions: Bottom face fixed axially; top face axially prescribed; minimal
%    lateral restraints at the bottom.
% 5. Loading: Isotropic confinement to 0.1 MPa using lateral pressure and prescribed axial
%    shortening, followed by an additional axial shortening of up to 3 mm at constant lateral
%    pressure.
% 6. Control method: Displacement control with applied lateral pressure.
%
% Units: N, mm, MPa.

clearvars; clc; close all;

% Input
%----------------------------
Diameter=50;     % Specimen diameter
L=100;           % Specimen length
Nr=2;            % Radial segments
Nt=16;           % Circumferential segments
Nz=8;            % Axial segments

Material=cell(1,1);
Material{1}.Name='Soil';                              % Material name
Material{1}.Type='Mohr Coulomb Model';                % Constitutive model
Material{1}.E=30;                                     % Elastic modulus
Material{1}.v=0.3;                                    % Poisson's ratio
Material{1}.phi=30;                                   % Friction angle (degrees)
Material{1}.psi=10;                                   % Dilation angle (degrees)
Material{1}.Cohesion=[0 0.02;0.02 0.04;0.05 0.06];    % Accumulated plastic multiplier and cohesion

Pressure_Confinement=0.1;    % Confining pressure (MPa)
Factor_Confinement=0.2:0.2:1;    % Confinement loading factors
Displacement_Compression=[0.5:0.5:30]*L/1000;    % Axial shortening history after confinement

Analysis_Options.Iteration_Method='Newton-Raphson';    % Iteration method
Analysis_Options.Max_Iterations=10;                    % Maximum iterations
Analysis_Options.Force_Tolerance=0.01;                 % Force tolerance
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
dz=L/Nz;
z=[0 L];
R=sqrt(pi/4*Diameter^2/(Nt*cosd(360/(2*Nt))*sind(360/(2*Nt))));    % Area-equivalent polygon radius
[Nodes_2D, Triangles, Quadrilaterals]=Circle_Mesh(R,Nr,Nt);
[Nodes_3D,Wedges,Bricks] = Mesh2D_to_Mesh3D_2(Nodes_2D,Triangles,Quadrilaterals,z(1):dz:z(2));

% Boundary Conditions and Node Selection
%----------------------------
% Top axial constraints
[DOFs_x_Top, DOFs_y_Top, DOFs_z_Top, Nodes_Top]=find_DOF_from_Nodes(Nodes_3D,[],[],L);
N_Nodes_Top=length(DOFs_z_Top);
for i=1:1:N_Nodes_Top
    Constraint{i}.DOF=DOFs_z_Top(i);    Constraint{i}.U=0;
end

% Bottom axial constraints
[DOFs_x_Bottom, DOFs_y_Bottom, DOFs_z_Bottom, Nodes_Bottom]=find_DOF_from_Nodes(Nodes_3D,[],[],0);
N_Nodes_Bottom=length(DOFs_z_Bottom);
for i=1:1:N_Nodes_Bottom
    Constraint{N_Nodes_Top+i}.DOF=DOFs_z_Bottom(i);    Constraint{N_Nodes_Top+i}.U=0;
end

% Bottom horizontal constraints (x and y)
[DOF_x_Bottom_PosX, DOF_y_Bottom_PosX, DOF_z_Bottom_PosX, Node_Bottom_PosX]=find_DOF_from_Nodes(Nodes_3D,R,0,0);
Constraint{N_Nodes_Top+N_Nodes_Bottom+1}.DOF=DOF_x_Bottom_PosX;    Constraint{N_Nodes_Top+N_Nodes_Bottom+1}.U=0;
Constraint{N_Nodes_Top+N_Nodes_Bottom+2}.DOF=DOF_y_Bottom_PosX;    Constraint{N_Nodes_Top+N_Nodes_Bottom+2}.U=0;

% Bottom horizontal constraint (y)
[DOF_x_Bottom_NegX, DOF_y_Bottom_NegX, DOF_z_Bottom_NegX, Node_Bottom_NegX]=find_DOF_from_Nodes(Nodes_3D,-R,0,0);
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

N_Wedges=size(Wedges,1);
Model.Element=cell(1,N_Wedges+size(Bricks,1));
for i=1:1:N_Wedges
    Model.Element{i}.Nodes=Wedges(i,:);
    Model.Element{i}.Type='wdg6';        % Element type
    Model.Element{i}.No_Int_Points=6;    % Number of integration points
    Model.Element{i}.Material=1;         % Material index
end

for i=1:1:size(Bricks,1)
    Model.Element{N_Wedges+i}.Nodes=Bricks(i,:);
    Model.Element{N_Wedges+i}.Type='brick8';      % Element type
    Model.Element{N_Wedges+i}.No_Int_Points=8;    % Number of integration points
    Model.Element{N_Wedges+i}.Material=1;         % Material index
end

Model.Material=Material;
Model.Constraint=Constraint;

% Model Initialization
%----------------------------
Model=Model_Initialize(Model);

% Loading Steps
%----------------------------
% Consistent lateral nodal forces (initial geometry)
F_ex_Reference=zeros(Model.NDOF,1);
N_Nodes_2D=size(Nodes_2D,1);
for i=1:1:Nt
    Node_Edge_1=(Nr-1)*Nt+i;
    Node_Edge_2=(Nr-1)*Nt+mod(i,Nt)+1;
    dx=Nodes_2D(Node_Edge_2,1)-Nodes_2D(Node_Edge_1,1);
    dy=Nodes_2D(Node_Edge_2,2)-Nodes_2D(Node_Edge_1,2);
    F_Node=-Pressure_Confinement*dz*[dy;-dx]/4;
    for j=1:1:Nz
        Nodes_Face=[Node_Edge_1 Node_Edge_2]+(j-1)*N_Nodes_2D;
        Nodes_Face=[Nodes_Face Nodes_Face+N_Nodes_2D];
        for k=1:1:4
            DOFs_xy=[3*Nodes_Face(k)-2;3*Nodes_Face(k)-1];
            F_ex_Reference(DOFs_xy)=F_ex_Reference(DOFs_xy)+F_Node;
        end
    end
end

U_s=zeros(N_Nodes_Top+N_Nodes_Bottom+3,1);

Displacement_Confinement=-(1-2*Material{1}.v)*Pressure_Confinement/Material{1}.E*L;
Displacement_Prescribed=Displacement_Confinement-Displacement_Compression;
Loading_Steps=cell(1,length(Factor_Confinement)+length(Displacement_Prescribed));

% Isotropic confinement
for i=1:1:length(Factor_Confinement)
    U_s(1:N_Nodes_Top)=Factor_Confinement(i)*Displacement_Confinement;
    Loading_Steps{i}.Force=Get_Force(Factor_Confinement(i)*F_ex_Reference);
    Loading_Steps{i}.U_s=U_s;
end

% Triaxial compression at constant confining pressure
for i=1:1:length(Displacement_Prescribed)
    U_s(1:N_Nodes_Top)=Displacement_Prescribed(i);
    Loading_Steps{length(Factor_Confinement)+i}.Force=Get_Force(F_ex_Reference);
    Loading_Steps{length(Factor_Confinement)+i}.U_s=U_s;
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

A=pi/4*Diameter^2;
Reaction=zeros(1,length(Job));
Axial_Displacement=zeros(1,length(Job));
Convergence=zeros(1,length(Job));
Force_Error=zeros(1,length(Job));
Pressure_Confinement_Current=zeros(1,length(Job));
for i=1:1:length(Job)
    Reaction(i)=0;
    for j=1:1:N_Nodes_Top
        Reaction(i)=Reaction(i)-Job{i}.Model.Constraint{j}.F;
    end
    Axial_Displacement(i)=-Job{i}.Model.Constraint{1}.U;
    Convergence(i)=Job{i}.Model.Analysis_Status.Convergance;
    Force_Error(i)=Job{i}.Model.Analysis_Status.e_F;
    F_ex_Current=Get_F_ex(Job{i}.Model.Force,Model.NDOF);
    Pressure_Confinement_Current(i)=(F_ex_Current'*F_ex_Reference)/(F_ex_Reference'*F_ex_Reference)*Pressure_Confinement;
end

Axial_Strain=Axial_Displacement/L;
Axial_Stress=Reaction/A;
Deviatoric_Stress=Axial_Stress-Pressure_Confinement_Current;

figure;

plot([0 Axial_Strain],[0 Deviatoric_Stress],'-',Axial_Strain(Convergence==0),Deviatoric_Stress(Convergence==0),'*r',...
                                                Axial_Strain(Convergence==1),Deviatoric_Stress(Convergence==1),'*b');
xlabel('Axial Strain');
ylabel('Deviatoric Stress (MPa)');
