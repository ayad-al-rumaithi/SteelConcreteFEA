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
nz=8;            % Axial segments

Material=cell(1,1);
Material{1}.Name='Soil';                              % Material name
Material{1}.Type='Mohr Coulomb Model';                % Constitutive model
Material{1}.E=30;                                     % Elastic modulus
Material{1}.v=0.3;                                    % Poisson's ratio
Material{1}.phi=30;                                   % Friction angle (degrees)
Material{1}.psi=10;                                   % Dilation angle (degrees)
Material{1}.Cohesion=[0 0.02;0.02 0.04;0.05 0.06];    % Accumulated plastic multiplier and cohesion

Pressure=0.1;    % Confining pressure (MPa)
Factor=0.2:0.2:1;    % Confinement loading factors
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
dz=L/nz;
z=[0 L];
R=sqrt(pi/4*Diameter^2/(Nt*cosd(360/(2*Nt))*sind(360/(2*Nt))));    % Area-equivalent polygon radius
[Nodes, Triangles, Quads]=Circle_Mesh(R,Nr,Nt);
[Nodes3D,Prisms,Bricks] = Mesh2D_to_Mesh3D_2(Nodes,Triangles,Quads,z(1):dz:z(2));

% Boundary Conditions and Node Selection
%----------------------------
% Top axial constraints
[DOFx, DOFy, DOFz, Node]=find_DOF_from_Nodes(Nodes3D,[],[],L);
M1=length(DOFz);
for i=1:1:M1
    Constraint{i}.DOF=DOFz(i);    Constraint{i}.U=0;
end

% Bottom axial constraints
[DOFx, DOFy, DOFz, Node]=find_DOF_from_Nodes(Nodes3D,[],[],0);
M2=length(DOFz);
for i=1:1:M2
    Constraint{M1+i}.DOF=DOFz(i);    Constraint{M1+i}.U=0;
end

% Bottom horizontal constraints (x and y)
[DOFx1, DOFy1, DOFz1, Node1]=find_DOF_from_Nodes(Nodes3D,R,0,0);
Constraint{M1+M2+1}.DOF=DOFx1;    Constraint{M1+M2+1}.U=0;
Constraint{M1+M2+2}.DOF=DOFy1;    Constraint{M1+M2+2}.U=0;

% Bottom horizontal constraint (y)
[DOFx2, DOFy2, DOFz2, Node2]=find_DOF_from_Nodes(Nodes3D,-R,0,0);
Constraint{M1+M2+3}.DOF=DOFy2;    Constraint{M1+M2+3}.U=0;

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
% Consistent lateral nodal forces (initial geometry)
F_ex=zeros(Model.NDOF,1);
NNode=size(Nodes,1);
for i=1:1:Nt
    n1=(Nr-1)*Nt+i;
    n2=(Nr-1)*Nt+mod(i,Nt)+1;
    dx=Nodes(n2,1)-Nodes(n1,1);
    dy=Nodes(n2,2)-Nodes(n1,2);
    F=-Pressure*dz*[dy;-dx]/4;
    for j=1:1:nz
        NN=[n1 n2]+(j-1)*NNode;
        NN=[NN NN+NNode];
        for k=1:1:4
            DOF=[3*NN(k)-2;3*NN(k)-1];
            F_ex(DOF)=F_ex(DOF)+F;
        end
    end
end

U_s=zeros(M1+M2+3,1);

Displacement_0=-(1-2*Material{1}.v)*Pressure/Material{1}.E*L;
Displacement=Displacement_0-Displacement_Compression;
Loading_Steps=cell(1,length(Factor)+length(Displacement));

% Isotropic confinement
for i=1:1:length(Factor)
    U_s(1:M1)=Factor(i)*Displacement_0;
    Loading_Steps{i}.Force=Get_Force(Factor(i)*F_ex);
    Loading_Steps{i}.U_s=U_s;
end

% Triaxial compression at constant confining pressure
for i=1:1:length(Displacement)
    U_s(1:M1)=Displacement(i);
    Loading_Steps{length(Factor)+i}.Force=Get_Force(F_ex);
    Loading_Steps{length(Factor)+i}.U_s=U_s;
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
Load=zeros(1,length(Job));
Axial_Displacement=zeros(1,length(Job));
Convergance=zeros(1,length(Job));
e_F=zeros(1,length(Job));
Confinement=zeros(1,length(Job));
for i=1:1:length(Job)
    Load(i)=0;
    for j=1:1:M1
        Load(i)=Load(i)-Job{i}.Model.Constraint{j}.F;
    end
    Axial_Displacement(i)=-Job{i}.Model.Constraint{1}.U;
    Convergance(i)=Job{i}.Model.Analysis_Status.Convergance;
    e_F(i)=Job{i}.Model.Analysis_Status.e_F;
    F_i=Get_F_ex(Job{i}.Model.Force,Model.NDOF);
    Confinement(i)=(F_i'*F_ex)/(F_ex'*F_ex)*Pressure;
end

Axial_Strain=Axial_Displacement/L;
Axial_Stress=Load/A;
Deviatoric_Stress=Axial_Stress-Confinement;

figure;

plot([0 Axial_Strain],[0 Deviatoric_Stress],'-',Axial_Strain(Convergance==0),Deviatoric_Stress(Convergance==0),'*r',...
                                                Axial_Strain(Convergance==1),Deviatoric_Stress(Convergance==1),'*b');
xlabel('Axial Strain');
ylabel('Deviatoric Stress (MPa)');
