clear all; clc; close all;

%Input
%------------
Diameter=50;     %Diameter
L=100;           %Length
Nr=2;            %Number of Segments in r-direction
Nt=16;           %Number of Segments in t-direction
nz=8;            %Number of Segments in z-direction
Pressure=0.1;    %Confining pressure (MPa)

t=L/nz;
z=[0 L];
R=sqrt(pi/4*Diameter^2/(Nt*cosd(360/(2*Nt))*sind(360/(2*Nt))));
[Nodes, Triangles, Quads]=Circle_Mesh(R,Nr,Nt);
[Nodes3D,Prisms,Bricks] = Mesh2D_to_Mesh3D_2(Nodes,Triangles,Quads,z(1):t:z(2));

Material{1,1}.Name='Soil';
Material{1,1}.E=30;                                           %Modulus of elasticity (MPa)
Material{1,1}.v=0.3;                                          %Poisson ratio
Material{1,1}.phi=30;                                         %Friction angle (degrees)
Material{1,1}.psi=10;                                         %Dilation angle (degrees)
Material{1,1}.Cohesion=[0 0.02;0.02 0.04;0.05 0.06];           %Plastic multiplier and cohesion (MPa)
Material{1,1}.Type='Mohr Coulomb Model';

Analysis_Options.Iteration_Method='Newton-Raphson';            %Iteration Method
Analysis_Options.Max_Iterations=10;                            %Solver max number of iterations
Analysis_Options.Force_Tolerance=0.01;                         %Force Tolerance 
Analysis_Options.Disp_Tolerance=0;                             %Displacement Tolerance
Analysis_Options.Diverge_Tolerance=20;                         %Divergence Tolerance
Analysis_Options.Line_Search_Used=1;                           %Is Line Search Used
Analysis_Options.Line_Search_In_Iter_0=0;                      %Is Line Search Used in Predictor Iteration 
Analysis_Options.Tolerance_Relative=0;                         %Is Tolerance Relative or Absolute

Analysis_Options.Line_Search_Options.x_min=0.001;              %Line Search Minimium eta               
Analysis_Options.Line_Search_Options.x_max=10;                 %Line Search Maximium eta
Analysis_Options.Line_Search_Options.beta=0.8;                 %Line Search Tolerance
Analysis_Options.Line_Search_Options.Max_Iter=10;              %Line Seach Max Number of Iterations  

Max_Step_Divisions=3;                                          %Max Number of step divisions

Show_Deformed=1;                                               %Show deformed shape
Mag_Factor=1;                                                  %Magnification factor

%Top vertical Constraints
[DOFx, DOFy, DOFz, Node]=find_DOF_from_Nodes(Nodes3D,[],[],L);
M1=length(DOFz);
for i=1:1:M1
Constraint{i,1}.DOF=DOFz(i);     Constraint{i,1}.U=0;
end

%Bottom vertical Constraints
[DOFx, DOFy, DOFz, Node]=find_DOF_from_Nodes(Nodes3D,[],[],0);
M2=length(DOFz);
for i=1:1:M2
Constraint{M1+i,1}.DOF=DOFz(i);  Constraint{M1+i,1}.U=0;
end

%Bottom Horizontal Constraints
[DOFx1, DOFy1, DOFz1, Node1]=find_DOF_from_Nodes(Nodes3D,R,0,0);
Constraint{M1+M2+1,1}.DOF=DOFx1;   Constraint{M1+M2+1,1}.U=0;
Constraint{M1+M2+2,1}.DOF=DOFy1;   Constraint{M1+M2+2,1}.U=0;

%Bottom Horizontal Constraints
[DOFx2, DOFy2, DOFz2, Node2]=find_DOF_from_Nodes(Nodes3D,-R,0,0);
Constraint{M1+M2+3,1}.DOF=DOFy2;   Constraint{M1+M2+3,1}.U=0;

%Prepare Model variable for the solver
%--------------------------------------

for i=1:1:size(Nodes3D,1)
    
Model.Node{i,1}.x=Nodes3D(i,1);
Model.Node{i,1}.y=Nodes3D(i,2);
Model.Node{i,1}.z=Nodes3D(i,3);

Model.Node{i,1}.DOFx=3*i-2;
Model.Node{i,1}.DOFy=3*i-1;
Model.Node{i,1}.DOFz=3*i;

end

NPrisms=size(Prisms,1);
for i=1:1:NPrisms
    
Model.Element{i,1}.Nodes=Prisms(i,:);
Model.Element{i,1}.Type='wdg6';
Model.Element{i,1}.No_Int_Points=6;
Model.Element{i,1}.Material=1;

end

for i=1:1:size(Bricks,1)
    
Model.Element{NPrisms+i,1}.Nodes=Bricks(i,:);
Model.Element{NPrisms+i,1}.Type='brick8';
Model.Element{NPrisms+i,1}.No_Int_Points=8;
Model.Element{NPrisms+i,1}.Material=1;

end

Model.Material=Material;
Model.NDOF=3*size(Model.Node,1);
Model.Constraint=Constraint;

Model.Analysis_Status.Analyzed=0;

%External Load
%----------------------

%Consistent nodal forces on the lateral faces (initial geometry).
F_ex=zeros(Model.NDOF,1);
NNode=size(Nodes,1);
for i=1:1:Nt
    n1=(Nr-1)*Nt+i;
    n2=(Nr-1)*Nt+mod(i,Nt)+1;
    dx=Nodes(n2,1)-Nodes(n1,1);
    dy=Nodes(n2,2)-Nodes(n1,2);
    F=-Pressure*t*[dy;-dx]/4;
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

%Isotropic confinement
Displacement_0=-(1-2*Material{1,1}.v)*Pressure/Material{1,1}.E*L;
Factor=0.2:0.2:1;
for i=1:1:length(Factor)
U_s(1:M1)=Factor(i)*Displacement_0;
Loading_Steps{i}.Force=Get_Force(Factor(i)*F_ex);
Loading_Steps{i}.U_s=U_s;
end

%Triaxial compression at constant confining pressure
Displacement=Displacement_0-[0.5:0.5:30]*L/1000;
for i=1:1:length(Displacement)
U_s(1:M1)=Displacement(i);
Loading_Steps{length(Factor)+i}.Force=Get_Force(F_ex);
Loading_Steps{length(Factor)+i}.U_s=U_s;
end

%Solver
%--------------

Job=Run_Job(Model,Loading_Steps,Analysis_Options,Max_Step_Divisions);

%Plot Results
%--------------
Plot_Results(Job{end}.Model,Show_Deformed,Mag_Factor,9);
title('Stress in z-direction');

Plot_Results(Job{end}.Model,Show_Deformed,Mag_Factor,13);
title('Plastic Internal Variable');

A=pi/4*Diameter^2;
clear Displacement
for i=1:1:length(Job)
Load(i)=0;
for j=1:1:M1
Load(i)=Load(i)-Job{i}.Model.Constraint{j}.F;
end
Displacement(i)=-Job{i}.Model.Constraint{1}.U;
Convergance(i)=Job{i}.Model.Analysis_Status.Convergance;
e_F(i)=Job{i}.Model.Analysis_Status.e_F;
F_i=Get_F_ex(Job{i}.Model.Force,Model.NDOF);
Confinement(i)=(F_i'*F_ex)/(F_ex'*F_ex)*Pressure;
end

Axial_Strain=Displacement/L;
Axial_Stress=Load/A;
Deviatoric_Stress=Axial_Stress-Confinement;

figure;
plot([0 Axial_Strain],[0 Deviatoric_Stress],'-',Axial_Strain(Convergance==0),Deviatoric_Stress(Convergance==0),'*r',...
                                   Axial_Strain(Convergance==1),Deviatoric_Stress(Convergance==1),'*b');
xlabel('Axial Strain');
ylabel('Deviatoric Stress (MPa)');
