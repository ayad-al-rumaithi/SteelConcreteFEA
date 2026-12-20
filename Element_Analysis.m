function [Element]=Element_Analysis(Element,Material,V,U)

Definition=Element_Definition(Element.Type);
Element_Category=Definition.Category;
F_eq=Definition.F_eq;
Integration_Rule=Definition.Integration_Rule;
Kinematics=Definition.Kinematics;

N_Int=Element.No_Int_Points;
[r,s,t,w]=Integration_Rule(N_Int,Element.Type);

% Allocate and evaluate shape-function matrices by category.
Integration_Points=Element.Integration_Points;
UU=reshape(U',size(U,1)*size(U,2),1);
NUU=length(UU);
J_det=zeros(N_Int,1);
B=cell(1,N_Int);
B_e=cell(1,N_Int);
G=cell(1,N_Int);
K=zeros(NUU,NUU);
f=zeros(NUU,1);
switch Element_Category
case 'Solid'
    for i=1:1:N_Int
        [J_det(i), B{i}]=Kinematics(V,r(i),s(i),t(i));
    end
case 'Solid TL'
    for i=1:1:N_Int
        [J_det(i), B{i}, B_e{i}, G{i}]=Kinematics(V,UU,r(i),s(i),t(i));
    end
case 'Bar'
    for i=1:1:N_Int
        [J_det(i), B{i}]=Kinematics(V,r(i));
    end
case 'Spring'
    Direction=Element.Direction;
    for i=1:1:N_Int
        [J_det(i), B{i}]=Kinematics(V,Direction,r(i));
    end
end
%--------------------------------------------------------------------------
for i=1:1:N_Int                             %Check Jacobian
if J_det(i)<0; error('Negative Jacobian'); end
end
%--------------------------------------------------------------------------
% Element integration by category.
Material_Def=Material_Definition(Material.Type);
Preprocess=Material_Def.Preprocess;
Constitutive_Model=Material_Def.Constitutive_Model;

switch Element_Category
case {'Solid','Solid TL'}
    Vol=w'*J_det;
    Element.Vol=Vol;
    l_eq=(F_eq*Vol)^(1/3);
    Material_hat=Preprocess(Material,l_eq);
    for i=1:1:N_Int
        if strcmp(Element_Category,'Solid TL')
            e=B_e{i}*UU;
        else
            e=B{i}*UU;
        end
        [Integration_Points{i},D]=Constitutive_Model(Material_hat,Integration_Points{i},e);
        K=K+w(i)*J_det(i)*B{i}'*D*B{i};
        s=Integration_Points{i}.s;
        f=f+w(i)*J_det(i)*B{i}'*s;
        Integration_Points{i}.B=B{i};
        Integration_Points{i}.J_det=J_det(i);
        Integration_Points{i}.D=D;
    end
    if strcmp(Element_Category,'Solid TL') % Geometric stiffness
        z1=zeros(3,3);
        for i=1:1:N_Int
            s=Integration_Points{i}.s;
            s1=[s(1) s(4) s(6);...
                s(4) s(2) s(5);...
                s(6) s(5) s(3)];
            S=[s1 z1 z1;...
               z1 s1 z1;...
               z1 z1 s1];
            K=K+w(i)*J_det(i)*G{i}'*S*G{i};
            Integration_Points{i}.G=G{i};
        end
    end
case 'Bar'
    Length=w'*J_det;
    Element.Length=Length;
    l_eq=Length;
    Material_hat=Preprocess(Material,l_eq);
    A=Element.A; %section area
    for i=1:1:N_Int
        e=B{i}*UU;
        [Integration_Points{i},D]=Constitutive_Model(Material_hat,Integration_Points{i},e);
        K=K+A*w(i)*J_det(i)*B{i}'*D*B{i};
        s=Integration_Points{i}.s;
        f=f+A*w(i)*J_det(i)*B{i}'*s;
        Integration_Points{i}.B=B{i};
        Integration_Points{i}.J_det=J_det(i);
        Integration_Points{i}.D=D;
    end
case 'Spring'
    l_eq=[];
    Material_hat=Preprocess(Material,l_eq);
    for i=1:1:N_Int
        e=B{i}*UU;
        [Integration_Points{i},D]=Constitutive_Model(Material_hat,Integration_Points{i},e);
        K=K+w(i)*J_det(i)*B{i}'*D*B{i};
        s=Integration_Points{i}.s;
        f=f+w(i)*J_det(i)*B{i}'*s;
        Integration_Points{i}.B=B{i};
        Integration_Points{i}.J_det=J_det(i);
        Integration_Points{i}.D=D;
    end
otherwise
    error('Unsupported element category: %s',Element_Category);
end
%--------------------------------------------------------------------------
Element.K=K;
Element.f=f;
Element.Integration_Points=Integration_Points;

end
