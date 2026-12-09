function [Material_State,D]=Elastic_Plastic_Ductile_Damage_Model(Material,Material_State,e)

%Effective stress and accumulated equivalent plastic strain
%---------------------------------------------------------
k_i=Material_State.k;
State=Material_State;
State.s=Material_State.s_eff;
[State,D_ep]=Elastic_Plastic_Model(Material,State,e);
s_eff=State.s;
k=State.k;

%Damage history and piecewise linear evolution
%---------------------------------------------
k_D=max(Material_State.k_D,max(0,k-Material.Ep_eqv_0));
H=Material.Damage;
j=find(H(:,1)<=k_D,1,'last');
h=H(j,3);
d=H(j,2)+h*(k_D-H(j,1));

%Consistent damage derivative (engineering shear convention)
%-----------------------------------------------------------
d_d_d_e=zeros(6,1);
if k>k_i && k>=Material.Ep_eqv_0 && k-Material.Ep_eqv_0>=Material_State.k_D && h~=0
    G=Material.E/(2*(1+Material.v));
    m=[1;1;1;0;0;0];
    s_d=s_eff-m*(m'*s_eff)/3;
    q=sqrt(1.5*(s_d(1:3)'*s_d(1:3)+2*s_d(4:6)'*s_d(4:6)));
    H_y=Material.Yield_Stress;
    j_y=find(H_y(:,1)<=k,1,'last');
    d_d_d_e=h*3*G/(3*G+H_y(j_y,3))*s_d/q;
end

%Nominal stress and consistent tangent
%-------------------------------------
s=(1-d)*s_eff;
D=(1-d)*D_ep-s_eff*d_d_d_e';

Material_State.e=e;
Material_State.s=s;
Material_State.s_eff=s_eff;
Material_State.k=k;
Material_State.k_D=k_D;
Material_State.d=d;
end
