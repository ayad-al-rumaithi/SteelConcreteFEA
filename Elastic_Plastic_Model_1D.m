function [Material_State,D]=Elastic_Plastic_Model_1D(Material,Material_State,e)

%Material properties
%--------------------
E=Material.E;
H=Material.Yield_Stress;

%Values from previous step
%-------------------------
e_i=Material_State.e;
s_i=Material_State.s;
k_i=Material_State.k;

%Strain increment and elastic stress
%-----------------------------------
d_e=e-e_i;
s_e=s_i+E*d_e;    

%Calculate yield function 
%-------------------------
j=find(H(:,1)<=k_i,1,'last');
h=H(j,3);
s_h=H(j,2)+h*(k_i-H(j,1));
f=abs(s_e)-s_h;

if f<0
s=s_e;
k=k_i;
D=E;
else
% Piecewise-linear return mapping. Search successive segments.
% E*(k-k_i)+yield(k)=abs(s_e).
k=k_i;
while true
h=H(j,3);
s_h=H(j,2)+h*(k-H(j,1));
dk=(abs(s_e)-E*(k-k_i)-s_h)/(E+h);
if j==size(H,1) || k+dk<H(j+1,1)
    k=k+max(0,dk);
    break;
end
k=H(j+1,1);
j=j+1;
end
s=sign(s_e)*(H(j,2)+h*(k-H(j,1)));
D=E*h/(E+h);
end

Material_State.e=e;
Material_State.s=s;
Material_State.k=k;

end
