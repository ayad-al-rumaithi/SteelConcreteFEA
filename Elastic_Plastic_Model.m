function [Material_State,D_ep]=Elastic_Plastic_Model(Material,Material_State,e)

%Material properties
%--------------------
E=Material.E;
v=Material.v;
H=Material.Yield_Stress;
G=E/(2*(1+v));
K=E/(3*(1-2*v));

%Values from previous step
%-------------------------
e_i=Material_State.e;
s_i=Material_State.s;
k_i=Material_State.k;

%Elastic trial stress (engineering shear strains)
%------------------------------------------------
m=[1;1;1;0;0;0];
D_v=K*(m*m');
D_d=2*G*(diag([1 1 1 0.5 0.5 0.5])-m*m'/3);
D_e=D_v+D_d;
s_e=s_i+D_e*(e-e_i);
s_v=m*(m'*s_e)/3;
s_d=s_e-s_v;
q=sqrt(1.5*(s_d(1:3)'*s_d(1:3)+2*s_d(4:6)'*s_d(4:6)));

%Yield function
%--------------
j=find(H(:,1)<=k_i,1,'last');
h=H(j,3);
s_h=H(j,2)+h*(k_i-H(j,1));
f=q-s_h;

if f<0
    s=s_e;
    k=k_i;
    D_ep=D_e;
else
    % Exact radial return across successive linear segments.
    k=k_i;
    while true
        h=H(j,3);
        s_h=H(j,2)+h*(k-H(j,1));
        dk=(q-3*G*(k-k_i)-s_h)/(3*G+h);
        if j==size(H,1) || k+dk<H(j+1,1)
            k=k+max(0,dk);
            break;
        end
        k=H(j+1,1);
        j=j+1;
    end
    % Right-hand tangent at table knots; constant final yield stress.
    a=(H(j,2)+h*(k-H(j,1)))/q;
    n=s_d/q;
    s=s_v+a*s_d;
    D_ep=D_v+a*D_d+3*G*(h/(3*G+h)-a)*(n*n');
end

Material_State.e=e;
Material_State.s=s;
Material_State.k=k;
end
