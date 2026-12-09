function [Material_State,D]=Traction_Seperation_Model_1D(Material,Material_State,e)

% Material properties and previous history
H=Material.Traction;
k_i=Material_State.k;
e_abs=abs(e);
k=max(k_i,e_abs);

% Evaluate the envelope at the maximum separation.
% Use the right-hand slope at knots and constant extrapolation.
j=find(H(:,1)<=k,1,'last');
T=H(j,2)+H(j,3)*(k-H(j,1));
if e_abs>=k_i   % Loading
    s=sign(e)*T;
    D=H(j,3);
else             % Unloading/Reloading
    D=T/k;
    s=D*e;
end

Material_State.e=e;
Material_State.s=s;
Material_State.k=k;
end
