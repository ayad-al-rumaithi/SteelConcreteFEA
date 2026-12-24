function [J_det, B]=brick8(V,r,s,t)

% Shape functions used:
% N(1)=1/8*(1-r)*(1-s)*(1-t);
% N(2)=1/8*(1+r)*(1-s)*(1-t);
% N(3)=1/8*(1+r)*(1+s)*(1-t);
% N(4)=1/8*(1-r)*(1+s)*(1-t);
% N(5)=1/8*(1-r)*(1-s)*(1+t);
% N(6)=1/8*(1+r)*(1-s)*(1+t);
% N(7)=1/8*(1+r)*(1+s)*(1+t);
% N(8)=1/8*(1-r)*(1+s)*(1+t);

% Use these coefficients if you want to use 8 integration points:  
%r=1/sqrt(3)*[-1; 1; 1; -1; -1; 1; 1; -1];
%s=1/sqrt(3)*[-1; -1; 1; 1; -1; -1; 1; 1];
%t=1/sqrt(3)*[-1; -1; -1; -1; 1; 1; 1; 1];
%w=[1; 1; 1; 1; 1; 1; 1; 1];

x=V(:,1); 
y=V(:,2); 
z=V(:,3);

d_N_r=[ -((s - 1)*(t - 1))/8; ((s - 1)*(t - 1))/8; -((s + 1)*(t - 1))/8; ((s + 1)*(t - 1))/8; ((s - 1)*(t + 1))/8; -((s - 1)*(t + 1))/8; ((s + 1)*(t + 1))/8; -((s + 1)*(t + 1))/8];
d_N_s=[ -(r/8 - 1/8)*(t - 1); (r/8 + 1/8)*(t - 1); -(r/8 + 1/8)*(t - 1); (r/8 - 1/8)*(t - 1); (r/8 - 1/8)*(t + 1); -(r/8 + 1/8)*(t + 1); (r/8 + 1/8)*(t + 1); -(r/8 - 1/8)*(t + 1)];
d_N_t=[ -(r/8 - 1/8)*(s - 1); (r/8 + 1/8)*(s - 1); -(r/8 + 1/8)*(s + 1); (r/8 - 1/8)*(s + 1); (r/8 - 1/8)*(s - 1); -(r/8 + 1/8)*(s - 1); (r/8 + 1/8)*(s + 1); -(r/8 - 1/8)*(s + 1)];

J=[x'*d_N_r y'*d_N_r z'*d_N_r;...
   x'*d_N_s y'*d_N_s z'*d_N_s;...  
   x'*d_N_t y'*d_N_t z'*d_N_t];
   
J_det=det(J);
if ~isreal(J_det) || ~isfinite(J_det) || J_det<=0
    error('brick8:InvalidJacobian','Jacobian determinant must be positive and finite.');
end

d_N_x=zeros(8,1);
d_N_y=zeros(8,1);
d_N_z=zeros(8,1);
for i=1:1:8                                          
NN=J\[d_N_r(i) ; d_N_s(i) ; d_N_t(i)];
d_N_x(i)=NN(1);
d_N_y(i)=NN(2);
d_N_z(i)=NN(3);
end

B=[ d_N_x(1) 0       0     d_N_x(2)    0    0    d_N_x(3)    0    0    d_N_x(4)    0    0    d_N_x(5)    0    0    d_N_x(6)    0    0    d_N_x(7)    0    0    d_N_x(8)    0    0 ;...
    0    d_N_y(1)    0     0    d_N_y(2)    0    0    d_N_y(3)    0    0    d_N_y(4)    0    0    d_N_y(5)    0    0    d_N_y(6)    0    0    d_N_y(7)    0    0    d_N_y(8)    0 ;...
    0    0    d_N_z(1)     0    0    d_N_z(2)    0    0    d_N_z(3)    0    0    d_N_z(4)    0    0    d_N_z(5)    0    0    d_N_z(6)    0    0    d_N_z(7)    0    0    d_N_z(8) ;...
    d_N_y(1) d_N_x(1) 0    d_N_y(2) d_N_x(2) 0   d_N_y(3) d_N_x(3) 0   d_N_y(4) d_N_x(4) 0   d_N_y(5) d_N_x(5) 0   d_N_y(6) d_N_x(6) 0   d_N_y(7) d_N_x(7) 0   d_N_y(8) d_N_x(8) 0;...
    0 d_N_z(1) d_N_y(1)    0 d_N_z(2) d_N_y(2)   0 d_N_z(3) d_N_y(3)   0 d_N_z(4) d_N_y(4)   0 d_N_z(5) d_N_y(5)   0 d_N_z(6) d_N_y(6)   0 d_N_z(7) d_N_y(7)   0 d_N_z(8) d_N_y(8);...
    d_N_z(1) 0 d_N_x(1)    d_N_z(2) 0 d_N_x(2)   d_N_z(3) 0 d_N_x(3)   d_N_z(4) 0 d_N_x(4)   d_N_z(5) 0 d_N_x(5)   d_N_z(6) 0 d_N_x(6)   d_N_z(7) 0 d_N_x(7)   d_N_z(8) 0 d_N_x(8)];
    
end
