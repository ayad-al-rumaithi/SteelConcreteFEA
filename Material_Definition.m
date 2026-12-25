function Definition=Material_Definition(Material_Type)

% Constitutive model, preprocessing, initial state and plotted history fields.
% Material dimension follows from the initial strain vector.
% Plot_History lists the state fields supported by the existing result indices.

switch Material_Type
case 'Elastic Model'
    Constitutive_Model=@Elastic_Model;
    Preprocess=@Elastic_Preprocess;
    Initial_State=struct('e',zeros(6,1),'s',zeros(6,1));
    Plot_History={};
case 'Elastic Plastic Model'
    Constitutive_Model=@Elastic_Plastic_Model;
    Preprocess=@Elastic_Plastic_Preprocess;
    Initial_State=struct('e',zeros(6,1),'s',zeros(6,1),'k',0);
    Plot_History={'k'};
case 'Damage Plasticity Model'
    Constitutive_Model=@Damage_Plasticity_Model;
    Preprocess=@Damage_Plasticity_Preprocess;
    Initial_State=struct('e',zeros(6,1),'s',zeros(6,1),'s_eff',zeros(6,1),...
                         'k',0,'k_Dt',0,'k_Dc',0,'d_t',0,'d_c',0);
    Plot_History={'k','k_Dt','k_Dc','d_t','d_c'};
case 'Elastic Plastic Ductile Damage Model'
    Constitutive_Model=@Elastic_Plastic_Ductile_Damage_Model;
    Preprocess=@Elastic_Plastic_Ductile_Damage_Preprocess;
    Initial_State=struct('e',zeros(6,1),'s',zeros(6,1),'s_eff',zeros(6,1),...
                         'k',0,'k_D',0,'d',0);
    Plot_History={'k','k_D','d'};
case 'Mohr Coulomb Model'
    Constitutive_Model=@Mohr_Coulomb_Model;
    Preprocess=@Mohr_Coulomb_Preprocess;
    Initial_State=struct('e',zeros(6,1),'s',zeros(6,1),'k',0);
    Plot_History={'k'};
case 'Elastic Model 1D'
    Constitutive_Model=@Elastic_Model_1D;
    Preprocess=@Elastic_1D_Preprocess;
    Initial_State=struct('e',0,'s',0);
    Plot_History={};
case 'Elastic Plastic Model 1D'
    Constitutive_Model=@Elastic_Plastic_Model_1D;
    Preprocess=@Elastic_Plastic_1D_Preprocess;
    Initial_State=struct('e',0,'s',0,'k',0);
    Plot_History={'k'};
case 'Traction Separation Model 1D'
    Constitutive_Model=@Traction_Separation_Model_1D;
    Preprocess=@Traction_Separation_1D_Preprocess;
    Initial_State=struct('e',0,'s',0,'k',0);
    % k is maximum separation, not a plastic internal variable.
    Plot_History={};
otherwise
    error('Material_Definition:UnsupportedMaterial','Unsupported material type: %s',Material_Type);
end

Definition.Constitutive_Model=Constitutive_Model;
Definition.Preprocess=Preprocess;
Definition.Initial_State=Initial_State;
Definition.Plot_History=Plot_History;

end

function Material_hat=Elastic_Preprocess(Material,l_eq)
Material_hat=Material;
validateattributes(Material.E,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(Material.v,{'numeric'},{'scalar','real','finite','>',-1,'<',0.5});
end

function Material_hat=Elastic_Plastic_Preprocess(Material,l_eq)
Material_hat=Material;
Material_hat.Yield_Stress=Yield_Stress_Preprocess_3D(Material);
end

function Material_hat=Damage_Plasticity_Preprocess(Material,l_eq)
Material_hat=Material;
% For each mode (Tension or Compression), supply exactly one format:
%   1. <mode>_Stress and <mode>_Damage (strain-based).
%   2. <mode>_Stress_Displacement and <mode>_Damage_Displacement.
% Tables contain [strain or displacement, nominal stress or damage].
% Tension and compression may use different formats.
% Divide all displacement coordinates by l_eq.
% x=total strain-sigma/E (magnitudes): cracking or inelastic strain.
% Effective strength: H=sigma/(1-d).
% Plastic history: k_D=x-sigma*d/(E*(1-d)).

validateattributes(Material.E,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(Material.v,{'numeric'},{'scalar','real','finite','>',-1,'<',0.5});
validateattributes(Material.psi,{'numeric'},{'scalar','real','finite','>',0,'<',90});
validateattributes(Material.ecc,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(Material.Kc,{'numeric'},{'scalar','real','finite','>',0.5,'<=',1});
validateattributes(Material.rb0_rc0,{'numeric'},{'scalar','real','finite','>=',1});
Material_hat=Damage_Plasticity_Prepare(Material,'Compression',l_eq);
Material_hat=Damage_Plasticity_Prepare(Material_hat,'Tension',l_eq);
end

function Material_hat=Elastic_Plastic_Ductile_Damage_Preprocess(Material,l_eq)
Material_hat=Material;
% Use the same effective-stress hardening table as the plastic model.
Material_hat.Yield_Stress=Yield_Stress_Preprocess_3D(Material);
validateattributes(Material.Ep_eqv_0,{'numeric'},{'scalar','real','finite','nonnegative'});
% Ep_eqv_0: equivalent plastic strain at damage initiation.
% Supply exactly one of two damage table formats:
%   1. Damage: [equivalent plastic strain after initiation, damage].
%   2. Damage_Displacement: [plastic displacement after initiation, damage].
% Displacement coordinates are divided by l_eq.
a=isfield(Material,'Damage');
b=isfield(Material,'Damage_Displacement');
assert(xor(a,b),'Supply exactly one damage table.');
if b
    validateattributes(l_eq,{'numeric'},{'scalar','real','finite','positive'});
    H=Material.Damage_Displacement;
else
    H=Material.Damage;
end
validateattributes(H,{'numeric'},{'2d','real','finite','nonempty','ncols',2});
H=double(H);
assert(all(H(1,:)==0) && all(diff(H(:,1))>0),'Damage knots must start at the origin and increase strictly.');
assert(all(H(:,2)>=0 & H(:,2)<1) && all(diff(H(:,2))>=0),'Damage must be nondecreasing in [0,1).');
if b
    H(:,1)=H(:,1)/l_eq;
    Material_hat=rmfield(Material_hat,'Damage_Displacement');
end
h=diff(H(:,2))./diff(H(:,1));
assert(all(isfinite(h)) && all(isfinite(H(:))) && all(diff(H(:,1))>0),'Invalid damage table.');
Material_hat.Damage=[H,[h;0]];
end

function Material_hat=Mohr_Coulomb_Preprocess(Material,l_eq)
Material_hat=Material;
% Cohesion: [accumulated plastic multiplier, cohesion].
H=Material.Cohesion;
validateattributes(Material.E,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(H,{'numeric'},{'2d','real','finite','nonempty','ncols',2});
validateattributes(Material.v,{'numeric'},{'scalar','real','finite','>',-1,'<',0.5});
validateattributes(Material.phi,{'numeric'},{'scalar','real','finite','>',0,'<',90});
validateattributes(Material.psi,{'numeric'},{'scalar','real','finite','>=',0,'<=',Material.phi});
H=double(H);
assert(H(1,1)==0 && all(diff(H(:,1))>0),'Plastic multiplier knots must start at zero and increase strictly.');
assert(all(H(:,2)>=0),'Cohesion must be nonnegative.');
h=diff(H(:,2))./diff(H(:,1));
assert(all(isfinite(h)),'Cohesion slopes must be finite.');
% The apex consistency bound limits admissible softening slopes.
% At zero dilation, negative slopes are not admissible.
K=Material.E/(3*(1-2*Material.v));
h_min=-2*K*sind(Material.psi)*tand(Material.phi);
assert(all(h>=0 | h>h_min),'Mohr-Coulomb softening slopes must exceed -2*K*sin(psi)*tan(phi).');
Material_hat.Cohesion=[H,[h;0]];
end

function Material_hat=Elastic_1D_Preprocess(Material,l_eq)
Material_hat=Material;
validateattributes(Material.E,{'numeric'},{'scalar','real','finite','positive'});
end

function Material_hat=Elastic_Plastic_1D_Preprocess(Material,l_eq)
Material_hat=Material;
% Yield_Stress: [accumulated plastic strain, yield stress].
H=Material.Yield_Stress;
validateattributes(Material.E,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(H,{'numeric'},{'2d','real','finite','nonempty','ncols',2});
H=double(H);
assert(H(1,1)==0 && all(diff(H(:,1))>0),'Plastic strain knots must start at zero and increase strictly.');
assert(all(H(:,2)>0),'Yield stresses must be positive.');
h=diff(H(:,2))./diff(H(:,1));
% Require a positive return-mapping denominator E+h.
assert(all(isfinite(h)) && all(h>-Material.E),'Yield stress slopes must be finite and greater than -E.');
Material_hat.Yield_Stress=[H,[h;0]];
end

function Material_hat=Traction_Separation_1D_Preprocess(Material,l_eq)
Material_hat=Material;
% Traction: [absolute separation, traction magnitude].
H=Material.Traction;
validateattributes(H,{'numeric'},{'2d','real','finite','ncols',2});
H=double(H);
assert(size(H,1)>=2,'Traction table needs at least two rows.');
assert(all(H(1,:)==0) && all(diff(H(:,1))>0),'Separation knots must start at the origin and increase strictly.');
assert(all(H(:,2)>=0) && H(2,2)>0,'Traction must be nonnegative with positive initial stiffness.');
h=diff(H(:,2))./diff(H(:,1));
K=H(2:end,2)./H(2:end,1);
assert(all(isfinite(h)) && all(isfinite(K)),'Traction slopes must be finite.');
% Require non-increasing secant stiffness along the envelope.
assert(all(diff(K)<=0),'Secant stiffness must be non-increasing.');
Material_hat.Traction=[H,[h;0]];
end

function Yield_Stress=Yield_Stress_Preprocess_3D(Material)
% Yield_Stress: [equivalent plastic strain, yield stress].
H=Material.Yield_Stress;
validateattributes(Material.E,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(H,{'numeric'},{'2d','real','finite','nonempty','ncols',2});
validateattributes(Material.v,{'numeric'},{'scalar','real','finite','>',-1,'<',0.5});
G=Material.E/(2*(1+Material.v));
H=double(H);
assert(H(1,1)==0 && all(diff(H(:,1))>0),'Plastic strain knots must start at zero and increase strictly.');
assert(all(H(:,2)>0),'Yield stresses must be positive.');
h=diff(H(:,2))./diff(H(:,1));
% Require a positive return-mapping denominator 3G+h.
assert(all(isfinite(h)) && all(h>-3*G),'Yield stress slopes must be finite and greater than -3G.');
Yield_Stress=[H,[h;0]];
end

function M=Damage_Plasticity_Prepare(M,prefix,l_eq)
% Select and regularize one concrete stress/damage curve pair.
sn=[prefix '_Stress'];
dn=[prefix '_Damage'];
sw=[sn '_Displacement'];
dw=[dn '_Displacement'];
a=isfield(M,sn);
b=isfield(M,dn);
c=isfield(M,sw);
d=isfield(M,dw);
assert((a && b && ~c && ~d) || (~a && ~b && c && d), ...
    '%s: supply exactly one complete stress/damage table pair.',prefix);
if c
    validateattributes(l_eq,{'numeric'},{'scalar','real','finite','positive'});
    S=M.(sw);
    D=M.(dw);
    validateattributes(S,{'numeric'},{'2d','real','finite','ncols',2});
    validateattributes(D,{'numeric'},{'2d','real','finite','ncols',2});
    S=double(S);
    D=double(D);
    S(:,1)=S(:,1)/l_eq;
    D(:,1)=D(:,1)/l_eq;
    [S,D]=Damage_Plasticity_Convert(S,D,M.E);
    M=rmfield(M,{sw,dw});
else
    S=M.(sn);
    D=M.(dn);
    [S,D]=Damage_Plasticity_Convert(S,D,M.E);
end
M.(sn)=S;
M.(dn)=D;
end

function [S,D]=Damage_Plasticity_Convert(S,D,E)
% Convert concrete curves to effective strength and plastic history tables.
validateattributes(S,{'numeric'},{'2d','real','finite','ncols',2});
validateattributes(D,{'numeric'},{'2d','real','finite','ncols',2});
S=double(S);
D=double(D);
assert(size(S,1)>=2 && size(D,1)>=2,'Each curve needs at least two rows.');
assert(S(1,1)==0 && D(1,1)==0 && D(1,2)==0,'Curves must start at zero strain and zero damage.');
assert(all(diff(S(:,1))>0) && all(diff(D(:,1))>0),'Strain knots must increase strictly.');
assert(S(end,1)==D(end,1),'Stress and damage must cover the same interval.');
assert(all(S(:,2)>0),'Nominal strengths must be strictly positive.');
assert(all(D(:,2)>=0 & D(:,2)<1) && all(diff(D(:,2))>=0),'Damage must be nondecreasing in [0,1).');
% Interpolate nominal stress and damage on the union of the strain knots.
x=unique([S(:,1);D(:,1)]);
s=interp1(S(:,1),S(:,2),x);
d=interp1(D(:,1),D(:,2),x);
% Evaluate the plastic history derivative at segment endpoints.
ms=diff(s)./diff(x);
md=diff(d)./diff(x);
for j=1:length(ms)
    for i=j:j+1
        dp=1-(ms(j)*d(i)/(1-d(i))+s(i)*md(j)/(1-d(i))^2)/E;
        assert(isfinite(dp) && dp>0,'Nonmonotonic or singular plastic strain conversion.');
    end
end
% Convert strain to plastic history and nominal stress to effective strength.
p=x-s.*d./(E*(1-d));
eff=s./(1-d);
assert(all(isfinite(p)) && all(diff(p)>0) && all(isfinite(eff)),'Invalid converted curve.');
% Calculate constant segment slopes in the converted history coordinate.
S=[p,eff,[diff(eff)./diff(p);0]];
D=[p,d,[diff(d)./diff(p);0]];
assert(all(isfinite(S(:))) && all(isfinite(D(:))),'Nonfinite converted table.');
end
