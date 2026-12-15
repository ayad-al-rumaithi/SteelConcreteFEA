function Material_hat=Material_Preprocess(Material,l_eq)
% Element-level preprocessing of material properties.
% l_eq: equivalent element length (if applicable).
Material_hat=Material;

switch Material.Type
case 'Elastic Plastic Model 1D'
    % Yield_Stress: [accumulated plastic strain, yield stress].
    H=Material.Yield_Stress;
    validateattributes(Material.E,{'numeric'},{'scalar','real','finite','positive'});
    validateattributes(H,{'numeric'},{'2d','real','finite','nonempty','ncols',2});
    H=double(H);
    assert(H(1,1)==0 && all(diff(H(:,1))>0),'Plastic strain knots must start at zero and increase strictly.');
    assert(all(H(:,2)>0),'Yield stresses must be positive.');
    h=diff(H(:,2))./diff(H(:,1));
    assert(all(isfinite(h)) && all(h>-Material.E),'Yield stress slopes must be finite and greater than -E.');
    Material_hat.Yield_Stress=[H,[h;0]];
case 'Elastic Plastic Model'
    % Yield_Stress: [accumulated plastic strain, yield stress].
    H=Material.Yield_Stress;
    validateattributes(Material.E,{'numeric'},{'scalar','real','finite','positive'});
    validateattributes(H,{'numeric'},{'2d','real','finite','nonempty','ncols',2});
    validateattributes(Material.v,{'numeric'},{'scalar','real','finite','>',-1,'<',0.5});
    G=Material.E/(2*(1+Material.v));
    H=double(H);
    assert(H(1,1)==0 && all(diff(H(:,1))>0),'Plastic strain knots must start at zero and increase strictly.');
    assert(all(H(:,2)>0),'Yield stresses must be positive.');
    h=diff(H(:,2))./diff(H(:,1));
    assert(all(isfinite(h)) && all(h>-3*G),'Yield stress slopes must be finite and greater than -3G.');
    Material_hat.Yield_Stress=[H,[h;0]];
case 'Mohr Coulomb Model'
    % Cohesion: [accumulated plastic multiplier, cohesion].
    H=Material.Cohesion;
    validateattributes(Material.E,{'numeric'},{'scalar','real','finite','positive'});
    validateattributes(H,{'numeric'},{'2d','real','finite','nonempty','ncols',2});
    validateattributes(Material.v,{'numeric'},{'scalar','real','finite','>',-1,'<',0.5});
    validateattributes(Material.phi,{'numeric'},{'scalar','real','finite','>',0,'<',90});
    validateattributes(Material.psi,{'numeric'},{'scalar','real','finite','>=',0,'<=',Material.phi});
    H=double(H);
    assert(H(1,1)==0 && all(diff(H(:,1))>0),'Cohesion knots must start at zero and increase strictly.');
    assert(all(H(:,2)>=0),'Cohesion must be nonnegative.');
    h=diff(H(:,2))./diff(H(:,1));
    assert(all(isfinite(h)),'Cohesion slopes must be finite.');
    % Restrict softening to positive consistency denominators, including
    % the hydrostatic apex. Zero dilation cannot satisfy the apex bound
    % for negative slopes. This is a local return-mapping restriction.
    K=Material.E/(3*(1-2*Material.v));
    h_min=-2*K*sind(Material.psi)*tand(Material.phi);
    assert(all(h>=0 | h>h_min),'Mohr-Coulomb softening slopes must exceed -2*K*sin(psi)*tan(phi).');
    Material_hat.Cohesion=[H,[h;0]];
case 'Traction Seperation Model 1D'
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
    assert(all(diff(K)<=0),'Secant stiffness must be non-increasing.');
    Material_hat.Traction=[H,[h;0]];
case 'Damage Plasticity Model'
    % Characteristic-length regularization and conversion of uniaxial concrete
    % stress and damage curves to constitutive tables.
    %
    % Inputs:
    %   Material : material structure with the following properties:
    %       E       : initial Young's modulus.
    %       v       : Poisson's ratio.
    %       psi     : dilation angle (degrees).
    %       ecc     : eccentricity of the hyperbolic plastic potential.
    %       Kc      : ratio of the tensile to compressive meridian radii
    %                 in the deviatoric plane at equal pressure.
    %       rb0_rc0 : ratio of initial equibiaxial to uniaxial compressive
    %                 yield strengths.
    %   l_eq     : characteristic element length used for displacement-based
    %              curves, in the same units as the displacement coordinates.
    %
    % Material curve formats (mode = Tension or Compression):
    %   <mode>_Stress and <mode>_Damage:
    %       Nx2 [strain, nominal stress] and [strain, damage], respectively.
    %       Strain denotes cracking strain in tension and inelastic strain
    %       in compression, x = strain_total - sigma/E, in magnitude form.
    %   <mode>_Stress_Displacement and <mode>_Damage_Displacement:
    %       Nx2 [displacement, nominal stress] and [displacement, damage].
    %       The strain coordinate is x = displacement/l_eq. In compression,
    %       this transformation applies to the entire curve, including hardening.
    %   Tension and compression may have different curve formats. Stress values
    %   are positive magnitudes in units consistent with E. Strain and damage
    %   are dimensionless, with damage in [0,1).
    %
    % Conversion relations:
    %   Effective strength: H = sigma/(1-d).
    %   Plastic history:   k_D = x - sigma*d/(E*(1-d)).
    %   Here sigma is nominal stress and d is the corresponding damage.
    %
    % Output:
    %   Material : material structure containing four constitutive tables:
    %       Tension_Stress, Compression_Stress:
    %           Nx3 [plastic history, effective strength, segment slope].
    %       Tension_Damage, Compression_Damage:
    %           Nx3 [plastic history, damage, segment slope].
    %   Slopes are constant within each segment, with the right-hand slope
    %   at each knot and zero slope at the final knot (constant extrapolation).
    %   Displacement-based fields are removed; other properties are retained.

    validateattributes(Material.E,{'numeric'},{'scalar','real','finite','positive'});
    validateattributes(Material.v,{'numeric'},{'scalar','real','finite','>',-1,'<',0.5});
    validateattributes(Material.psi,{'numeric'},{'scalar','real','finite','>',0,'<',90});
    validateattributes(Material.ecc,{'numeric'},{'scalar','real','finite','positive'});
    validateattributes(Material.Kc,{'numeric'},{'scalar','real','finite','>',0.5,'<=',1});
    validateattributes(Material.rb0_rc0,{'numeric'},{'scalar','real','finite','>=',1});
    Material_hat=prepare(Material,'Compression',l_eq);
    Material_hat=prepare(Material_hat,'Tension',l_eq);
case 'Elastic Plastic Ductile Damage Model'
    % Use the same effective-stress hardening table as the plastic model.
    M=Material;
    M.Type='Elastic Plastic Model';
    M=Material_Preprocess(M,l_eq);
    Material_hat.Yield_Stress=M.Yield_Stress;
    validateattributes(Material.Ep_eqv_0,{'numeric'},{'scalar','real','finite','nonnegative'});
    % Damage: [plastic strain after initiation, damage].
    % Damage_Displacement: [plastic displacement after initiation, damage].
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
end

function M=prepare(M,prefix,l_eq)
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
    [S,D]=convert(S,D,M.E);
    M=rmfield(M,{sw,dw});
else
    S=M.(sn);
    D=M.(dn);
    [S,D]=convert(S,D,M.E);
end
M.(sn)=S;
M.(dn)=D;
end

function [S,D]=convert(S,D,E)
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
for j=1:numel(ms)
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
