function [Material_State,D]=Damage_Plasticity_Model(Material,Material_State,e)
% ========================================================================
% THREE-DIMENSIONAL CONCRETE DAMAGE-PLASTICITY MODEL
% ========================================================================
% PURPOSE
% Compute the updated stress, internal state variables and consistent
% algorithmic tangent stiffness for a three-dimensional, small-strain,
% nonassociated concrete damage-plasticity model at a material point.
% Hardening, softening and damage evolution are defined by user-supplied
% material curves.
%
% INPUTS
% Material: structure containing six scalar properties and four tables.
%   E       : Young's modulus, positive, in stress units.
%   v       : Poisson's ratio, -1 < v < 0.5.
%   psi     : dilation angle in degrees, 0 < psi < 90.
%   ecc     : positive dimensionless flow-potential eccentricity.
%   Kc      : ratio of the deviatoric stress invariant q on the tensile
%             and compressive meridians at equal pressure, 0.5 < Kc <= 1.
%   rb0_rc0 : initial equibiaxial/uniaxial compressive strength ratio >= 1.
%
% CONSTITUTIVE MATERIAL CURVES
% Each field is an N-by-3 numerical matrix, with N >= 2.
%
% Field                  Column 1   Column 2             Column 3
% Compression_Stress     k_Dc       H_c (effective)      dH_c/dk_Dc
% Tension_Stress         k_Dt       H_t (effective)      dH_t/dk_Dt
% Compression_Damage     k_Dc       d_c                  dd_c/dk_Dc
% Tension_Damage         k_Dt       d_t                  dd_t/dk_Dt
%
% k_Dc and k_Dt are nonnegative scalar internal variables governing
% compressive and tensile hardening, softening and damage evolution.
% Their increments are defined by the extreme principal plastic strain
% increments and a stress-state-dependent weighting function.
% H_c and H_t are positive effective uniaxial yield strength magnitudes
% in the same stress units as E; they are not nominal stresses.
% d_c and d_t are dimensionless damage variables in [0,1).
% Each history column starts at zero and increases strictly. Damage starts
% at zero and is nondecreasing. Strength may harden or soften.
% Column 3 contains the slope of column 2 with respect to column 1:
%   slope(i) = (value(i+1)-value(i))/(history(i+1)-history(i)).
% The last row has zero slope. Linear interpolation is used between
% knots, with the right segment slope at a knot and constant extrapolation
% beyond the final knot. Each table may have its own history knots.
% The constitutive tables must satisfy these admissibility conditions.
% Input validation is the responsibility of the calling procedure.
%
% Material_State: structure containing the committed state at the start
% of the increment, with the eight fields specified under STATE FIELDS.
% e: current total strain, a 6-by-1 column vector in the order
% [e11; e22; e33; gamma12; gamma23; gamma31], not a strain increment.
%
% OUTPUTS
% Material_State: updated trial state at the prescribed total strain e.
% In an incremental equilibrium solution, accept this state only upon
% global convergence; retain the last converged state during iterations.
% D: 6-by-6 algorithmic derivative of nominal stress with respect to total
% strain, with the committed state held fixed. Generally nonsymmetric.
%
% CONVENTIONS
% Tension positive; stress and E use consistent units (e.g. MPa).
% Voigt order [11 22 33 12 23 31]. Stress uses tensor shear components;
% strain uses engineering shear components (twice tensor shear).
% Strains, plastic histories and damage are dimensionless.
%
% STATE FIELDS (initially zero for virgin material)
% e, s, s_eff: 6-by-1 total strain, nominal stress, effective stress.
% k: accumulated plastic consistency parameter (plastic multiplier).
% k_Dt, k_Dc: tensile and compressive scalar internal variables.
% d_t, d_c: damage values evaluated from the respective history curves.
%
% ALGORITHM
% 1. Elastic effective-stress predictor and trial yield check.
% 2. Solve the plastic consistency and flow equations by Newton iteration
%    when the trial effective stress violates the yield criterion.
% 3. Differentiate the converged residual for the effective tangent.
% 4. Evaluate damage and apply the positive/negative stress spectral split.
% 5. Return candidate state and nominal algorithmic tangent.
%
% LIMITATIONS
% The analytical algorithmic tangent is obtained by implicit differentiation
% on differentiable constitutive branches, subject to numerical tolerances.
% At repeated extreme eigenvalues, vanishing principal stresses and table
% knots, selected generalized or one-sided derivatives are employed.
% A unique classical derivative need not exist at such states; centered
% finite differences of the full stress update need not reproduce the
% selected tangent. Failure of local convergence raises an error.
% Increment subdivision, viscous regularization and characteristic-length
% regularization are not performed internally.
% ========================================================================

% Material properties and constitutive curves
% ------------------------------------------
E=Material.E;
v=Material.v;

psi=Material.psi;
ecc=Material.ecc;
Kc=Material.Kc;
rb0_rc0=Material.rb0_rc0;

% Derived constitutive parameters.
psi_rad=psi*pi/180;
alpha=(rb0_rc0-1)/(2*rb0_rc0-1);
gamma=3*(1-Kc)/(2*Kc-1);
Ct=Material.Tension_Stress;
Cc=Material.Compression_Stress;
Dt=Material.Tension_Damage;
Dc=Material.Compression_Damage;

% Initial effective strengths. The flow potential uses fixed ft0.
ft0=Ct(1,2);
fc0=Cc(1,2);

% Local integration tolerances: tol_q regularizes invariant derivatives;
% tol_F defines the trial yield threshold and scaled consistency tolerance;
% tol_R defines the scaled flow residual tolerance. maxIter bounds the
% number of local Newton iterations.
tol_q=1e-12;
tol_F=1e-12;
tol_R=1e-12;
maxIter=100;

% Committed state: keep these histories fixed during local iterations.
e_i=Material_State.e;
s_i=Material_State.s_eff;
k_i=Material_State.k;
kt_i=Material_State.k_Dt;
kc_i=Material_State.k_Dc;

% Elastic stiffness and compliance (engineering shear strain convention).
G=E/(2*(1+v));
E_hat=E/((1-2*v)*(1+v));
D_e=blkdiag(E_hat*((1-2*v)*eye(3)+v*ones(3)),G*eye(3));
S_e=inv(D_e);

% Elastic predictor in effective stress space: damage does not modify
% the elastic operator or the yield criterion.
d_e=e-e_i;
s_e=s_i+D_e*d_e;

% Trial yield check using strengths at the committed histories.
[st,~]=DPM_InterpolateCurve(Ct,kt_i);
[sc,~]=DPM_InterpolateCurve(Cc,kc_i);
beta=(sc/st)*(1-alpha)-(1+alpha);
[F_e,~,~]=DPM_Yield(s_e,st,sc,alpha,beta,gamma,tol_q);
% Elastic unloading/reloading freezes plastic histories. The nominal
% tangent may still depend on the current spectral stress split.
if F_e<=tol_F
    s_eff=s_e;
    D_ep=D_e;
    k=k_i;
    kt=kt_i;
    kc=kc_i;
    gkt=zeros(6,1);
    gkc=gkt;
else

    strain_scale=max([1e-12,norm(d_e),norm(S_e*s_e)]);
    stress_scale=max([1,ft0,fc0,norm(s_e)]);

    % The local unknown vector x = [s; dk] comprises six effective stress
    % components and the plastic multiplier increment. Internal variables
    % are explicit functions of x and the prescribed strain. Residual
    % components 1:6 represent the flow equations in strain units;
    % component 7 represents yield consistency in stress units. Separate
    % normalization factors define a dimensionless residual norm.
    % Primary Newton corrector initialized at the elastic predictor.
    s=s_e;
    dk=0;
    converged=false;
    for it=1:maxIter
        [R,J,B,kt,kc,Ks,Ke]=residual(s,dk);
        if norm(R(1:6))<=tol_R*strain_scale && abs(R(7))<=tol_F*stress_scale
            converged=true;
            break
        end

        % Solve the analytical local Jacobian system.
        step=-J\R;
        if any(~isfinite(step))
            break
        end
        base=norm([R(1:6)/strain_scale;R(7)/stress_scale]);
        scale=1;
        accepted=false;

        % Backtracking line search: enforce a nonnegative plastic multiplier
        % increment and strict reduction of the normalized residual norm.
        while scale>=1e-8
            ss=s+scale*step(1:6);
            dd=dk+scale*step(7);
            if dd>=0
                Rt=residual(ss,dd);
                if norm([Rt(1:6)/strain_scale;Rt(7)/stress_scale])<base
                    s=ss;
                    dk=dd;
                    accepted=true;
                    break
                end
            end
            scale=scale/2;
        end
        if ~accepted
            break
        end
    end
    % If Newton fails, solve the flow equations by scalar reduction and
    % bracket the yield consistency equation in the plastic multiplier.
    if ~converged
        [s,dk]=scalar_return();
        [R,J,B,kt,kc,Ks,Ke]=residual(s,dk);
        converged=norm(R(1:6))<=tol_R*strain_scale && ...
                  abs(R(7))<=tol_F*stress_scale;
    end
    if ~converged
        error('DPM:ReturnMapping','Local return mapping did not converge.');
    end

    % Implicit differentiation of R(x,e)=0 gives J*(dx/de)=-B,
    % where J=dR/dx and B is the partial strain derivative at fixed x.
    % The first six rows of dx/de define the effective algorithmic tangent.
    X=-(J\B);
    D_ep=X(1:6,:);
    s_eff=s;
    k=k_i+dk;

    % Total history derivatives: dk_history/de = Ke + Ks*D_ep.
    K=Ke+Ks*D_ep;
    gkt=K(1,:)';
    gkc=K(2,:)';
end

% Damage update and nominal consistent tangent
% --------------------------------------------
% Elastic histories are frozen, so their gradients are zero.
% Damage slopes multiply the total history gradients.
[dt,mt]=DPM_InterpolateCurve(Dt,kt);
[dc,mc]=DPM_InterpolateCurve(Dc,kc);
gdt=mt*gkt;
gdc=mc*gkc;

% The undamaged tangent is recovered when both damage variables and
% their strain derivatives vanish; otherwise apply the spectral operator.
if dt==0 && dc==0 && ~any(gdt) && ~any(gdc)
    s=s_eff;
    D=D_ep;
else
    [s,D]=DPM_SplitDamageStressTangent(s_eff,D_ep,dt,dc,gdt,gdc);
end

% Updated material state (eight fields).
Material_State.e=e;
Material_State.s=s;
Material_State.s_eff=s_eff;
Material_State.k=k;
Material_State.k_Dt=kt;
Material_State.k_Dc=kc;
Material_State.d_t=dt;
Material_State.d_c=dc;

    % Scalar fallback for isotropic elasticity and the hyperbolic potential.
    function [ss,dd]=scalar_return()
        [pe,qe,dev,~,~]=DPM_Invariants(s_e,tol_q);
        A=ecc*ft0*tan(psi_rad);
        bulk=E/(3*(1-2*v));
        lo=0;
        hi=max(norm(d_e),ft0/E);
        % Expand until a sign-changing interval is found. This does not
        % establish uniqueness when the strength curves soften.
        for ib=1:maxIter
            sh=flow_stress(hi);
            Rh=residual(sh,hi);
            if Rh(7)<=0
                break
            end
            hi=2*hi;
        end
        if Rh(7)>0 || ~isfinite(Rh(7))
            error('DPM:ReturnMapping','Scalar yield root not bracketed.');
        end
        for ib=1:maxIter
            dd=lo+(hi-lo)/2;
            ss=flow_stress(dd);
            RR=residual(ss,dd);
            if norm(RR(1:6))<=tol_R*strain_scale && ...
                    abs(RR(7))<=tol_F*stress_scale
                return
            end
            if RR(7)>0
                lo=dd;
            else
                hi=dd;
            end
        end

        function sig=flow_stress(dl)
            % q + 3*G*dl*q/sqrt(A^2+q^2) = qe is monotonic in q.
            qlo=0;
            qhi=qe;
            for iq=1:80
                q=qlo+(qhi-qlo)/2;
                if q+3*G*dl*q/hypot(A,q)>qe
                    qhi=q;
                else
                    qlo=q;
                end
            end
            q=qlo+(qhi-qlo)/2;
            sig=dev/(1+3*G*dl/hypot(A,q));
            sig(1:3)=sig(1:3)-pe-bulk*dl*tan(psi_rad);
        end
    end

    % Coupled residual and its partial derivatives with respect to the
    % local unknown vector and prescribed total strain.
    function [R,J,B,kt,kc,Ks,Ke]=residual(ss,dd)
        % Histories evaluated from the fixed committed state, never accumulated
        % during Newton iterations. Ks and Ke are partial derivatives.
        [kt,kc,Ks,Ke]=DPM_PlasticHistories(ss,d_e,S_e,s_i,kt_i,kc_i);
        [st,ht]=DPM_InterpolateCurve(Ct,kt);
        [sc,hc]=DPM_InterpolateCurve(Cc,kc);
        beta=(sc/st)*(1-alpha)-(1+alpha);
        [F,Fs,~,Ft,Fc]=DPM_Yield(ss,st,sc,alpha,beta,gamma,tol_q);
        [~,Gs,Gss,~]=DPM_Flow(ss,ft0,psi_rad,ecc,tol_q);
        % Residual: elastic compliance correction plus plastic flow; yield consistency.
        R=[S_e*(ss-s_e)+dd*Gs;F];
        if nargout>1
    
            % Chain rule for strength-dependent yield consistency.
            % w = [F_,sigma_t * H_t' , F_,sigma_c * H_c'].
            % Ks = partial histories / partial effective stress.
            % Ke = partial histories / partial total strain.
            % The flow potential has fixed initial tensile strength.
            % Thus J11 = Se + dd*Gss, J12 = Gs, J22 = 0.
            % The yield row includes w*Ks; its explicit strain derivative is w*Ke.
        w=[Ft*ht,Fc*hc];
            J=[S_e+dd*Gss,Gs;Fs'+w*Ks,0];
            B=[-eye(6);w*Ke];
        end
    end
end

% ------------------------------------------------------------------------
% TABLE INTERPOLATION: return value y and local slope m at history x.
% Below the first knot the first value is held fixed. Above the last knot
% the required zero slope in the final row gives constant extrapolation.
function [y,m]=DPM_InterpolateCurve(C,x)
i=find(C(:,1)<=x,1,'last');
if isempty(i)
    y=C(1,2); m=0; return;
end
m=C(i,3);
y=C(i,2)+m*(x-C(i,1));
end

% ------------------------------------------------------------------------
% INTERNAL VARIABLE EVOLUTION
% Let dep = de - Se*(s-si) denote the plastic strain increment in Voigt
% coordinates, with extreme principal values emax and emin.
%   Delta k_Dt = r*max(emax,0)
%   Delta k_Dc = (1-r)*max(-emin,0)
% Here r is the tensile effective-stress weight. Both increments are
% nonnegative. Ks and Ke are the partial derivatives of [k_Dt;k_Dc]
% with respect to effective stress and total strain, respectively.
function [kt,kc,Ks,Ke]=DPM_PlasticHistories(s,de,Se,si,kti,kci)

% Evaluate the internal variables relative to the last converged state.
dep=de-Se*(s-si);
[r,gr]=DPM_TensionStressWeight(s);
[emax,gmax,emin,gmin]=DPM_ExtremePlasticStrains(dep);
pt=max(emax,0);
pc=max(-emin,0);
gpt=zeros(6,1);
gpc=gpt;
if emax>0
    gpt=gmax;
end
if emin<0
    gpc=-gmin;
end
kt=kti+r*pt;
kc=kci+(1-r)*pc;

% At fixed stress, dep changes directly with total strain.
% At fixed strain, dep changes by -Se*ds; r also changes with stress.
Ke=[r*gpt';(1-r)*gpc'];
Ks=-Ke*Se+[pt*gr';-pc*gr'];
end

% ------------------------------------------------------------------------
% YIELD FUNCTION: p is positive in compression, q is von Mises equivalent
% stress, and sigma_max is the largest effective principal stress.
% beta depends on the current effective strengths. Ft and Fc in the caller
% are partial derivatives including this dependence of beta.
function [F,dF_ds,aux,dF_dt,dF_dc] = DPM_Yield(s,sigma_t,sigma_c,alpha,beta,gamma,tol_q)
% Lubliner-Lee-Fenves concrete plasticity yield surface.
%
% F = 1/(1-alpha) * [ q - 3*alpha*p
%                     + beta*<sigma_max>
%                     - gamma*<-sigma_max> ] - sigma_c
%
% The stress gradient holds strengths fixed. The two additional derivatives
% account for evolving strengths in the coupled return mapping.

[p,q,sdev,sigma_max,Pmax] = DPM_Invariants(s,tol_q);

pos = max(sigma_max,0);
neg = max(-sigma_max,0);

F = (q - 3*alpha*p + beta*pos - gamma*neg)/(1-alpha) - sigma_c;

dp = [-1/3;-1/3;-1/3;0;0;0];

if q > tol_q
    dq = [3/(2*q)*sdev(1);...
          3/(2*q)*sdev(2);
          ...
          3/(2*q)*sdev(3);
          ...
          3/q*sdev(4);
          ...
          3/q*sdev(5);
          ...
          3/q*sdev(6)];
else
    dq = zeros(6,1);
end

dsm = [Pmax(1,1);Pmax(2,2);Pmax(3,3);...
       2*Pmax(1,2);
       2*Pmax(2,3);
       2*Pmax(3,1)];

% Centered subgradient at the Macaulay-bracket corner.
if abs(sigma_max) <= 10*tol_q
    dbr_pos = 0.5*dsm;
    dbr_neg = -0.5*dsm;
elseif sigma_max > 0
    dbr_pos = dsm;
    dbr_neg = zeros(6,1);
else
    dbr_pos = zeros(6,1);
    dbr_neg = -dsm;
end

dF_ds = (dq - 3*alpha*dp + beta*dbr_pos - gamma*dbr_neg)/(1-alpha);

dF_dt = -sigma_c*pos/sigma_t^2;
dF_dc = pos/sigma_t-1;
aux.p=p;
aux.q=q;
aux.sdev=sdev;
aux.sigma_max=sigma_max;
end


% ------------------------------------------------------------------------
% FLOW POTENTIAL: nonassociated flow, independent of current damage and
% current hardening strengths. The initial tensile strength fixes the
% hyperbolic rounding parameter. Its gradient is work-conjugate to the
% stress Voigt vector and gives engineering plastic strain increments.
function [G,dG_ds,d2G_ds2,aux] = DPM_Flow(s,ft0,psi_rad,ecc,tol_q)
% G = sqrt((ecc*ft0*tan(psi_rad))^2 + q^2) - p*tan(psi_rad)
%
% The gradient and Hessian used by Newton and the consistent tangent are
% analytical. No finite-difference derivatives are used here.

[p,q,sdev,~,~]=DPM_Invariants(s,tol_q);

A=ecc*ft0*tan(psi_rad);
R=sqrt(A^2+q^2);

G=R-p*tan(psi_rad);

dp=[-1/3;-1/3;-1/3;0;0;0];

% q^2 = s' * Mq * s for stress Voigt order [11 22 33 12 23 31].
Mq = [ 1.0 -0.5 -0.5  0 0 0;...
      -0.5  1.0 -0.5  0 0 0;
      ...
      -0.5 -0.5  1.0  0 0 0;
      ...
       0    0    0     3 0 0;
       ...
       0    0    0     0 3 0;
       ...
       0    0    0     0 0 3];

if q>tol_q
    dq=(Mq*s)/q;
    d2q=Mq/q-(dq*dq')/q;
else
    % At q=0, q itself is nondifferentiable. The hyperbolic potential G,
    % however, is smooth because A>0 for the present DPM parameters.
    dq=zeros(6,1);
    d2q=zeros(6,6);
end

dG_ds=(q/R)*dq-tan(psi_rad)*dp;

% Exact Hessian away from q=0:
% d2G = (A^2/R^3) dq*dq' + (q/R) d2q.
% At q=0, use the finite analytical limit d2G = Mq/A.
if q>tol_q
    d2G_ds2=(A^2/R^3)*(dq*dq')+(q/R)*d2q;
else
    d2G_ds2=Mq/A;
end

% Enforce analytical symmetry to within floating-point precision.
d2G_ds2=0.5*(d2G_ds2+d2G_ds2');

aux.p=p;
aux.q=q;
aux.A=A;
end


% ------------------------------------------------------------------------
% STRESS INVARIANTS: return p, q, deviatoric stress in Voigt form, maximum
% principal stress and its selected tensor gradient. Averaging projectors
% over a repeated eigenspace avoids arbitrary eigenvector dependence;
% it is not a unique directional derivative for all perturbations.
function [p,q,sdev,sigma_max,Pmax]=DPM_Invariants(s,tol_q)
Smat=[s(1) s(4) s(6);...
      s(4) s(2) s(5);
      ...
      s(6) s(5) s(3)];

[V,L]=eig(Smat);
lam=diag(L);
[lam,idx]=sort(lam,'descend');
V=V(:,idx);

sigma_max=lam(1);

% Derivative/subgradient of the maximum principal stress.
%
% For a unique maximum principal stress:
%     d(sigma_max)/dS = n_max*n_max'
%
eig_scale = max([1;abs(lam)]);
eig_tol   = 1.0e-10*eig_scale;

is_max = abs(lam-sigma_max) <= eig_tol;
m_max  = sum(is_max);

Vmax = V(:,is_max);
Pmax = (Vmax*Vmax')/m_max;

% Enforce analytical symmetry to within floating-point precision.
Pmax = 0.5*(Pmax+Pmax');

I1=trace(Smat);
p=-I1/3;

sdev=Smat+ p*eye(3);

J2tensor=0.5*sum(sum(sdev.*sdev));
q=sqrt(max(0,3*J2tensor));

if q<tol_q
    sdev=[sdev(1,1);sdev(2,2);sdev(3,3);...
          sdev(1,2);
          sdev(2,3);
          sdev(3,1)];
else
    sdev=[sdev(1,1);sdev(2,2);sdev(3,3);...
          sdev(1,2);
          sdev(2,3);
          sdev(3,1)];
end
end


% ========================================================================
% Stress tensor conversion: no factor of two on tensor shear stresses.
function T = DPM_VoigtStressTensor(v)
T = [v(1),v(4),v(6);v(4),v(2),v(5);v(6),v(5),v(3)];
end

% Inverse stress tensor conversion in the same Voigt ordering.
function v = DPM_TensorStressVoigt(T)
v = [T(1,1);T(2,2);T(3,3);T(1,2);T(2,3);T(3,1)];
end

% ------------------------------------------------------------------------
% STRESS-STATE WEIGHTING FUNCTION
% For nonzero effective stress, r = sum(max(lam,0))/sum(abs(lam)),
% where lam denotes the effective principal stresses. The weight is unity
% for positive semidefinite stress and zero for negative semidefinite
% stress. Its gradient follows from the quotient rule. At vanishing
% stress norm the selected value and gradient are zero; the function
% has no unique continuous extension to the origin.
function [r,grad] = DPM_TensionStressWeight(s)
% Centered derivatives of the positive-part and absolute-value functions
% are selected for principal stresses within the numerical zero tolerance.
T=DPM_VoigtStressTensor(s);
[V,L]=eig(T);
lam=diag(L);
tol=1e-12*max(1,max(abs(lam)));
p=max(lam,0);
a=sum(p);
b=sum(abs(lam));
grad=zeros(6,1);
if b<=tol
    r=0; % Numerical convention at vanishing effective stress.
    return
end
r=a/b;
ga=zeros(3,3);
gb=zeros(3,3);
for i=1:3
    if lam(i)>tol
        da=1;
        db=1;
    elseif lam(i)<-tol
        da=0;
        db=-1;
    else
        da=0.5;
        db=0;
    end
    ga=ga+da*(V(:,i)*V(:,i)');
    gb=gb+db*(V(:,i)*V(:,i)');
end
gr=(b*ga-a*gb)/(b*b);
grad=[gr(1,1);gr(2,2);gr(3,3);...
      2*gr(1,2);
      2*gr(2,3);
      2*gr(3,1)];
end

% ------------------------------------------------------------------------
% PLASTIC STRAIN EXTREMES: eigenvalues of the incremental strain tensor.
% Gradients use engineering shear coordinates, hence no factor of two on
% projector off-diagonals. Repeated extreme eigenspaces use averaged
% projectors; the resulting selection is not a universal directional slope.
function [emax,gmax,emin,gmin] = DPM_ExtremePlasticStrains(dep)
T=[dep(1) dep(4)/2 dep(6)/2;...
   dep(4)/2 dep(2) dep(5)/2;
   ...
   dep(6)/2 dep(5)/2 dep(3)];
[V,L]=eig(T);
lam=diag(L);
emax=max(lam);
emin=min(lam);
tol=1e-10*max(1,max(abs(lam)));
imax=abs(lam-emax)<=tol;
imin=abs(lam-emin)<=tol;
Pmax=(V(:,imax)*V(:,imax)')/sum(imax);
Pmin=(V(:,imin)*V(:,imin)')/sum(imin);
gmax=[Pmax(1,1);Pmax(2,2);Pmax(3,3);...
      Pmax(1,2);
      Pmax(2,3);
      Pmax(3,1)];
gmin=[Pmin(1,1);Pmin(2,2);Pmin(3,3);...
      Pmin(1,2);
      Pmin(2,3);
      Pmin(3,1)];
end

% ------------------------------------------------------------------------
% SPECTRAL DAMAGE OPERATOR
% The nominal stress tensor is (1-dt)*Sp + (1-dc)*Sn, where Sp and Sn
% are the positive and negative spectral parts of the effective stress.
% Independent degradation of these parts represents unilateral stiffness
% recovery upon stress reversal, subject to the respective damage levels.
% The Loewner matrix represents the Frechet derivative of the positive
% spectral part on smooth branches, including principal-axis rotation.
% At zero eigenvalues a centered generalized linear operator is selected.
% The nominal algorithmic tangent follows from the chain rule:
%   D_nom = A*D_ep - Sp_voigt*gdt' - Sn_voigt*gdc'.
% A is the partial nominal stress derivative at fixed damage; gdt and
% gdc are total damage gradients with respect to the prescribed strain.
function [s_nom,D_nom] = DPM_SplitDamageStressTangent(s_eff,D_ep,dt,dc,gdt,gdc)
S = DPM_VoigtStressTensor(s_eff);
[V,L] = eig(S);
lam = diag(L);
pos = max(lam,0);
neg = min(lam,0);
Sp = V*diag(pos)*V';
Sn = V*diag(neg)*V';
s_nom = DPM_TensorStressVoigt((1-dt)*Sp+(1-dc)*Sn);

% Loewner matrix for positive-part spectral function.
scale = max(1,max(abs(lam)));
Lpos = zeros(3,3);
for i=1:3
    for j=1:3
        if i==j
            if lam(i)>1e-12*scale
                Lpos(i,j)=1;
            elseif lam(i)<-1e-12*scale
                Lpos(i,j)=0;
            else
                Lpos(i,j)=0.5;
            end
        elseif abs(lam(i)-lam(j))>1e-12*scale
            Lpos(i,j)=(pos(i)-pos(j))/(lam(i)-lam(j));
        else
            if lam(i)>1e-12*scale && lam(j)>1e-12*scale
                Lpos(i,j)=1;
            elseif lam(i)<-1e-12*scale && lam(j)<-1e-12*scale
                Lpos(i,j)=0;
            else
                Lpos(i,j)=0.5;
            end
        end
    end
end

% d(sigma_nom)/d(s_eff) = (1-dc)*I + (dc-dt)*d(S_positive)/dS.
% Assemble the spectral derivative by its action on the six stress
% basis tensors in Voigt coordinates.
A=(1-dc)*eye(6);
if dt ~= dc
    for j=1:6
        basis=zeros(6,1);
        basis(j)=1;
        B=V'*DPM_VoigtStressTensor(basis)*V;
        dSp=V*(Lpos.*B)*V';
        A(:,j)=A(:,j)+(dc-dt)*DPM_TensorStressVoigt(dSp);
    end
end
D_nom=A*D_ep-DPM_TensorStressVoigt(Sp)*gdt' ...
              -DPM_TensorStressVoigt(Sn)*gdc';
end
