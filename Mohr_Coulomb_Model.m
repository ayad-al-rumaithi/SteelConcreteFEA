function [Material_State,D_ep]=Mohr_Coulomb_Model(Material,Material_State,e)

%Material properties
%--------------------
E=Material.E;
v=Material.v;
H=Material.Cohesion;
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
C=D_e(1:3,1:3);
s_e=s_i+D_e*(e-e_i);

%Yield function
%--------------
a=1+sind(Material.phi);
b=1-sind(Material.phi);
p=1+sind(Material.psi);
r=1-sind(Material.psi);
z=2*cosd(Material.phi);
[V,T]=eig(to_tensor(s_e));
[t,order]=sort(diag(T),'descend');
V=V(:,order);
j0=find(H(:,1)<=k_i,1,'last');
c_i=H(j0,2)+H(j0,3)*(k_i-H(j0,1));
f=a*t(1)-b*t(3)-z*c_i;

if f<0
    s=s_e;
    k=k_i;
    D_ep=D_e;
else

    % Six planes; first three define the ordered sector.
    pairs=[1 3;2 3;1 2;3 1;3 2;2 1];
    N=zeros(3,6); M=N;
    for i=1:6
        N(pairs(i,1),i)=a; N(pairs(i,2),i)=-b;
        M(pairs(i,1),i)=p; M(pairs(i,2),i)=-r;
    end
    sets=cell(1,44); % Three ordered-sector sets and 41 plane combinations.
    sets{1}=1;
    sets{2}=[1;2];
    sets{3}=[1;3];
    nSet=3;
    % At the apex all six planes are active. A nonnegative flow
    % representation needs at most three independent generators.
    for n=1:3
        Asets=nchoosek(1:6,n);
        for i=1:size(Asets,1)
            nSet=nSet+1;
            sets{nSet}=Asets(i,:).';
        end
    end
    found=false;
    stol=1e-10*max([1;abs(t);z*H(:,2)]);
    ktol=stol/E;
    for j=j0:size(H,1)
        h=H(j,3);
        cbar=H(j,2)+h*(k_i-H(j,1));
        for l=1:length(sets)
            ids=sets{l};
            n=N(:,ids); m=M(:,ids);
            u=ones(length(ids),1);
            A=n'*C*m+z*h*(u*u');
            if rcond(A)<1e-13
                continue;
            end
            dl=A\(n'*t-z*cbar*u);
            if any(dl < -ktol), continue; end
            dk=sum(dl);
            k=k_i+dk;
            if k<H(j,1)-ktol || dk<0, continue; end
            if j<size(H,1) && k>=H(j+1,1), continue; end
            s=t-C*m*dl;
            c=cbar+h*dk;
            if any(diff(s)>stol) || any(N'*s-z*c>stol), continue; end
            if max(abs(n'*s-z*c))>stol, continue; end
            apex=max(s)-min(s)<=stol;
            if l>3 && ~apex, continue; end
            if apex
                den=2*K*sind(Material.psi)+h*cotd(Material.phi);
                if den<=0, continue; end
                B=K*h*cotd(Material.phi)/den*ones(3);
                s=mean(s)*ones(3,1);
            else
                B=C-C*m*(A\(n'*C));
            end
            found=true;
            break;
        end
        if found, break; end
    end
    if ~found
        error('MohrCoulomb:ReturnMapping','No admissible nonsingular Mohr-Coulomb return found. Check apex degeneracy and material parameters.');
    end

    compression_edge=isequal(ids,[1;2]);
    extension_edge=isequal(ids,[1;3]);

    % Spectral derivative: principal-value response and rotation of axes.
    D_ep=zeros(6);
    for j=1:6
        de=zeros(6,1); de(j)=1;
        de(4:6)=de(4:6)/2;
        de=V'*to_tensor(de)*V;
        ds=diag(B*diag(de));
        for i=1:2
            for l=i+1:3
                gap=t(i)-t(l);
                if apex || (compression_edge && i==1 && l==2) || ...
                        (extension_edge && i==2 && l==3)
                    % Equal returned principal stresses on the active edge.
                    q=0;
                elseif abs(gap)>64*eps(max(1,max(abs(t))))
                    q=2*G*(s(i)-s(l))/gap;
                else
                    % Repeated eigenvalues: symmetric limiting derivative.
                    q=(B(i,i)+B(l,l)-B(i,l)-B(l,i))/2;
                end
                ds(i,l)=q*de(i,l);
                ds(l,i)=ds(i,l);
            end
        end
        D_ep(:,j)=to_vector(V*ds*V');
    end
    s=to_vector(V*diag(s)*V');
end

Material_State.e=e;
Material_State.s=s;
Material_State.k=k;
end

function T=to_tensor(s)
T=[s(1) s(4) s(6);s(4) s(2) s(5);s(6) s(5) s(3)];
end

function s=to_vector(T)
s=[T(1,1);T(2,2);T(3,3);T(1,2);T(2,3);T(3,1)];
end
