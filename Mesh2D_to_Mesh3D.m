function [Nodes3D,Mesh3D] = Mesh2D_to_Mesh3D(Nodes,Mesh2D,zz)

if ~isnumeric(Nodes) || ~isreal(Nodes) || ~ismatrix(Nodes) || ...
   size(Nodes,2)~=2 || any(~isfinite(Nodes(:)))
    error('Mesh2D_to_Mesh3D:InvalidNodes','Nodes must be a real finite N-by-2 numeric matrix.');
end
if ~isnumeric(zz) || ~isreal(zz) || ~isvector(zz) || ...
   isempty(zz) || any(~isfinite(zz(:)))
    error('Mesh2D_to_Mesh3D:InvalidCoordinates','zz must be a nonempty real finite numeric vector.');
end
if ~(all(zz(2:end)>zz(1:end-1)) || all(zz(2:end)<zz(1:end-1)))
    error('Mesh2D_to_Mesh3D:InvalidCoordinateOrder','zz must be strictly increasing or decreasing.');
end

Check_Connectivity(Mesh2D,size(Nodes,1));

% Avoid truncation and overflow when integer arrays are supplied.
if isinteger(Nodes); Nodes=double(Nodes); end
if isinteger(Mesh2D); Mesh2D=double(Mesh2D); end
if isinteger(zz); zz=double(zz); end

n=size(Nodes,1);
Nz=length(zz); 

Nodes3D=zeros(n*Nz,size(Nodes,2)+1);
Mesh3D=[];
NElement=size(Mesh2D,1);
if Nz>1
    Mesh3D=zeros(NElement*(Nz-1),2*size(Mesh2D,2));
end

for i=1:1:Nz-1
    
Nodes3D((i-1)*n+1:i*n,:)=[Nodes zz(i)*ones(n,1)];   

Mesh3D((i-1)*NElement+1:i*NElement,:)=[Mesh2D+(i-1)*n Mesh2D+i*n];
    
end

Nodes3D((Nz-1)*n+1:Nz*n,:)=[Nodes zz(Nz)*ones(n,1)];   

end

function Check_Connectivity(Mesh,NNode)
if ~isnumeric(Mesh) || ~isreal(Mesh) || ~ismatrix(Mesh) || ...
   (size(Mesh,2)<3 && ~isequal(size(Mesh),[0 0])) || ...
   any(~isfinite(Mesh(:)))
    error('Mesh2D_to_Mesh3D:InvalidConnectivity',...
          'Mesh2D must be a numeric connectivity matrix with at least three columns, or [].');
end
if any(Mesh(:)~=fix(Mesh(:))) || any(Mesh(:)<1) || any(Mesh(:)>NNode)
    error('Mesh2D_to_Mesh3D:InvalidNodeIndex',...
          'Connectivity must contain integer node indices from 1 to %d.',NNode);
end
if isempty(Mesh); return; end
Sorted=sort(Mesh,2);
if any(any(Sorted(:,2:end)==Sorted(:,1:end-1)))
    error('Mesh2D_to_Mesh3D:RepeatedNode','Each element must contain distinct node indices.');
end
end
