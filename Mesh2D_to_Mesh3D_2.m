function [Nodes3D,Prisms,Bricks] = Mesh2D_to_Mesh3D_2(Nodes,Triangles,Quads,zz)

if ~isnumeric(Nodes) || ~isreal(Nodes) || ~ismatrix(Nodes) || ...
   size(Nodes,2)~=2 || any(~isfinite(Nodes(:)))
    error('Mesh2D_to_Mesh3D_2:InvalidNodes','Nodes must be a real finite N-by-2 numeric matrix.');
end
if ~isnumeric(zz) || ~isreal(zz) || ~isvector(zz) || ...
   isempty(zz) || any(~isfinite(zz(:)))
    error('Mesh2D_to_Mesh3D_2:InvalidCoordinates','zz must be a nonempty real finite numeric vector.');
end
if ~(all(zz(2:end)>zz(1:end-1)) || all(zz(2:end)<zz(1:end-1)))
    error('Mesh2D_to_Mesh3D_2:InvalidCoordinateOrder','zz must be strictly increasing or decreasing.');
end

n=size(Nodes,1);
Check_Connectivity(Triangles,n,3,'Triangles');
Check_Connectivity(Quads,n,4,'Quads');

% Avoid truncation and overflow when integer arrays are supplied.
if isinteger(Nodes); Nodes=double(Nodes); end
if isinteger(Triangles); Triangles=double(Triangles); end
if isinteger(Quads); Quads=double(Quads); end
if isinteger(zz); zz=double(zz); end

% Use explicit empty connectivity matrices for absent element types.
if isempty(Triangles); Triangles=zeros(0,3); end
if isempty(Quads); Quads=zeros(0,4); end

Nz=length(zz);
NTriangles=size(Triangles,1);
NQuads=size(Quads,1);
Nodes3D=zeros(n*Nz,3);
Prisms=zeros(NTriangles*(Nz-1),6);
Bricks=[];
if Nz>1
    Bricks=zeros(NQuads*(Nz-1),8);
end

for i=1:1:Nz-1
    Nodes3D((i-1)*n+1:i*n,:)=[Nodes zz(i)*ones(n,1)];
    Prisms((i-1)*NTriangles+1:i*NTriangles,:)=[Triangles+(i-1)*n Triangles+i*n];
    Bricks((i-1)*NQuads+1:i*NQuads,:)=[Quads+(i-1)*n Quads+i*n];
end
Nodes3D((Nz-1)*n+1:Nz*n,:)=[Nodes zz(Nz)*ones(n,1)];

end

function Check_Connectivity(Mesh,NNode,NNodes_Element,Name)
if ~isnumeric(Mesh) || ~isreal(Mesh) || ~ismatrix(Mesh) || ...
   (size(Mesh,2)~=NNodes_Element && ~isequal(size(Mesh),[0 0])) || ...
   any(~isfinite(Mesh(:)))
    error('Mesh2D_to_Mesh3D_2:InvalidConnectivity',...
          '%s must be a numeric connectivity matrix with %d columns.',Name,NNodes_Element);
end
if any(Mesh(:)~=fix(Mesh(:))) || any(Mesh(:)<1) || any(Mesh(:)>NNode)
    error('Mesh2D_to_Mesh3D_2:InvalidNodeIndex',...
          'Connectivity must contain integer node indices from 1 to %d.',NNode);
end
if isempty(Mesh); return; end
Sorted=sort(Mesh,2);
if any(any(Sorted(:,2:end)==Sorted(:,1:end-1)))
    error('Mesh2D_to_Mesh3D_2:RepeatedNode','Each element must contain distinct node indices.');
end
end
