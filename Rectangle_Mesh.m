function [Nodes, Rectangles]=Rectangle_Mesh(xx,yy)

Check_Coordinates(xx,'xx');
Check_Coordinates(yy,'yy');

Nx=length(xx);
Ny=length(yy);

Nodes=zeros(Nx*Ny,2);
Rectangles=zeros(max(Nx-1,0)*max(Ny-1,0),4);

for j=1:1:Ny
for i=1:1:Nx
c=Nx*(j-1)+i;    
Nodes(c,1)=xx(i);
Nodes(c,2)=yy(j);    
end
end

for j=1:1:Ny-1
for i=1:1:Nx-1
d=(Nx-1)*(j-1)+i;    
Rectangles(d,1)=Nx*(j-1)+i;
Rectangles(d,2)=Nx*(j-1)+i+1;
Rectangles(d,3)=Nx*j+i+1;
Rectangles(d,4)=Nx*j+i;
end
end

end

function Check_Coordinates(Coordinates,Name)
% Retain empty and single-coordinate grids.
if ~isnumeric(Coordinates) || ~isreal(Coordinates) || ...
   ~(isvector(Coordinates) || isequal(size(Coordinates),[0 0])) || ...
   any(~isfinite(Coordinates(:)))
    error('Rectangle_Mesh:InvalidCoordinates',...
          '%s must be a real finite numeric vector.',Name);
end
Coordinates=Coordinates(:);
if ~(all(Coordinates(2:end)>Coordinates(1:end-1)) || ...
     all(Coordinates(2:end)<Coordinates(1:end-1)))
    error('Rectangle_Mesh:InvalidCoordinateOrder',...
          '%s must be strictly increasing or decreasing.',Name);
end
end
