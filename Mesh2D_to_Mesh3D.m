function [Nodes3D,Mesh3D] = Mesh2D_to_Mesh3D(Nodes,Mesh2D,zz)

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

