function [Nodes3D,Prisms,Bricks] = Mesh2D_to_Mesh3D_2(Nodes,Triangles,Quads,zz)

Triangles(:,4)=-10e10;
Mesh2D=[Triangles; Quads];

n=size(Nodes,1);
Nz=length(zz); 

Nodes3D=zeros(n*Nz,size(Nodes,2)+1);
Bricks=[];
NElement=size(Mesh2D,1);
if Nz>1
    Bricks=zeros(NElement*(Nz-1),2*size(Mesh2D,2));
end

for i=1:1:Nz-1
    
Nodes3D((i-1)*n+1:i*n,:)=[Nodes zz(i)*ones(n,1)];   

Bricks((i-1)*NElement+1:i*NElement,:)=[Mesh2D+(i-1)*n Mesh2D+i*n];
    
end

Nodes3D((Nz-1)*n+1:Nz*n,:)=[Nodes zz(Nz)*ones(n,1)];   

A=find(sum(Bricks,2)<0);
Prisms=Bricks(A,[1 2 3 5 6 7]);
Bricks(A,:)=[];

end

