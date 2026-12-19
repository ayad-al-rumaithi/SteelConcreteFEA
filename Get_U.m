function U=Get_U(Model)

U=zeros(Model.NDOF,1);                           
for i=1:1:length(Model.Node) 
   U(Model.Node{i}.DOFx,1)=Model.Node{i}.Ux; 
   U(Model.Node{i}.DOFy,1)=Model.Node{i}.Uy; 
   U(Model.Node{i}.DOFz,1)=Model.Node{i}.Uz; 

end

end