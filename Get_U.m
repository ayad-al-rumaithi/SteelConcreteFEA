function U=Get_U(Model)

U=zeros(Model.NDOF,1);                           
for i=1:1:length(Model.Node) 
   U(Model.Node{i}.DOFx)=Model.Node{i}.Ux; 
   U(Model.Node{i}.DOFy)=Model.Node{i}.Uy; 
   U(Model.Node{i}.DOFz)=Model.Node{i}.Uz; 

end

end