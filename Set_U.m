function Model=Set_U(Model,U)
t1=length(Model.Node);                                    
for i=1:1:t1
Model.Node{i}.Ux=U(Model.Node{i}.DOFx);
Model.Node{i}.Uy=U(Model.Node{i}.DOFy);
Model.Node{i}.Uz=U(Model.Node{i}.DOFz);

end

end