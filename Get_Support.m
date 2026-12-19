function [Support]=Get_Support(Model)

Support=zeros(length(Model.Constraint),1);
for i=1:1:length(Model.Constraint)                         
    Support(i)=Model.Constraint{i}.DOF;
end

end