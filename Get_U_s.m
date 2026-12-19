function [U_s]=Get_U_s(Model)

U_s=zeros(length(Model.Constraint),1);
for i=1:1:length(Model.Constraint)                         
    U_s(i)=Model.Constraint{i}.U;
end

end
