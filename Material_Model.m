function [Material_State,D]=Material_Model(Material,Material_State,e)

Definition=Material_Definition(Material.Type);
Constitutive_Model=Definition.Constitutive_Model;
[Material_State,D]=Constitutive_Model(Material,Material_State,e);

end
