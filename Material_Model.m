function [Material_State,D]=Material_Model(Material,Material_State,e)

switch Material.Type
case 'Elastic Model'
    [Material_State,D]=Elastic_Model(Material,Material_State,e);
case 'Elastic Plastic Model'
    [Material_State,D]=Elastic_Plastic_Model(Material,Material_State,e);
case 'Damage Plasticity Model'
    [Material_State,D]=Damage_Plasticity_Model(Material,Material_State,e);
case 'Elastic Plastic Ductile Damage Model'
    [Material_State,D]=Elastic_Plastic_Ductile_Damage_Model(Material,Material_State,e);
case 'Mohr Coulomb Model'
    [Material_State,D]=Mohr_Coulomb_Model(Material,Material_State,e);
case 'Elastic Model 1D'
    [Material_State,D]=Elastic_Model_1D(Material,Material_State,e);
case 'Elastic Plastic Model 1D'
    [Material_State,D]=Elastic_Plastic_Model_1D(Material,Material_State,e);
case 'Traction Separation Model 1D'
    [Material_State,D]=Traction_Separation_Model_1D(Material,Material_State,e);
otherwise
    error('Unsupported material type: %s',Material.Type);
end

end
