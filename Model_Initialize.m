function Model=Model_Initialize(Model)

% Initialize a new model once, before defining its loading steps.
% Do not call again when continuing from a previously analyzed model.

disp('-Initialize Model');

Model.NDOF=3*length(Model.Node);
Model.Analysis_Status.Analyzed=0;
Model.Force=[];

for i=1:1:length(Model.Node)
    Model.Node{i}.Ux=0;
    Model.Node{i}.Uy=0;
    Model.Node{i}.Uz=0;
end

for i=1:1:length(Model.Element)
    m=Model.Element{i}.Material;
    validateattributes(m,{'numeric'},{'scalar','real','finite','integer','positive','<=',length(Model.Material)},...
        'Model_Initialize','Element.Material');
    if isempty(Model.Material{m})
        error('Model_Initialize:UndefinedMaterial','Material %d of element %d is undefined.',m,i);
    end
    
    switch Model.Material{m}.Type
    case 'Elastic Model'
        Material_State=struct('e',zeros(6,1),'s',zeros(6,1));
    case {'Elastic Plastic Model','Mohr Coulomb Model'}
        Material_State=struct('e',zeros(6,1),'s',zeros(6,1),'k',0);
    case 'Damage Plasticity Model'
        Material_State=struct('e',zeros(6,1),'s',zeros(6,1),'s_eff',zeros(6,1),...
                              'k',0,'k_Dt',0,'k_Dc',0,'d_t',0,'d_c',0);
    case 'Elastic Plastic Ductile Damage Model'
        Material_State=struct('e',zeros(6,1),'s',zeros(6,1),'s_eff',zeros(6,1),...
                              'k',0,'k_D',0,'d',0);
    case 'Elastic Model 1D'
        Material_State=struct('e',0,'s',0);
    case {'Elastic Plastic Model 1D','Traction Separation Model 1D'}
        Material_State=struct('e',0,'s',0,'k',0);
    otherwise
        error('Unsupported material type: %s',Model.Material{m}.Type);
    end

    Definition=Element_Definition(Model.Element{i}.Type);
    if length(Material_State.e)~=Definition.N_Components
        error('Model_Initialize:IncompatibleMaterial',...
              'Material type %s is incompatible with element %d (%s).',Model.Material{m}.Type,i,Model.Element{i}.Type);
    end

    N_Int=Model.Element{i}.No_Int_Points;
    Integration_Rule=Definition.Integration_Rule;
    Integration_Rule(N_Int,Model.Element{i}.Type);
    Model.Element{i}.Integration_Points=cell(1,N_Int);
    for j=1:1:N_Int
        Model.Element{i}.Integration_Points{j}=Material_State;
    end
end

disp(' ');

end