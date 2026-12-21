function Model=Model_Initialize(Model)

% Initialize a new model once, before defining its loading steps.
% Continue successive jobs without initializing the model again.

if isfield(Model,'Initialized') && Model.Initialized
    error('Model_Initialize:AlreadyInitialized',...
          'The model has already been initialized.');
end

disp('-Initialize Model');

Model.NDOF=3*length(Model.Node);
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
    
    Definition=Material_Definition(Model.Material{m}.Type);
    Material_State=Definition.Initial_State;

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

Model=Model_Update_Elements(Model,Model);
disp('-Update Model Elements');
Model.Initialized=true;

disp(' ');

end
