function Model=Model_Initialize(Model)

% Initialize a new model once, before defining its loading steps.
% Continue successive jobs without initializing the model again.

if isfield(Model,'Initialized') && Model.Initialized
    error('Model_Initialize:AlreadyInitialized',...
          'The model has already been initialized.');
end

disp('-Initialize Model');

Check_Collection(Model,'Node');
Check_Collection(Model,'Element');
NNode=length(Model.Node);
Model.NDOF=3*NNode;
Model.Force=[];

DOFs=zeros(Model.NDOF,1);
for i=1:1:NNode
    DOFs(3*i-2:3*i,1)=Check_Node(Model.Node{i},Model.NDOF,i);
    Model.Node{i}.Ux=0;
    Model.Node{i}.Uy=0;
    Model.Node{i}.Uz=0;
end
if length(unique(DOFs))~=Model.NDOF
    error('Model_Initialize:DuplicateDOF','Node DOFs must be unique.');
end

Check_Constraints(Model);

for i=1:1:length(Model.Element)
    Element=Model.Element{i};
    m=Element.Material;
    validateattributes(m,{'numeric'},{'scalar','real','finite','integer','positive','<=',length(Model.Material)},...
        'Model_Initialize','Element.Material');
    if isempty(Model.Material{m})
        error('Model_Initialize:UndefinedMaterial','Material %d of element %d is undefined.',m,i);
    end

    Definition=Material_Definition(Model.Material{m}.Type);
    Material_State=Definition.Initial_State;

    Definition=Element_Definition(Element.Type);
    if length(Material_State.e)~=Definition.N_Components
        error('Model_Initialize:IncompatibleMaterial',...
              'Material type %s is incompatible with element %d (%s).',Model.Material{m}.Type,i,Element.Type);
    end

    Check_Element(Element,Definition,NNode,i);

    N_Int=Element.No_Int_Points;
    Integration_Rule=Definition.Integration_Rule;
    Integration_Rule(N_Int,Element.Type);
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

function Check_Collection(Model,Name)
% Node and element numbers are consecutive cell indices.
if ~isfield(Model,Name) || ~iscell(Model.(Name))
    error('Model_Initialize:InvalidCollection','Model.%s must be a cell vector.',Name);
end
Collection=Model.(Name);
if ~isvector(Collection) && ~isequal(size(Collection),[0 0])
    error('Model_Initialize:InvalidCollection','Model.%s must be a row or column cell vector.',Name);
end
for i=1:1:length(Collection)
    if ~isstruct(Collection{i}) || ~isscalar(Collection{i})
        error('Model_Initialize:InvalidNumbering',...
              'Model.%s has an empty or invalid entry at index %d.',Name,i);
    end
end
end

function Check_Constraints(Model)
if ~isfield(Model,'Constraint')
    error('Model_Initialize:InvalidConstraints','Model.Constraint is missing.');
end
Constraint=Model.Constraint;
if isempty(Constraint) && (iscell(Constraint) || (isnumeric(Constraint) && isreal(Constraint))) && ...
   (isvector(Constraint) || isequal(size(Constraint),[0 0]))
    return
end
if ~iscell(Constraint) || ~isvector(Constraint)
    error('Model_Initialize:InvalidConstraints','Model.Constraint must be a cell vector or empty.');
end

DOFs=zeros(length(Constraint),1);
for i=1:1:length(Constraint)
    C=Constraint{i};
    if ~isstruct(C) || ~isscalar(C) || ~all(isfield(C,{'DOF','U'}))
        error('Model_Initialize:InvalidConstraint','Constraint %d must contain DOF and U.',i);
    end
    if ~Is_Finite_Scalar(C.DOF) || C.DOF~=fix(C.DOF) || C.DOF<1 || C.DOF>Model.NDOF
        error('Model_Initialize:InvalidConstraintDOF',...
              'DOF of constraint %d must be an integer from 1 to %d.',i,Model.NDOF);
    end
    if ~Is_Finite_Scalar(C.U) || C.U~=0
        error('Model_Initialize:InvalidConstraintDisplacement',...
              'Initial displacement of constraint %d must be zero. Apply nonzero displacements in loading steps.',i);
    end
    DOFs(i)=C.DOF;
end
if length(unique(DOFs))~=length(DOFs)
    error('Model_Initialize:DuplicateConstraintDOF','Constraint DOFs must be unique.');
end
end

function DOFs=Check_Node(Node,NDOF,i)
if ~all(isfield(Node,{'x','y','z'})) || ...
   ~Is_Finite_Scalar(Node.x) || ~Is_Finite_Scalar(Node.y) || ~Is_Finite_Scalar(Node.z)
    error('Model_Initialize:InvalidCoordinates',...
          'Coordinates of node %d must be real finite numeric scalars.',i);
end

if ~all(isfield(Node,{'DOFx','DOFy','DOFz'})) || ...
   ~Is_Finite_Scalar(Node.DOFx) || ~Is_Finite_Scalar(Node.DOFy) || ~Is_Finite_Scalar(Node.DOFz)
    error('Model_Initialize:InvalidDOF','DOFs of node %d must be real finite numeric scalars.',i);
end
DOFs=[double(Node.DOFx); double(Node.DOFy); double(Node.DOFz)];
if any(DOFs~=fix(DOFs)) || any(DOFs<1) || any(DOFs>NDOF)
    error('Model_Initialize:InvalidDOF',...
          'DOFs of node %d must be integers from 1 to %d.',i,NDOF);
end
end

function Check_Element(Element,Definition,NNode,i)
if ~isfield(Element,'Nodes')
    error('Model_Initialize:InvalidConnectivity','Connectivity of element %d is missing.',i);
end
Nodes=Element.Nodes;
if ~isnumeric(Nodes) || ~isreal(Nodes) || ~isvector(Nodes) || ...
   length(Nodes)~=Definition.N_Nodes || any(~isfinite(Nodes(:))) || ...
   any(Nodes(:)~=fix(Nodes(:))) || any(Nodes(:)<1) || any(Nodes(:)>NNode) || ...
   length(unique(Nodes))~=Definition.N_Nodes
    error('Model_Initialize:InvalidConnectivity',...
          'Element %d (%s) requires %d distinct integer node indices from 1 to %d.',...
          i,Element.Type,Definition.N_Nodes,NNode);
end

switch Definition.Category
case 'Bar'
    if ~isfield(Element,'A') || ~Is_Finite_Scalar(Element.A) || Element.A<=0
        error('Model_Initialize:InvalidArea','Area of element %d must be positive and finite.',i);
    end
case 'Spring'
    if ~isfield(Element,'Direction')
        error('Model_Initialize:InvalidDirection','Direction of spring element %d is missing.',i);
    end
    Direction=Element.Direction;
    if ~isnumeric(Direction) || ~isreal(Direction) || ~isvector(Direction) || ...
       length(Direction)~=3 || any(~isfinite(Direction(:)))
        error('Model_Initialize:InvalidDirection',...
              'Direction of spring element %d must be a real finite three-component vector.',i);
    end

    % Allow roundoff without changing the supplied vector.
    Tol=1e-10;
    if isa(Direction,'single')
        Tol=10*double(eps('single'));
    end
    if abs(norm(double(Direction(:)))-1)>Tol
        error('Model_Initialize:InvalidDirection','Direction of spring element %d must have unit length.',i);
    end
end
end

function Valid=Is_Finite_Scalar(Value)
Valid=isnumeric(Value) && isscalar(Value) && isreal(Value) && isfinite(Value);
end
