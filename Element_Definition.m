function Definition=Element_Definition(Element_Type)

% Element category, connectivity, material dimension, integration and plotting.
% Integration_Rule(N_Int,Element_Type) returns [r,s,t,w].
% Kinematics follows the calling convention of the element category.
% Plot_Group determines drawing order; elements sharing a group must have
% identical plotting topology. Zero excludes an element from plotting.
% Plot_Faces contains local node indices, grouped by face size.

F_eq=[];
switch Element_Type
case 'wdg6'
    Category='Solid';
    N_Nodes=6;
    F_eq=2;
    Kinematics=@wdg6;
    Integration_Rule=@Wdg6_Rule;
    Plot_Group=1;
    Plot_Style='Faces';
    Plot_Faces={[1 2 3;4 5 6],[1 2 5 4;2 3 6 5;1 3 6 4]};
case 'tetra4'
    Category='Solid';
    N_Nodes=4;
    F_eq=6;
    Kinematics=@tetra4;
    Integration_Rule=@Tetra4_Rule;
    Plot_Group=2;
    Plot_Style='Faces';
    Plot_Faces={[1 2 3;1 2 4;2 3 4;3 1 4]};
case {'brick8','brick8 TL'}
    if strcmp(Element_Type,'brick8 TL')
        Category='Solid TL';
        Kinematics=@brick8_TL;
    else
        Category='Solid';
        Kinematics=@brick8;
    end
    N_Nodes=8;
    F_eq=1;
    Integration_Rule=@Brick8_Rule;
    Plot_Group=3;
    Plot_Style='Faces';
    Plot_Faces={[1 2 3 4;5 6 7 8;1 2 6 5;2 3 7 6;3 4 8 7;4 1 5 8]};
case 'truss2'
    Category='Bar';
    N_Nodes=2;
    Kinematics=@truss2;
    Integration_Rule=@Truss2_Rule;
    Plot_Group=4;
    Plot_Style='Lines';
    Plot_Faces={[1 2]};
case 'spring2'
    Category='Spring';
    N_Nodes=2;
    Kinematics=@spring2;
    Integration_Rule=@Spring2_Rule;
    Plot_Group=0;
    Plot_Style='None';
    Plot_Faces={};
otherwise
    error('Element_Definition:UnsupportedElement','Unsupported element type: %s.',Element_Type);
end

switch Category
case {'Solid','Solid TL'}
    N_Components=6;
case {'Bar','Spring'}
    N_Components=1;
otherwise
    error('Element_Definition:UnsupportedCategory','Unsupported element category: %s.',Category);
end

Definition.Category=Category;
Definition.N_Nodes=N_Nodes;
Definition.N_Components=N_Components;
Definition.F_eq=F_eq;
Definition.Kinematics=Kinematics;
Definition.Integration_Rule=Integration_Rule;
Definition.Plot_Group=Plot_Group;
Definition.Plot_Style=Plot_Style;
Definition.Plot_Faces=Plot_Faces;

end

function [r,s,t,w]=Wdg6_Rule(N_Int,Element_Type)
Check_Count(N_Int);
switch N_Int
case 6
    r=[0.166666667;  0.666666667;  0.166666667;  0.166666667; 0.666666667; 0.166666667];
    s=[0.166666667;  0.166666667;  0.666666667;  0.166666667; 0.166666667; 0.666666667];
    t=[-0.577350269; -0.577350269; -0.577350269; 0.577350269; 0.577350269; 0.577350269];
    w=[0.166666667;  0.166666667;  0.166666667;  0.166666667; 0.166666667; 0.166666667];
otherwise
    Unsupported_Count(N_Int,Element_Type);
end
end

function [r,s,t,w]=Tetra4_Rule(N_Int,Element_Type)
Check_Count(N_Int);
switch N_Int
case 1
    r=[1/4];
    s=[1/4];
    t=[1/4];
    w=[1/6];
otherwise
    Unsupported_Count(N_Int,Element_Type);
end
end

function [r,s,t,w]=Brick8_Rule(N_Int,Element_Type)
Check_Count(N_Int);
switch N_Int
case 8
    r=1/sqrt(3)*[-1; 1; 1; -1; -1; 1; 1; -1];
    s=1/sqrt(3)*[-1; -1; 1; 1; -1; -1; 1; 1];
    t=1/sqrt(3)*[-1; -1; -1; -1; 1; 1; 1; 1];
    w=[1; 1; 1; 1; 1; 1; 1; 1];
otherwise
    Unsupported_Count(N_Int,Element_Type);
end
end

function [r,s,t,w]=Truss2_Rule(N_Int,Element_Type)
Check_Count(N_Int);
switch N_Int
case 1
    r=[0];
    s=[];
    t=[];
    w=[2];
otherwise
    Unsupported_Count(N_Int,Element_Type);
end
end

function [r,s,t,w]=Spring2_Rule(N_Int,Element_Type)
Check_Count(N_Int);
switch N_Int
case 1
    r=[0];
    s=[];
    t=[];
    w=[1];
otherwise
    Unsupported_Count(N_Int,Element_Type);
end
end

function Check_Count(N_Int)
if ~isnumeric(N_Int) || ~isscalar(N_Int) || ~isreal(N_Int)
    error('Element_Definition:InvalidIntegrationPoints','No_Int_Points must be a real numeric scalar.');
end
end

function Unsupported_Count(N_Int,Element_Type)
error('Element_Definition:UnsupportedIntegrationPoints',...
      'Unsupported number of integration points (%g) for %s.',N_Int,Element_Type);
end
