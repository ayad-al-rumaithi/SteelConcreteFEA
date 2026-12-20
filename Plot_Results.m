function Plot_Results(Model,Mag_Factor,Result_type,Materials)

% Mag_Factor: 0 = undeformed, 1 = actual deformation, >1 = magnified.
% Materials: nonempty vector of valid material indices to be plotted.
% Plotting topology and supported elements are defined in Element_Definition.
% Springs are excluded from rendering and color-scale calculations.
%
% Result_type:
%   0     - Geometry only
%   1-6   - Strain components e(1:6)
%   7-12  - Stress components s(1:6)
%  13     - Plastic internal variable k
%  14     - Ductile damage history k_D
%  15     - Ductile damage variable d
%  16     - Concrete tensile damage history k_Dt
%  17     - Concrete compressive damage history k_Dc
%  18     - Concrete tensile damage variable d_t
%  19     - Concrete compressive damage variable d_c
%
% Solid components: global xx, yy, zz, xy, yz, zx (engineering shear strains).
% Total Lagrangian bricks use Green-Lagrange strain
% and second Piola-Kirchhoff stress in the reference global basis.
% Truss components: local axial strain (1) and stress (7); other components
% are zero. Select materials to avoid mixing local and global components.

validateattributes(Mag_Factor,{'numeric'},{'scalar','real','finite'},'Plot_Results','Mag_Factor');
validateattributes(Result_type,{'numeric'},{'scalar','real','finite','integer','>=',0,'<=',19},...
    'Plot_Results','Result_type');
validateattributes(Materials,{'numeric'},{'vector','nonempty','real','finite','integer','positive','<=',length(Model.Material)},...
    'Plot_Results','Materials');
for i=1:1:length(Materials)
    if isempty(Model.Material{Materials(i)})
        error('Plot_Results:UndefinedMaterial','Material %d is undefined.',Materials(i));
    end
end

NNode=length(Model.Node);
X=zeros(NNode,1);
Y=zeros(NNode,1);
Z=zeros(NNode,1);
Ux=zeros(NNode,1);
Uy=zeros(NNode,1);
Uz=zeros(NNode,1);

for i=1:1:NNode
    X(i)=Model.Node{i}.x;
    Y(i)=Model.Node{i}.y;
    Z(i)=Model.Node{i}.z;

    Ux(i)=Model.Node{i}.Ux;
    Uy(i)=Model.Node{i}.Uy;
    Uz(i)=Model.Node{i}.Uz;
end

X=X+Ux*Mag_Factor;
Y=Y+Uy*Mag_Factor;
Z=Z+Uz*Mag_Factor;

NElement=length(Model.Element);
Plot_Group=zeros(NElement,1);
Plot_Definitions=cell(1,0);

for i=1:1:NElement
    if ismember(Model.Element{i}.Material,Materials)
        Definition=Element_Definition(Model.Element{i}.Type);
        g=Definition.Plot_Group;
        if g>0
            Plot_Group(i)=g;
            if g>length(Plot_Definitions) || isempty(Plot_Definitions{g})
                Plot_Definitions{g}=Definition;
            else
                Previous=Plot_Definitions{g};
                if Previous.N_Nodes~=Definition.N_Nodes || Previous.N_Components~=Definition.N_Components ||...
                   ~strcmp(Previous.Plot_Style,Definition.Plot_Style) || ~isequal(Previous.Plot_Faces,Definition.Plot_Faces)
                    error('Plot_Results:IncompatiblePlotGroup','Incompatible definitions for plot group %d.',g);
                end
            end
        end
    end
end
Selected_Elements=find(Plot_Group>0);
Plot_Group=Plot_Group(Selected_Elements);
Result=zeros(length(Selected_Elements),1);

figure;

for c=1:1:length(Selected_Elements)
    i=Selected_Elements(c);
    Definition=Plot_Definitions{Plot_Group(c)};
    Material_Type=Model.Material{Model.Element{i}.Material}.Type;
    e=zeros(6,1); s=zeros(6,1); k=0; k_D=0; d=0; k_Dt=0; k_Dc=0; d_t=0; d_c=0;

    No_Int_Points=Model.Element{i}.No_Int_Points;
    for j=1:1:No_Int_Points
        IP=Model.Element{i}.Integration_Points{j};

        if Definition.N_Components==1
            e(1)=e(1)+IP.e/No_Int_Points;
            s(1)=s(1)+IP.s/No_Int_Points;
        else
            e=e+IP.e/No_Int_Points;
            s=s+IP.s/No_Int_Points;
        end

        switch Material_Type
        case {'Elastic Plastic Model','Elastic Plastic Model 1D','Mohr Coulomb Model'}
            k=k+IP.k/No_Int_Points;
        case 'Damage Plasticity Model'
            k=k+IP.k/No_Int_Points;
            k_Dt=k_Dt+IP.k_Dt/No_Int_Points;
            k_Dc=k_Dc+IP.k_Dc/No_Int_Points;
            d_t=d_t+IP.d_t/No_Int_Points;
            d_c=d_c+IP.d_c/No_Int_Points;
        case 'Elastic Plastic Ductile Damage Model'
            k=k+IP.k/No_Int_Points;
            k_D=k_D+IP.k_D/No_Int_Points;
            d=d+IP.d/No_Int_Points;
        end
    end

    switch Result_type
    case {1,2,3,4,5,6}
        Result(c)=e(Result_type);
    case {7,8,9,10,11,12}
        Result(c)=s(Result_type-6);
    case 13
        Result(c)=k;
    case 14
        Result(c)=k_D;
    case 15
        Result(c)=d;
    case 16
        Result(c)=k_Dt;
    case 17
        Result(c)=k_Dc;
    case 18
        Result(c)=d_t;
    case 19
        Result(c)=d_c;
    end

end
%--------------------------------------------------------------------------
% Build faces in blocks, retaining element and face order within each group.
Groups=unique(Plot_Group);
for i=1:1:length(Groups)
    g=Groups(i);
    Definition=Plot_Definitions{g};
    I=find(Plot_Group==g);
    NGroup=length(I);
    Connectivity=zeros(NGroup,Definition.N_Nodes);
    for j=1:1:NGroup
        Connectivity(j,:)=Model.Element{Selected_Elements(I(j))}.Nodes;
    end

    switch Definition.Plot_Style
    case 'Faces'
        for k=1:1:length(Definition.Plot_Faces)
            Local_Faces=Definition.Plot_Faces{k};
            NFace=size(Local_Faces,1);
            Faces=zeros(NGroup*NFace,size(Local_Faces,2));
            for j=1:1:NFace
                Faces((j-1)*NGroup+1:j*NGroup,:)=Connectivity(:,Local_Faces(j,:));
            end
            if Result_type==0
                patch('Faces',Faces,'Vertices',[X Y Z],'FaceColor','green','EdgeAlpha',0.05);
            else
                ResultF=repmat(Result(I),NFace,1);
                patch('Faces',Faces,'Vertices',[X Y Z],'FaceVertexCData',ResultF,'FaceColor','flat','EdgeAlpha',0.05);
            end
        end
        if Result_type~=0
            colorbar
        end
    case 'Lines'
        Lines=Connectivity(:,Definition.Plot_Faces{1});
        j_Lines=size(Lines,1);
        if Result_type==0
            for j = 1:j_Lines
                line(X(Lines(j,:)),Y(Lines(j,:)),Z(Lines(j,:)),'color','red','LineWidth',1);
            end
        else
            ResultL= Result(I);
            cmap = colormap;
            if max(Result)==min(Result)
                Color_Index=round((size(cmap,1)+1)/2)*ones(size(ResultL));
            else
                Color_Index=round(1+(size(cmap,1)-1)* ...
                    (ResultL-min(Result))/(max(Result)-min(Result)));
            end
            for j = 1:j_Lines
                line(X(Lines(j,:)),Y(Lines(j,:)),Z(Lines(j,:)),'color',cmap(Color_Index(j),:),'LineWidth',1);
            end
            colorbar
            if max(Result)==min(Result)
                caxis([Result(1)-1,Result(1)+1]);
            else
                caxis([min(Result),max(Result)]);
            end
        end
    otherwise
        error('Plot_Results:UnsupportedPlotStyle','Unsupported plot style: %s.',Definition.Plot_Style);
    end
end
%--------------------------------------------------------------------------
daspect([1 1 1]);
view(52.5,30);

end
