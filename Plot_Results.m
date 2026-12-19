function Plot_Results(Model,Mag_Factor,Result_type,Materials)

% Mag_Factor: 0 = undeformed, 1 = actual deformation, >1 = magnified.
% Materials: vector of material indices to be plotted.
% Supported elements: wdg6, tetra4, brick8, brick8 TL and truss2.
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

figure;

X=X+Ux*Mag_Factor;
Y=Y+Uy*Mag_Factor;
Z=Z+Uz*Mag_Factor;

NElement=length(Model.Element);
Supported_Element_Types={'wdg6','tetra4','brick8','brick8 TL','truss2'};
Selected_Elements=false(NElement,1);
NPrisms=0;
NTetrahedrons=0;
NBricks=0;
NLines=0;

for i=1:1:NElement
    Selected_Elements(i)=ismember(Model.Element{i}.Type,Supported_Element_Types) ...
        && ismember(Model.Element{i}.Material,Materials);
    if Selected_Elements(i)
        switch Model.Element{i}.Type
        case 'wdg6'
            NPrisms=NPrisms+1;
        case 'tetra4'
            NTetrahedrons=NTetrahedrons+1;
        case {'brick8','brick8 TL'}
            NBricks=NBricks+1;
        case 'truss2'
            NLines=NLines+1;
        end
    end
end
Selected_Elements=find(Selected_Elements);
Result=zeros(length(Selected_Elements),1);

Prisms=zeros(NPrisms,6);
Tetrahedrons=zeros(NTetrahedrons,4);
Bricks=zeros(NBricks,8);
Lines=zeros(NLines,2);
I_prisms=zeros(NPrisms,1);
I_Tetrahedrons=zeros(NTetrahedrons,1);
I_Bricks=zeros(NBricks,1);
I_Lines=zeros(NLines,1);

j_Prisms=0;
j_Tetrahedrons=0;
j_Bricks=0;
j_Lines=0;

for c=1:1:length(Selected_Elements)
    i=Selected_Elements(c);
    Element_Type=Model.Element{i}.Type;
    Material_Type=Model.Material{Model.Element{i}.Material}.Type;
    e=zeros(6,1); s=zeros(6,1); k=0; k_D=0; d=0; k_Dt=0; k_Dc=0; d_t=0; d_c=0;

    No_Int_Points=Model.Element{i}.No_Int_Points;
    for j=1:1:No_Int_Points
        IP=Model.Element{i}.Integration_Points{j};

        if strcmp(Element_Type,'truss2')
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

    switch Element_Type
    case 'wdg6'
        j_Prisms=j_Prisms+1;
        Prisms(j_Prisms,:)=Model.Element{i}.Nodes;
        I_prisms(j_Prisms)=c;
    case 'tetra4'
        j_Tetrahedrons=j_Tetrahedrons+1;
        Tetrahedrons(j_Tetrahedrons,:)=Model.Element{i}.Nodes;
        I_Tetrahedrons(j_Tetrahedrons)=c;
    case {'brick8','brick8 TL'}
        j_Bricks=j_Bricks+1;
        Bricks(j_Bricks,:)=Model.Element{i}.Nodes;
        I_Bricks(j_Bricks)=c;
    case 'truss2'
        j_Lines=j_Lines+1;
        Lines(j_Lines,:)=Model.Element{i}.Nodes;
        I_Lines(j_Lines)=c;
    end
end
%--------------------------------------------------------------------------
if j_Prisms>0
    Triangles=[Prisms(:,1) Prisms(:,2) Prisms(:,3); ...
               Prisms(:,4) Prisms(:,5) Prisms(:,6)];
    Rectangles=[Prisms(:,1) Prisms(:,2) Prisms(:,5) Prisms(:,4); ...
                Prisms(:,2) Prisms(:,3) Prisms(:,6) Prisms(:,5); ...
                Prisms(:,1) Prisms(:,3) Prisms(:,6) Prisms(:,4)];
    if Result_type==0
        patch('Faces',Triangles,'Vertices',[X Y Z],'FaceColor','green','EdgeAlpha',0.05);
        patch('Faces',Rectangles,'Vertices',[X Y Z],'FaceColor','green','EdgeAlpha',0.05);
    else
        ResultT=[Result(I_prisms) ; Result(I_prisms)];
        ResultR=[Result(I_prisms) ; Result(I_prisms) ; Result(I_prisms)];
        patch('Faces',Triangles,'Vertices',[X Y Z],'FaceVertexCData',ResultT,'FaceColor','flat','EdgeAlpha',0.05);
        patch('Faces',Rectangles,'Vertices',[X Y Z],'FaceVertexCData',ResultR,'FaceColor','flat','EdgeAlpha',0.05);
        colorbar
    end
end
%--------------------------------------------------------------------------
if j_Tetrahedrons>0
    Triangles=[Tetrahedrons(:,1) Tetrahedrons(:,2) Tetrahedrons(:,3); ...
               Tetrahedrons(:,1) Tetrahedrons(:,2) Tetrahedrons(:,4); ...
               Tetrahedrons(:,2) Tetrahedrons(:,3) Tetrahedrons(:,4); ...
               Tetrahedrons(:,3) Tetrahedrons(:,1) Tetrahedrons(:,4)];
    if Result_type==0
        patch('Faces',Triangles,'Vertices',[X Y Z],'FaceColor','green','EdgeAlpha',0.05);
    else
        ResultT=[Result(I_Tetrahedrons) ; Result(I_Tetrahedrons) ; Result(I_Tetrahedrons) ; Result(I_Tetrahedrons)];
        patch('Faces',Triangles,'Vertices',[X Y Z],'FaceVertexCData',ResultT,'FaceColor','flat','EdgeAlpha',0.05);
        colorbar
    end
end
%--------------------------------------------------------------------------
if j_Bricks>0
    Rectangles=[Bricks(:,1) Bricks(:,2) Bricks(:,3) Bricks(:,4); ...
                Bricks(:,5) Bricks(:,6) Bricks(:,7) Bricks(:,8); ...
                Bricks(:,1) Bricks(:,2) Bricks(:,6) Bricks(:,5); ...
                Bricks(:,2) Bricks(:,3) Bricks(:,7) Bricks(:,6); ...
                Bricks(:,3) Bricks(:,4) Bricks(:,8) Bricks(:,7); ...
                Bricks(:,4) Bricks(:,1) Bricks(:,5) Bricks(:,8)];
    if Result_type==0
        patch('Faces',Rectangles,'Vertices',[X Y Z],'FaceColor','green','EdgeAlpha',0.05);
    else
        ResultR=[Result(I_Bricks) ; Result(I_Bricks) ; Result(I_Bricks) ; Result(I_Bricks) ; Result(I_Bricks) ; Result(I_Bricks)];
        patch('Faces',Rectangles,'Vertices',[X Y Z],'FaceVertexCData',ResultR,'FaceColor','flat','EdgeAlpha',0.05);
        colorbar
    end
end
%--------------------------------------------------------------------------
if j_Lines>0
    if Result_type==0
        for j = 1:j_Lines
            line(X(Lines(j,:)),Y(Lines(j,:)),Z(Lines(j,:)),'color','red','LineWidth',1);
        end
    else
        ResultL= Result(I_Lines);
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
end
%--------------------------------------------------------------------------
daspect([1 1 1]);
view(52.5,30);

end
