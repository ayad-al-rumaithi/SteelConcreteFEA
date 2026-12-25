function F_ex=Get_F_ex(Force,NDOF)

validateattributes(NDOF,{'numeric'},{'scalar','real','finite','integer','nonnegative'},...
    'Get_F_ex','NDOF');
F_ex=zeros(NDOF,1);

if isempty(Force) && (iscell(Force) || (isnumeric(Force) && isreal(Force))) && ...
   (isvector(Force) || isequal(size(Force),[0 0]))
    return
end
if ~iscell(Force) || ~isvector(Force)
    error('Get_F_ex:InvalidForces','Force must be a cell vector or empty.');
end

Seen=false(NDOF,1);
for i=1:1:length(Force)
    F=Force{i};
    if ~isstruct(F) || ~isscalar(F) || ~all(isfield(F,{'DOF','Magnitude'}))
        error('Get_F_ex:InvalidForce','Force %d must contain DOF and Magnitude.',i);
    end
    DOF=F.DOF;
    Magnitude=F.Magnitude;
    if ~isnumeric(DOF) || ~isscalar(DOF) || ~isreal(DOF) || ~isfinite(DOF) || ...
       DOF~=fix(DOF) || DOF<1 || DOF>NDOF
        error('Get_F_ex:InvalidDOF','DOF of force %d must be an integer from 1 to %d.',i,NDOF);
    end
    if ~isnumeric(Magnitude) || ~isscalar(Magnitude) || ~isreal(Magnitude) || ~isfinite(Magnitude)
        error('Get_F_ex:InvalidMagnitude','Magnitude of force %d must be a real finite numeric scalar.',i);
    end
    if Seen(DOF)
        error('Get_F_ex:DuplicateDOF','Force DOF %d is specified more than once.',DOF);
    end
    Seen(DOF)=true;
    F_ex(DOF)=Magnitude;
end

end