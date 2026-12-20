function Material_hat=Material_Preprocess(Material,l_eq)

% Element-level preprocessing of material properties.
% l_eq: characteristic element length.
% Output tables: [history coordinate, property, segment slope].
% Right-hand slopes at knots; zero final slope (constant extrapolation).

Definition=Material_Definition(Material.Type);
Preprocess=Definition.Preprocess;
Material_hat=Preprocess(Material,l_eq);

end
