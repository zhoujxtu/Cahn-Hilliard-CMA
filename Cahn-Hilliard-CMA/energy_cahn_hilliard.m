function [energy, ernergybulk,energyinte] = energy_cahn_hilliard(node,elem,uh,quadOrder,pde)
%% energy_cahn_hilliard compute the energy of the Cahn-Hilliard equation.
% E(u) = int(0.5*\epsilon^2 |grad u|^2 + W(u)). come from the paper
% A nonconforming finite element method for the Cahn-Hilliard equation
% write by shuo zhang and ming wang.
global efsilonsquare
%% compute gradient of finite element function uh
NT = size(elem,1);
[Duh,area] = gradu(node,elem,uh);
%% compute H1 energy1or element-wise using quadrature rule with order quadOrder
[lambda,weight] = quadpts(quadOrder);
nQuad = size(lambda,1);
energy1 = zeros(NT,1);
for p = 1:nQuad
        energy1 = energy1 + weight(p)*sum(Duh.^2,2);        
end
% if exist('K','var') && ~isempty(K) && isnumeric(K) && size(K,1) == NT
%     energy1 = K.*energy1;    % K is piecewise constant
% end
energy1 = area.*energy1;
energy1(isnan(energy1)) = 0; % singular values are excluded
energy1 = 0.5*efsilonsquare*sum(energy1);
%%
energy2 = zeros(NT,1);
for p = 1:nQuad
    % evaluate uh at quadrature point
            phi = lambda; % linear bases
            uhp = uh(elem(:,1)).*phi(p,1) + ...
                  uh(elem(:,2)).*phi(p,2) + ...
                  uh(elem(:,3)).*phi(p,3);   
    % quadrature points in the x-y coordinate
%      pxy = lambda(p,1)*node(elem(:,1),:) ...
%          + lambda(p,2)*node(elem(:,2),:) ...
%          + lambda(p,3)*node(elem(:,3),:);
    energy2 = energy2 + weight(p).*pde.F(uhp);
end
%% Modification
% area of triangles
% ve2 = node(elem(:,1),:)-node(elem(:,3),:);
% ve3 = node(elem(:,2),:)-node(elem(:,1),:);
% area0 = 0.5*abs(-ve3(:,1).*ve2(:,2)+ve3(:,2).*ve2(:,1));
energy2 = area.*energy2;
energy2(isnan(energy2)) = 0; % singular values, i.e. F(p) = infty, are excluded
energy2 = sum(energy2);
energy  = energy1 + energy2 ;
energyinte  = energy1;
ernergybulk = energy2;