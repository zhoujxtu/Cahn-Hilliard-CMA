function [energy, ernergybulk,energyinte] = energy_cahn_hilliardp2(node,elem,uh,quadOrder,pde)
%% GETL2ERROR L2 norm of the approximation error.
global efsilonsquare 
%  err = getL2error(node,elem,@uexact,uh) computes the L2 norm of the error
%  between the exact solution uexact and a finite element approximation uh
%  on a mesh described by node and elem.
%
%  The input parameter uexact is a function handle and uh is a column array
%  which could be:
%    - P0 element i.e. discontinuous and piecewise constant
%    - P1 element i.e. continuous and piecewise linear
%    - P2 element i.e. continuous and piecewise quadratic
%    - P1+P0 element which could happen in the fluid application
%
%  err = getL2error(node,elem,@uexact,uh,quadOrder) computes error
%  using the quadrature rule with order quadOrder (up to 5). The default
%  order is 3.
%   
%  Example: compute L2 error of piecewise linear interpolation
%
%     [node,elem] = squaremesh([0,1,0,1],0.25);
%     for k = 1:4
%         exactu = inline('sin(pi*pxy(:,1)).*sin(pi*pxy(:,2))','pxy');
%         uI = exactu(node);
%         N(k) = size(node,1);
%         err(k) = getL2error(node,elem,exactu,uI);
%         [node,elem] = uniformrefine(node,elem);
%     end
%     showrate(N,err);
%
% See also getH1error, getL2error3, getH1error3, quadpts.
%  
% Copyright (C) Long Chen. See COPYRIGHT.txt for details.
[elem2dof,edge] = dofP2(elem);
N = size(node,1);  NT = size(elem,1);  Ndof = N+size(edge,1);

%% Compute geometric quantities and gradient of local basis
[Dlambda,area] = gradbasis(node,elem);

%% compute H1 error element-wise using quadrature rule with order quadOrder
[lambda,weight] = quadpts(quadOrder);
nQuad = size(lambda,1);
energy1 = zeros(NT,1);
for p = 1:nQuad
        Dphip1 = (4*lambda(p,1)-1).*Dlambda(:,:,1);
        Dphip2 = (4*lambda(p,2)-1).*Dlambda(:,:,2);
        Dphip3 = (4*lambda(p,3)-1).*Dlambda(:,:,3);
        Dphip4 = 4*(lambda(p,2)*Dlambda(:,:,3)+lambda(p,3)*Dlambda(:,:,2));
        Dphip5 = 4*(lambda(p,3)*Dlambda(:,:,1)+lambda(p,1)*Dlambda(:,:,3));
        Dphip6 = 4*(lambda(p,1)*Dlambda(:,:,2)+lambda(p,2)*Dlambda(:,:,1));
        Duh = repmat(uh(elem2dof(:,1)),1,2).*Dphip1 + ...
              repmat(uh(elem2dof(:,2)),1,2).*Dphip2 + ...
              repmat(uh(elem2dof(:,3)),1,2).*Dphip3 + ...
              repmat(uh(elem2dof(:,4)),1,2).*Dphip4 + ...
              repmat(uh(elem2dof(:,5)),1,2).*Dphip5 + ...
              repmat(uh(elem2dof(:,6)),1,2).*Dphip6;
  
        energy1 = energy1 + weight(p)*sum(Duh.^2,2);        
end
energy1 = area.*energy1;
energy1(isnan(energy1)) = 0; % singular values are excluded
energy1 = 0.5*efsilonsquare*sum(energy1);
%% Default quadrature orders for different elements
energy2 = zeros(NT,1);%% compute L2 error element-wise using quadrature rule with order quadOrder
for p = 1:nQuad
            phip1 = lambda(p,1).*(2*lambda(p,1)-1);
            phip2 = lambda(p,2).*(2*lambda(p,2)-1);
            phip3 = lambda(p,3).*(2*lambda(p,3)-1);
            phip4 = 4*lambda(p,2).*lambda(p,3);
            phip5 = 4*lambda(p,3).*lambda(p,1);
            phip6 = 4*lambda(p,1).*lambda(p,2);
            uhp = uh(elem2dof(:,1)).*phip1 + ...
                  uh(elem2dof(:,2)).*phip2 + ...
                  uh(elem2dof(:,3)).*phip3 + ...        
                  uh(elem2dof(:,4)).*phip4 + ...
                  uh(elem2dof(:,5)).*phip5 + ...
                  uh(elem2dof(:,6)).*phip6;
    % quadrature points in the x-y coordinate
%     pxy = lambda(p,1)*node(elem(:,1),:) ...
%         + lambda(p,2)*node(elem(:,2),:) ...
%         + lambda(p,3)*node(elem(:,3),:);
    energy2 = energy2 + weight(p).*pde.F(uhp);
end
energy2 = area.*energy2;
energy2(isnan(energy2)) = 0; % singular values, i.e. F(p) = infty, are excluded
energy2 = sum(energy2);
energy  = energy1+energy2;
energyinte  = energy1;
ernergybulk = energy2;