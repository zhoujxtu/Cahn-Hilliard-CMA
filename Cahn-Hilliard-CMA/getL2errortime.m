function err = getL2errortime(node,elem,uexact,uh,tn,quadOrder)
%% GETL2ERROR L2 norm of the approximation error.
%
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

Nu = length(uh);    N = size(node,1);   NT = size(elem,1); 
err = zeros(NT,1);
%% Default quadrature orders for different elements
if Nu > N+NT
    elem2dof = dofP2(elem);
end
if ~exist('quadOrder','var')
    switch Nu
        case NT     % piecewise constant function
            quadOrder = 2;
        case N      % piecewise linear function
            quadOrder = 3; 
        case N+NT   % piecewise linear function + constant function
            quadOrder = 3;        
        case max(elem2dof(:)) % piecewise quadratic function
            quadOrder = 4;
    end
end
%% compute L2 error element-wise using quadrature rule with order quadOrder
[lambda,weight] = quadpts(quadOrder);
nQuad = size(lambda,1);
for p = 1:nQuad
    % evaluate uh at quadrature point
    switch Nu
        case NT   % P0 piecewise constant function
            uhp = uh;
        case N    % P1 piecewise linear function
            phi = lambda; % linear bases
            uhp = uh(elem(:,1)).*phi(p,1) + ...
                  uh(elem(:,2)).*phi(p,2) + ...
                  uh(elem(:,3)).*phi(p,3);
        case N+NT % P1+P0
            phi = lambda; % linear bases
            uhp = uh(elem(:,1)).*phi(p,1) + ...
                  uh(elem(:,2)).*phi(p,2) + ...
                  uh(elem(:,3)).*phi(p,3);
            uhp = uhp + uh(N+1:end);        
        case max(elem2dof(:)) % P2 piecewise quadratic function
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
    end
    % quadrature points in the x-y coordinate
    pxy = lambda(p,1)*node(elem(:,1),:) ...
        + lambda(p,2)*node(elem(:,2),:) ...
        + lambda(p,3)*node(elem(:,3),:);
    err = err + weight(p)*(uexact(pxy,tn) - uhp).^2;
end
%% Modification
% area of triangles
ve2 = node(elem(:,1),:)-node(elem(:,3),:);
ve3 = node(elem(:,2),:)-node(elem(:,1),:);
area = 0.5*abs(-ve3(:,1).*ve2(:,2)+ve3(:,2).*ve2(:,1));
err = area.*err;
err(isnan(err)) = 0; % singular values, i.e. uexact(p) = infty, are excluded
err = sqrt(sum(err));