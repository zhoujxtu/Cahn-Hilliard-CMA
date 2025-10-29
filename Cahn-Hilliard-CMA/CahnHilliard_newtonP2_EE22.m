function [fullu,w,u] = CahnHilliard_newtonP2_EE22(node,elem,pde,u0,w0,tao,times)


tic;

%% Construct Data Structure
[elem2dof,edge] = dofP2(elem);
N = size(node,1);  NT = size(elem,1);  Ndof = N+size(edge,1);

%% initial condition;
% u0 = zeros(Ndof,1);
% w0 = zeros(Ndof,1);
% 
% u0(1:N) = pde.initial_u(node);
% w0(1:N) = pde.initial_w(node);

% u0 = rand(Ndof,1);
% u0(N+1:Ndof) = (u0(edge(:,1))+u0(edge(:,2)))/2;
% w0(N+1:Ndof) = (w0(edge(:,1))+w0(edge(:,2)))/2;
nodemiddle(1:Ndof-N,:) = (node(edge(:,1),:)+node(edge(:,2),:))/2;
u0(N+1:Ndof) = pde.initial_u(nodemiddle); % initial vavlue u
w0(N+1:Ndof) = pde.initial_w(nodemiddle); % initial vavlue w
%fullu(:,1) = u0;


%% Compute geometric quantities and gradient of local basis
[Dlambda,area] = gradbasis(node,elem);

%% Assemble stiffness matrix
% Since Dphi_i*Dphi_j is quadratic, numerical quadrature rule is used here
% if ~isfield(option,'quadorder')
%     option.quadorder = 4;   % default order
% end

[lambda, weight] = quadpts(8);
nQuad = size(lambda,1);
ii = zeros(21*NT,1); jj = zeros(21*NT,1); 
index = 0;
for i = 1:6
    for j = i:6
        ii(index+1:index+NT) = double(elem2dof(:,i)); 
        jj(index+1:index+NT) = double(elem2dof(:,j));  
        index = index + NT;
    end
end
sA = zeros(21*NT,nQuad);sM = zeros(21*NT,nQuad);sM0 = zeros(21*NT,nQuad);

phip = zeros(nQuad,6);
for p = 1:nQuad
    % Dphi at quadrature points
    Dphip(:,:,1) = (4*lambda(p,1)-1).*Dlambda(:,:,1);            
    Dphip(:,:,2) = (4*lambda(p,2)-1).*Dlambda(:,:,2);            
    Dphip(:,:,3) = (4*lambda(p,3)-1).*Dlambda(:,:,3);            
    Dphip(:,:,4) = 4*(lambda(p,2)*Dlambda(:,:,3)+lambda(p,3)*Dlambda(:,:,2));
    Dphip(:,:,5) = 4*(lambda(p,3)*Dlambda(:,:,1)+lambda(p,1)*Dlambda(:,:,3));
    Dphip(:,:,6) = 4*(lambda(p,1)*Dlambda(:,:,2)+lambda(p,2)*Dlambda(:,:,1));    
   phip(p,1) = (2*lambda(p,1)-1).*lambda(p,1);           
   phip(p,2) = (2*lambda(p,2)-1).*lambda(p,2);            
   phip(p,3) = (2*lambda(p,3)-1).*lambda(p,3);             
   phip(p,4) = 4*lambda(p,3).*lambda(p,2); 
   phip(p,5) = 4*lambda(p,1).*lambda(p,3); 
   phip(p,6) = 4*lambda(p,1).*lambda(p,2);  
    index = 0;
    for i = 1:6
        for j = i:6
            Aij  =  weight(p)*dot(Dphip(:,:,i),Dphip(:,:,j),2);
            Mij  =  weight(p)*dot(phip(p,i),phip(p,j));
            M0ij =  weight(p)*phip(i)*phip(j)*pde.df2du2((phip(p,1)*u0(elem2dof(:,1))+phip(p,2)*u0(elem2dof(:,2))+phip(p,3)*u0(elem2dof(:,3)))...
                      + (phip(p,4)*u0(elem2dof(:,4))+phip(p,5)*u0(elem2dof(:,5))+phip(p,6)*u0(elem2dof(:,6))));
            Aij = Aij.*area;
            Mij = Mij.*area;
            M0ij = M0ij.*area;
            sA(index+1:index+NT,p)  = Aij;
            sM(index+1:index+NT,p)  = Mij;
            sM0(index+1:index+NT,p) = M0ij;
            index = index + NT;
        end
    end
end
sA  = sum(sA,2);
sM  = sum(sM,2);
sM0 = sum(sM0,2);


% assemble the matrix
diagIdx = (ii == jj);   upperIdx = ~diagIdx;
A   = sparse(ii(diagIdx),jj(diagIdx),sA(diagIdx),Ndof,Ndof);
M   = sparse(ii(diagIdx),jj(diagIdx),sM(diagIdx),Ndof,Ndof);
M0  = sparse(ii(diagIdx),jj(diagIdx),sM0(diagIdx),Ndof,Ndof);
AU  = sparse(ii(upperIdx),jj(upperIdx),sA(upperIdx),Ndof,Ndof);
MU  = sparse(ii(upperIdx),jj(upperIdx),sM(upperIdx),Ndof,Ndof);
M0U = sparse(ii(upperIdx),jj(upperIdx),sM0(upperIdx),Ndof,Ndof);
A = A + AU + AU';
M = M + MU + MU';
M0 = M0 + M0U + M0U';
clear Aij ii jj sA sM sM0
%M0 = M0/efsilon;
 %rf3 = sparse(Ndof,1);%u^3
  bt = zeros(NT,6);
   for p = 1:nQuad
		% quadrature points in the x-y coordinate
        for i = 1:6
        bt(:,i) = bt(:,i)+weight(p)*phip(p,i)*pde.dFdupart1((phip(p,1)*u0(elem2dof(:,1))+phip(p,2)*u0(elem2dof(:,2))+phip(p,3)*u0(elem2dof(:,3)))...
                      + (phip(p,4)*u0(elem2dof(:,4))+phip(p,5)*u0(elem2dof(:,5))+phip(p,6)*u0(elem2dof(:,6)))); 
        end
   end
    bt = bt.*repmat(area,1,6);
   rf3 = accumarray(elem2dof(:),bt(:),[Ndof 1]);
   
%rf3 = rf3/efsilon;
clear Aij Mij M0ij Dphi

bt = zeros(NT,6);
if isfield(pde,'f')
   for p = 1:nQuad
%		quadrature points in the x-y coordinate
     pxy = lambda(p,1)*node(elem(:,1),:) ...
			+ lambda(p,2)*node(elem(:,2),:) ...
			+ lambda(p,3)*node(elem(:,3),:);
		fp = pde.f(pxy,tao);
        for i = 1:6
        bt(:,i) = bt(:,i)+weight(p)*phip(p,i)*fp;
        end        
   end
    bt = bt.*repmat(area,1,6);
   rf2 = accumarray(elem2dof(:),bt(:),[Ndof 1]);
else
rf2 =zeros(Ndof,1);
end
clear Aij Mij M0ij Dphi

global efsilonsquare Ac
L = [tao*A M; M -efsilonsquare*A]; 
rf1   = M*u0+tao*rf2; 
rf    = [rf1;-M*u0];
U0   = [w0;u0];  % keep the two variables.
res = (L*U0-rf);
res = res -[sparse(Ndof,1);rf3];
Itmax = 10;      %the max of newton iteration;
v=u0;
u1=u0;
%L = [tao*A M; M  -efsilon*A]; 
 
%  rf1   = M*u0; 
%  rf    = [rf1;sparse(Ndof,1)];  
 
%      res = (L*U0-rf);
%      res = res -[sparse(Ndof,1);rf3];

 for k  = 1:times  
     tn = tao*k;
%*************************newton method begin******************************
    iter = 0; 
     errnewton = 1;
      if(k>1)
 
         L = [tao*A 1.5*M; M -efsilonsquare*A-(tao*Ac)*A];
         rf = [(2*(M*u0)-0.5*(M*v))+tao*rf2;-tao*Ac*(A*u0)+M*v-2*(M*u0)];   
         res = (L*U0-rf);
         res = res -[sparse(Ndof,1);rf3];
   
%          v=u0;
%          u0=u1;0
     end
%while(ii<Itmax)
 while(iter<Itmax&&errnewton>1.0e-8)
     iter = iter+1;
     Jacobi = L - [sparse(Ndof,Ndof) sparse(Ndof,Ndof);sparse(Ndof,Ndof) M0];
     delta = Jacobi\res;
     U0 = U0 - delta;
     %U0 = U0 - Jacobi\res;
    %[delta,~,~,solveriter] =minres(Jacobi,res,1.0e-7,size(Jacobi,1),[],@diagpre); 
    %U0 = U0 - delta;
    errnewton = norm(u1-U0(Ndof+1:2*Ndof));
    u1 = U0(Ndof+1:2*Ndof);
ii = zeros(21*NT,1); jj = zeros(21*NT,1);sM0 = zeros(21*NT,1);
index = 0;
for i = 1:6
    for j = i:6
        M0ij = 0;  
        for p = 1:nQuad
                 M0ij = M0ij + weight(p)*phip(p,i)*phip(p,j)*pde.df2du2((phip(p,1)*u1(elem2dof(:,1))+phip(p,2)*u1(elem2dof(:,2))+phip(p,3)*u1(elem2dof(:,3)))...
                      + (phip(p,4)*u1(elem2dof(:,4))+phip(p,5)*u1(elem2dof(:,5))+phip(p,6)*u1(elem2dof(:,6))));        
        end
        M0ij = M0ij.*area;
        ii(index+1:index+NT)  = double(elem2dof(:,i)); 
        jj(index+1:index+NT)  = double(elem2dof(:,j));   
        sM0(index+1:index+NT) = M0ij;  
        index = index + NT;
    end
end
clear Aij 
diagIdx = (ii == jj);   upperIdx = ~diagIdx;
 M0 = sparse(ii(diagIdx),jj(diagIdx),sM0(diagIdx),Ndof,Ndof);
M0U = sparse(ii(upperIdx),jj(upperIdx),sM0(upperIdx),Ndof,Ndof);
 M0 = M0 +  M0U + M0U';
%M0 = M0/efsilon;
 rf3 = zeros(Ndof,1);
  bt = zeros(NT,6);
   for p = 1:nQuad
		% quadrature points in the x-y coordinate
        for i = 1:6
         bt(:,i) = bt(:,i)+weight(p)*phip(p,i)*pde.dFdupart1((phip(p,1)*u1(elem2dof(:,1))+phip(p,2)*u1(elem2dof(:,2))+phip(p,3)*u1(elem2dof(:,3)))...
                          + (phip(p,4)*u1(elem2dof(:,4))+phip(p,5)*u1(elem2dof(:,5))+phip(p,6)*u1(elem2dof(:,6))));
        end
   end
      bt = bt.*repmat(area,1,6);
     rf3 = accumarray(elem2dof(:),bt(:),[Ndof 1]);
    % rf3 = rf3/efsilon;
       res = (L*U0-rf);
       res = res -[sparse(Ndof,1);rf3];
         k
       errnewton
end
           
           if(iter<Itmax&&errnewton>1.0e-8)
           error('The newton iteration is not convergece')
           end
      
%      res = (L*U0-rf);
%      res = res -[sparse(Ndof,1);rf3-M*u0];

if isfield(pde,'f')
      bt = zeros(NT,6);
   for p = 1:nQuad
%		quadrature points in the x-y coordinate
     pxy = lambda(p,1)*node(elem(:,1),:) ...
			+ lambda(p,2)*node(elem(:,2),:) ...
			+ lambda(p,3)*node(elem(:,3),:);
		fp = pde.f(pxy,tn+tao);
        for i = 1:6
        bt(:,i) = bt(:,i)+weight(p)*phip(p,i)*fp;
        end        
   end
    bt = bt.*repmat(area,1,6);
   rf2 = accumarray(elem2dof(:),bt(:),[Ndof 1]);
else
    rf2 = zeros(Ndof,1); 
end 
fullu(:,k) = u1;
  v=u0;
  u0=u1;  
%     rf(1:Ndof) = (2*(M*u0)-0.5*(M*v))+tao*rf2;    
%     res = (L*U0-rf);
%     res = res -[sparse(Ndof,1);rf3-tao*Ac*(A*u0)+M*v-2*(M*u0)];
%    

%   rf(1:Ndof) = M*u0;

%     
    
    

%    getL2errortime(node,elem,pde.exactu,u0,tn);
%    pause

% 
% %************************* newton method end********8*********************

%************************* direct method begin********8*********************

% % 
%        bt = zeros(NT,3);
%    for p = 1:nQuad
% 		quadrature points in the x-y coordinate
%      pxy = lambda(p,1)*node(elem(:,1),:) ...
% 			+ lambda(p,2)*node(elem(:,2),:) ...
% 			+ lambda(p,3)*node(elem(:,3),:);
% 		fp = pde.f(pxy,tn);
%         for i = 1:3
%         bt(:,i) = bt(:,i)+weight(p)*phi(p,i)*fp;
%         end        
%    end
%     bt = bt.*repmat(area,1,3);
%    rf2 = accumarray(elem(:),bt(:),[N 1]);
%    
%     rf(1:N) = M*u0+tao*rf2;
%        bt = zeros(NT,3);
%    for p = 1:nQuad
% 		quadrature points in the x-y coordinate
%         s = pde.dFdu((phi(p,1)*u0(elem(:,1))+phi(p,2)*u0(elem(:,2))+phi(p,3)*u0(elem(:,3))));
%         s = (phi(p,1)*U0(elem(:,1))+phi(p,2)*U0(elem(:,2))+phi(p,3)*U0(elem(:,3))).^3-...
%         (phi(p,1)*U0(elem(:,1))+phi(p,2)*U0(elem(:,2))+phi(p,3)*U0(elem(:,3)));
%        
%         for i = 1:3
%       bt(:,i) = bt(:,i)+weight(p)*phi(p,i).*s;
%         end
%    end
% 
%            bt = bt.*repmat(area,1,3);
%           rf3 = accumarray(elem(:),bt(:),[N 1]);
%   rf(N+1:2*N) = rf3;
%           
% compute the right term end. 
% 
% U0 = L\rf;
% 
% u0 = U0(N+1:2*N);
% u0
%************************* direct method end*******************************

k
tn
format long e
 end
u = U0(Ndof+1:2*Ndof);
w = U0(1:Ndof);

%        function [wu] = diagpre(g)
%    
%       
%       wu = zeros(2*Ndof,1);
%    
%       wu(1:Ndof) = (tao*A+M)\g(1:Ndof);
%    
%       wu(Ndof+1:2*Ndof)  =((efsilonsquare)*A+3*M)\(g(Ndof+1:2*Ndof));  
% 
%     
%       
%   end

end % end of CahnHilliard