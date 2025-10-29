%CahnHilliardMain_EE
%% 
%\frac{\partial c}{\partial t} - \nabla(\nabla(\frac{df}{dc}-\lambda\nabla^{2}c))= 0 \\Omega,
%(\nabla\left(\frac{d f}{d c} - \lambda \nabla^{2}c\right)\right)= 0 \partial\Omega
%\lambda \nabla c \cdot n &=& 0 \partial\Omega.
close all
clear all 
%% Parameters

%%  Generate an initial mesh
% node = [0,0; 0,1; 1,0;1,1];            % nodes
% elem = [1,3,2; 4,2,3];                 % elements
% elem = label(node,elem);               % label the mesh
h   = 1/32;
%h0  = 1/128;
[node,elem] = squaremesh([-1,1,-1,1],h);
 
bdFlag = setboundary(node,elem,'Neumann');    % Dirichlet boundary condition    
%[node,elem,bdFlag] = uniformrefine(node,elem,bdFlag);
% showmesh(node,elem);                            % plot mesh                
% findelem(node,elem,'all','index','color','g');  % plot element indices
% findnode(node,'all','index','color','r');       % plot node indices
%%  Get a fine mesh by uniform bisection
for k = 1:0
     [node,elem,bdFlag] = uniformrefine(node,elem,bdFlag);  
%    [node,elem] = bisect(node,elem,'all');
end

% showmesh(node,elem);                            % plot mesh                
% findelem(node,elem,'all','index','color','g');  % plot element indices
% findnode(node,'all','index','color','r');       % plot node indices
% NT  = size(elem,1);
%N   = size(node,1);
NT   = size(elem,1);
global efsilonsquare Ac
Ac=1/16;
efsilonsquare =2.5e-1;
pde = CahnHilliarddata_EX1;
tao  = 1.0e-3;
times = 1000;
[fullu,u0]    = CahnHilliard_newtonP2_EE2(node,elem,pde,tao,times);

  energy = zeros(times,1);
  for i = 1 : times
      
        %energy(i) = energy_cahn_hilliard(node,elem,fullu(:,i),4,pde);
        energy(i) = energy_cahn_hilliardp2(node,elem,fullu(:,i),8,pde);
  end
  
  plot([tao:tao:times*tao],energy);
 ylabel('Energy');xlabel('T');
 
return


