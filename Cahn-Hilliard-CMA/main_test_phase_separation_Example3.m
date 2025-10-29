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
[node,elem] = squaremesh([0,1,0,1],h);
 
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
global efsilonsquare 
efsilonsquare = 1e-4;
pde = CahnHilliarddata_EX3;
%pde = CahnHilliarddata2(h);
%pde = CahnHilliarddata(h);
tao  = 1.0e-3;
times = 10;



 [fullu,w,u]  = CahnHilliard_newtonP1_EE22(node,elem,pde,tao,times);


return



