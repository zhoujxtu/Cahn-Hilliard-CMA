%CahnHilliardMain_EE
%% 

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
global efsilonsquare Ac
Ac=2;
efsilonsquare = 1e-4;
%efsilon = 0.05;
pde = CahnHilliarddata_EX3;
%pde = CahnHilliarddata2(h);
%pde = CahnHilliarddata(h);
tao  = 1.0e-3;
times = 1000;



%[fullu,w,u]  = CahnHilliard_newtonP1_EE22(node,elem,pde,tao,times);
[fullu,w,u]    = CahnHilliard_newtonP2_EE(node,elem,pde,tao,times);




return

