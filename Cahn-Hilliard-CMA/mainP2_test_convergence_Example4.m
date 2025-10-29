%CahnHilliardMain
% Chect it is correct. 08192013. in our paper the first example.
%% 
%\frac{\partial c}{\partial t} - \nabla(\nabla(\frac{df}{dc}-\lambda\nabla^{2}c))= 0 \\Omega,
%(\nabla\left(\frac{d f}{d c} - \lambda \nabla^{2}c\right)\right)= 0 \partial\Omega
%\lambda \nabla c \cdot n &=& 0 \partial\Omega.
close all
clear all

%%
%% Parameters
%  maxN = 2e3;     theta = 0.5;    maxIt = 1; 
%  N = zeros(maxIt,1);     errL2 = zeros(maxIt,1);     errH1 = zeros(maxIt,1);

%%  Generate an initial mesh
% node = [0,0; 0,1; 1,0;1,1];            % nodes
% elem = [1,3,2; 4,2,3];                 % elements
% elem = label(node,elem);               % label the mesh
domainx = 1;
domainy = domainx;
h   = domainx/16;
[node,elem] = squaremesh([0,domainx,0,domainy],h);
[~,edge] = dofedge(elem);
bdFlag = setboundary(node,elem,'Neumann');        % Dirichlet boundary condition    
% showmesh(node,elem);                            % plot mesh                
% findelem(node,elem,'all','index','color','g');  % plot element indices
% findnode(node,'all','index','color','r');       % plot node indices
%%  Get a fine mesh by uniform bisection
for k = 1:0
     [node,elem,bdFlag] = uniformrefine(node,elem,bdFlag); 
end


%% Some parameter 
global efsilonsquare c Ac
Ac = 2; %  »Àπ§œÓ
c = 1.0;
efsilonsquare = 8.1e-3;
pde   = CahnHilliarddata2(h);
%pde = CahnHilliarddata_EX2;
%pde = CahnHilliarddataEX1(h); 
nframes=10;
N = size(node,1);
NT = size(elem,1);
%tao = 1e-4;
%fullu = sparse(N,nframes+1);

tao = (1e-2)*h;
nframes = nframes/h;

%% initial condition
 u0 = pde.initial_u(node);% initial vavlue u
 w0 = pde.initial_w(node); % initial vavlue w

%% Mixed finite lelement
[fullu, wH,uH]        = CahnHilliard_newtonP2_EE22(node,elem,pde,u0,w0,tao,nframes);
l2  = getL2errortime(node,elem,pde.exactu,uH,tao*nframes)
 H1semi = getH1errortime(node,elem,pde.Du,uH,[],tao*nframes);
errH1 = sqrt(l2^2+H1semi^2)

