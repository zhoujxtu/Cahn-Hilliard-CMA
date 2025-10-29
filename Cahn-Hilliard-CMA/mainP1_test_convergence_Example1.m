close all;clc;

%%  Generate an initial mesh
hk = 1/16;
[node,elem] = squaremesh([0,1,0,1],hk);

%% Parametere
pde = CahnHilliarddata3(hk);
global efsilonsquare 
efsilonsquare = 8.1e-3;
tao  = 1.0e-3;  %time step
times = 100;
   
maxIt = 3; 
h = zeros(maxIt,1);
tt = zeros(maxIt,1);
L2 = zeros(maxIt,1); 
H1 = zeros(maxIt,1);
for i = 1:maxIt 
    h(i) = hk/(2^(i-1));
    [node,elem] = squaremesh([0,1,0,1],h(i));
% tt(i)=tao/(2^(i-1));
% tms = times*(2^(i-1));


    %%u_order2 Solve
    [fullu,w,u] = CahnHilliard_newtonP1_EE2(node,elem,pde,tao,times);
    %[fullu,w,u] = CahnHilliard_newtonP1_EE2(node,elem,pde,tt(i),tms);
    tn = tao*times;
    %view_phi(u0,node,nx,ny,tn);
    L2(i) = getL2error(node,elem,pde.exactu,u,tn);
    
    %H1semi = getH1errortime(node,elem,pde.Du,u,[],tn);
    H1(i) = getH1errortime(node,elem,pde.Du,u,[],tn);
end
u_order1=log(H1(1:end-1)./H1(2:end))./log(h(1:end-1)./h(2:end));
u_order2=log(H1(1:end-1)./H1(2:end))./log(tt(1:end-1)./tt(2:end));
n = maxIt;
u_order=log(L2(1:n-1)./L2(2:n))./log(h(1:n-1)./h(2:n));

u_order1
H1



