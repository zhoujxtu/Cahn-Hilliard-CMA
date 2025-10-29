close all;clc;

%%  Generate an initial mesh
hk = 1/100;
[node,elem] = squaremesh([0,1,0,1],hk);

%% Parametere
global efsilonsquare c Ac
Ac = 2; %  人工项
c = 1.0;
efsilonsquare = 2.5e-1;
pde   = CahnHilliarddata2(hk);
tao  = 1/100;  %time step
times = 10;

   
maxIt = 3; 
h = zeros(maxIt,1);
tt = zeros(maxIt,1);
L2 = zeros(maxIt,1); 
H1 = zeros(maxIt,1);
for i = 1:maxIt 
    h(i) = hk/(2^(i-1));
    [node,elem] = squaremesh([0,1,0,1],h(i));
tt(i)=tao/(2^(i-1));
tms = times*(2^(i-1));

u0 = pde.initial_u(node);% initial vavlue u
 w0 = pde.initial_w(node); % initial vavlue w

    %%u_order2 Solve
    % [fullu,w,u] = CahnHilliard_newtonP2_EE22(node,elem,pde,u0,w0,tao,times);
    [fullu, w,u] = CahnHilliard_newtonP2_EE22(node,elem,pde,u0,w0,tt(i),tms);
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

u_order2
H1



