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

NT   = size(elem,1);
global efsilonsquare Ac
Ac=2;
efsilonsquare =2.5e-1;
pde = CahnHilliarddata_EX1;
%pde = CahnHilliarddata2(h);
%pde = CahnHilliarddata(h);
tao  = 1.0e-3;
times = 1000;



[fullu,w,u]  = CahnHilliard_newtonP1_EE2(node,elem,pde,tao,times);
%[fullu,u0]    = CahnHilliard_newtonP2_EE(node,elem,pde,tao,times);



%% PLOT : method one

%  x = linspace(0,1,31); y=x;
%  p = [elem ones(NT,1)];
% u0 = fullu(:,1);
% [~,tn,a2,a3] = tri2grid(node',p',u0,x,y);
% 
%  Mv = moviein(times);
%  umax=max(max(fullu));
%  umin=min(min(fullu));
% % [xx,yy]= meshgrid(0:0.01:domainx,0:0.01:domainy);
% %  
%  for j=1:times,...
% %  fullu(:,j) = pde.exactu(node,(j+1)*tao);
% 
%     uu=tri2grid(node,p',fullu(:,j),tn,a2,a3);i=find(isnan(fullu));fullu(i)=zeros(size(i));...
%     surf(x,y,uu);caxis([umin umax]);colormap(cool),...
% %     zz= c*exp(-j*tao)*(sin(pi*xx)).^2.*(sin(pi*yy)).^2;
% %     mesh(xx,yy,zz);
%   % axis([0 1 0 1 0 c]);...
%   %showsolution(node,elem,fullu(:,j));
% 
%    Mv(:,j) = getframe;...
%  end
% return
% PLOT: method  TWO

% if(size(fullu,1)>size(node,1))
% [node] = uniformrefine(node,elem,bdFlag); 
% end
%  x    = node(:,1);
%  y    = node(:,2);
% 
% nx=linspace(-1,1,128);
% ny=linspace(-1,1,128);
% [xx,yy] = meshgrid(nx,ny);
% %mov1 = avifile('example.avi')
% %vidObj = VideoWriter('2024.avi');
% %open(vidObj);
%  for j=1:times
% 
%      z  = fullu(:,j);
% 
% 
% 
% zz = griddata(x,y,z,xx,yy,'linear');
% pcolor(xx,yy,zz)
% colorbar;
% axis xy
% shading interp  %delete the mesh line
% %set(gca,'xtick',[],'xticklabel',[]) % delete the number in x lable
% %set(gca,'ytick',[],'yticklabel',[]) % delete the number in y lable
% 
% text(0.6,-0.8,'T:');
% text(0.68,-0.8,num2str(tao*j));
% Mv(j) = getframe;...
%     % writeVideo(vidObj,Mv(j));
%     % if (j==40||j==60||j==80)
%     % pause
%     % end
% 
% end
% %close(vidObj);

  energy = zeros(times,1);
  for i = 1 : times
      
        energy(i) = energy_cahn_hilliard(node,elem,fullu(:,i),4,pde);
        %energy(i) = energy_cahn_hilliardp2(node,elem,fullu(:,i),8,pde);
  end
  
  plot([tao:tao:times*tao],energy);
 ylabel('Energy');xlabel('T');
 
return

%   energy = zeros(times,1);
%   for i = 1 : times
%       
%         energy(i) = energy_cahn_hilliard(node,elem,fullu(:,i),4,pde);
%   end
%   plot([tao:tao:times*tao],energy);
%  

 
%  movie2avi(Mv,'ex3.avi')
%  pause
%  movie(Mv,1,100)
 
%surf(xx,yy,zz)

%showsolution(node,elem,uH)

