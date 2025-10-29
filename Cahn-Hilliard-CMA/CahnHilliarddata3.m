function pde = CahnHilliarddata3(h)
%\frac{\partial c}{\partial t} - \nabla(\nabla(\frac{dF}{dc}-\lambda\nabla^{2}c))= 0 \\Omega,
%(\nabla\left(\frac{d f}{d c} - \lambda \nabla^{2}c\right)\right)= 0 \partial\Omega
%\lambda \nabla c \cdot n &=& 0 \partial\Omega.
global efsilonsquare c
pde = struct('exactu',@exactu,'exactw',@exactw,'f',@f,'F',@F,'initial_u',@initial_u,'initial_w',@initial_w,'dFdu',@dF2du2,'dF2du2',@dFdu,'dFdupart1',@dFdupart1,'df2du2',@df2du2,'Du',@Du...
    ,'g_N',@g_N,'Dw',@Dw,'dFpartdu2',@dFpartdu2);

function z = initial_u(p)   % initial value
x = p(:,1);
y = p(:,2);
n = size(x,1);
%**************CASE ONE***************************************
z = exactu(p,0);
%**************CASE TWO***************************************
% z = zeros(n,1); 
% x0 = 0.5;
% y0 = 0.5;
% w=pi/(4*h0); 
% xys = find((x-x0)<=(8*h0)&(y-y0)<=(8*h0)&(x-x0)>=0&(y-y0)>=0);
% z(xys) = (1.0e-3)*(sin(w*(x(xys)-x0))).^3.*(sin(w*(y(xys)-y0))).^3;
%**************CASE THREE***************************************
% n = size(x,1);
% z = zeros(n,1); 
% x0 = 0.0;
% y0 = 0.0;
% w=pi/(4*h0); 
% xys = find((x-x0)<=(8*h0)&(y-y0)<=(8*h0)&(x-x0)>=0&(y-y0)>=0);
% z(xys) = (1.0e-3)*(sin(w*(x(xys)-x0))).^3.*(sin(w*(y(xys)-y0))).^3;
%**************CASE FOUR***************************************

%z = 0.63+0.02*(0.5-rand(n,1)); 

end

function z = initial_w(p)   % initial value
x = p(:,1);
y = p(:,2);
n = size(x,1);
%**************CASE ONE***************************************
%u_xx   = c*2*pi^2*cos(2*pi*x).*(sin(pi*y)).^2; 
%u_yy   = c*2*pi^2*cos(2*pi*y).*(sin(pi*x)).^2;
u_xx = -pi^2*cos(pi*x).*cos(pi*y);
u_yy = -pi^2*cos(pi*x).*cos(pi*y);
laplace_u= u_xx+u_yy;
z = -efsilonsquare*laplace_u+dFdu(exactu(p,0));

%**************CASE TWO***************************************

% z = zeros(n,1);
% w = pi/(4*h0);
% x0 = 0.5;
% y0 = 0.5;
% xys = find((x-x0)<=8*h0&(y-y0)<=8*h0&(x-x0)>=0&(y-y0)>=0);
% z(xys) = (sin(2*w*(x(xys)-x0)).*cos(w*(x(xys)-x0))-(sin(w*(x(xys)-x0)).^3)).*(sin(w*(y(xys)-y0))).^3;
% z(xys) = z(xys)+(sin(2*w*(y(xys)-y0)).*cos(w*(y(xys)-y0))-(sin(w*(y(xys)-y0)).^3)).*(sin(w*(x(xys)-x0))).^3;
% z(xys) = 3*w^2*z(xys);
% z = -(1.0e-3)*efsilonsquare*z + dFdu(initial_u(p));


%**************CASE THREE***************************************
% z = zeros(n,1);
% w = pi/(4*h0);
% x0 = 0.0;
% y0 = 0.0;
% xys = find((x-x0)<=8*h0&(y-y0)<=8*h0&(x-x0)>=0&(y-y0)>=0);
% z(xys) = (sin(2*w*(x(xys)-x0)).*cos(w*(x(xys)-x0))-(sin(w*(x(xys)-x0)).^3)).*(sin(w*(y(xys)-y0))).^3;
% z(xys) = z(xys)+(sin(2*w*(y(xys)-y0)).*cos(w*(y(xys)-y0))-(sin(w*(y(xys)-y0)).^3)).*(sin(w*(x(xys)-x0))).^3;
% z(xys) = 3*w^2*z(xys);
% z = -(1.0e-3)*efsilonsquare*z + dFdu(initial_u(p));
%**************CASE FOUR***************************************

%z = zeros(n,1);
end


 function z = dFdupart1(u)
%**************CASE One***************************************
%z = 100*(2*u-6*u.^2+4*u.^3);
z = u.^3;

end

function z = dFdupart2(u)
%**************CASE One***************************************
%z = 100*(2*u-6*u.^2+4*u.^3);
z = -u;

end
function z = dFdu(u) 
 %**************CASE ONE  ---THREE***************************************
 z = (u.^3-u);
 %**************CASE FOUR***************************************
% z = 100*(2*u-6*u.^2+4*u.^3);
end
function z = dF2du2(u) 
 %**************CASE ONE  ---THREE***************************************
 z = (3*u.^2-1);
 %**************CASE FOUR***************************************
% z = 100*(2*u-6*u.^2+4*u.^3);
 end
 function z = df2du2(u) 
%**************CASE One***************************************
z = 3*u.^2;
 end






 function z = F(u) 
 %**************CASE ONE  ---THREE***************************************
 z = 1.0/4*(u.^2-1).^2;

 %**************CASE FOUR***************************************
% z = 100*(2*u-6*u.^2+4*u.^3);
 end



function z = f(p,t)
x = p(:,1);
y = p(:,2);
n = size(x,1);

% u_x = c*pi*exp(-t)*sin(2*pi*x).*(sin(pi*y)).^2;
u_x = -pi*exp(-t)*cos(pi*y).*sin(pi*x);
% u_y = c*pi*exp(-t)*sin(2*pi*y).*(sin(pi*x)).^2;
u_y = -pi*exp(-t)*cos(pi*x).*sin(pi*y);
u_xx = -pi^2*exp(-t)*cos(pi*x).*cos(pi*y);
u_yy = -pi^2*exp(-t)*cos(pi*x).*cos(pi*y);
% u_xx   = c*pi^2*exp(-t)*2*cos(2*pi*x).*(sin(pi*y)).^2; 
% u_yy   = c*pi^2*exp(-t)*2*cos(2*pi*y).*(sin(pi*x)).^2;
laplace_u= u_xx+u_yy;
%u_xxxx = c*pi^4*exp(-t)*(-8)*cos(2*pi*x).*(sin(pi*y)).^2;
u_xxxx = pi^4*exp(-t)*cos(pi*x).*cos(pi*y);
%u_yyyy = c*pi^4*exp(-t)*(-8)*cos(2*pi*y).*(sin(pi*x)).^2;
u_yyyy = pi^4*exp(-t)*cos(pi*x).*cos(pi*y);
%u_xxyy = c*pi^4*exp(-t)*4*cos(2*pi*x).*cos(2*pi*y);
u_xxyy = pi^4*exp(-t)*cos(pi*x).*cos(pi*y);
%    z = -exactu(p,t) + efsilonsquare*(u_xxxx+u_yyyy+2*u_xxyy)-(3*(exactu(p,t)).^2-1).*laplace_u-6*exactu(p,t)...
%      .*((u_x).^2+(u_y).^2);
z = efsilonsquare*(u_xxxx+u_yyyy+2*u_xxyy)+laplace_u-(exactu(p,t)+3*(exactu(p,t)).^2.*laplace_u+6*exactu(p,t)...
  .*((u_x).^2+(u_y).^2));
% z = -exactu(p,t) + efsilonsquare*(u_xxxx+u_yyyy+2*u_xxyy)+laplace_u-...
%   6*exp(-3*t)*((5*sin(x).^4.*cos(x).^2-sin(x).^6).*sin(y).^6+(5*sin(y).^4.*cos(y).^2-sin(y).^6).*sin(x).^6);

%*****************case two-four****************************
%z = zeros(n,1); 
end

function z = exactu(p,t)  
x = p(:,1);
y = p(:,2);
% z = c*exp(-t).*(sin(pi*x)).^2.*(sin(pi*y)).^2;
z = exp(-t).*cos(pi*x).*cos(pi*y);
end

function z = exactw(p,t)  
x = p(:,1);
y = p(:,2);
n = size(x,1);
%**************CASE ONE***************************************
% u_xx   = c*exp(-t)*2*pi^2*cos(2*pi*x).*(sin(pi*y)).^2; 
% u_yy   = c*exp(-t)*2*pi^2*cos(2*pi*y).*(sin(pi*x)).^2;
u_xx = -pi^2*exp(-t)*cos(pi*x).*cos(pi*y);
u_yy = -pi^2*exp(-t)*cos(pi*x).*cos(pi*y);
laplace_u= u_xx+u_yy;
z = -efsilonsquare*laplace_u+dFdu(exactu(p,t));
%**************CASE TWO***************************************
end

    function uprime =  Du(p,t)
    x = p(:,1); y = p(:,2);
%     uprime(:,1) = c*pi*exp(-t)*sin(2*pi*x).*(sin(pi*y)).^2;
uprime(:,1) = -pi*exp(-t)*cos(pi*y).*sin(pi*x);
%     uprime(:,2) = c*pi*exp(-t)*sin(2*pi*y).*(sin(pi*x)).^2;
uprime(:,2) = -pi*exp(-t)*cos(pi*x).*sin(pi*y);
    end
    function f = g_N(p)
    f = zeros(size(p,1),1);
    end


% function z = test(x,y)  
% z = x.^2+y.^2;
% %z = ones(p,1);
% end

    function uprime =  Dw(p,t)
    x = p(:,1); y = p(:,2);
   % uprime(:,1) = -efsilonsquare*c*2*pi^3*exp(-t)*sin(2*pi*x).*(1-4*(sin(pi*y)).^2)+c*pi*exp(-t)*dF2du2(exactu(p,t)).*sin(2*pi*x).*(sin(pi*y)).^2;
   % uprime(:,2) = -efsilonsquare*c*2*pi^3*exp(-t)*sin(2*pi*y).*(1-4*(sin(pi*x)).^2)+c*pi*exp(-t)*dF2du2(exactu(p,t)).*sin(2*pi*y).*(sin(pi*x)).^2;
   uprime(:,1) = -2*efsilonsquare*pi^3*exp(-t)*cos(pi*y).*sin(pi*x)+-pi*exp(-t)*dF2du2(exactu(p,t)).*cos(pi*y).*sin(pi*x);
    uprime(:,2) =-2*efsilonsquare*pi^3*exp(-t)*cos(pi*x).*sin(pi*y)+-pi*exp(-t)*dF2du2(exactu(p,t)).*cos(pi*x).*sin(pi*y);
    end





end