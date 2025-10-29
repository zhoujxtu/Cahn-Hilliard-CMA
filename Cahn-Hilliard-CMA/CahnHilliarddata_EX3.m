function pde = CahnHilliarddata_EX3
%\frac{\partial c}{\partial t} - \nabla(\nabla(\frac{df}{dc}-\lambda\nabla^{2}c))= 0 \\Omega,
%(\nabla\left(\frac{d f}{d c} - \lambda \nabla^{2}c\right)\right)= 0 \partial\Omega
%\lambda \nabla c \cdot n &=& 0 \partial\Omega.
%% there are there cases come from 
%A nonconforming finite element method for the Cahn?Hilliard equation; and
%http://fenicsproject.org/documentation/dolfin/dev/python/demo/pde/cahn-hilliard/python/documentation.html


pde = struct('initial_u',@initial_u,'initial_w',@initial_w,'F',@F,'dFdu',@dFdu,'df2du2',@df2du2,'dFdupart1',@dFdupart1,'dFdupart2',@dFdupart2);
 

    function z = initial_u(p)   % initial value
x = p(:,1);
y = p(:,2);
n = size(x,1);
rand('state',2);
%**************CASE  One***************************************
z =  0.01*rand(n,1)-0.05;
%z = 0.63*ones(n,1);
%z = z - mean(z);
end

    function z = initial_w(p)   % initial value
    

x = p(:,1);
y = p(:,2);
n = size(x,1);

%**************CASE One***************************************
%z = zeros(ndof,1)+dFdu(initial_u(ndof));
z= zeros(n,1)+dFdu(initial_u(p));


end

 function z = F(u)
    z = 1.0/4*(u.^2-1).^2;
end




function z = dFdu(u)
%**************CASE One***************************************
%z = 100*(2*u-6*u.^2+4*u.^3);
z = u.^3-u;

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

 function z = df2du2(u) 
%**************CASE One***************************************
z = 3*u.^2;
 end




end