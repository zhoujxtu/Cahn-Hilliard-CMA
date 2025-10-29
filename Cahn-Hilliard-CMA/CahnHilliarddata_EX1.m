function pde = CahnHilliarddata_EX1(efsilon)
%\frac{\partial c}{\partial t} - \nabla(\nabla(\frac{df}{dc}-\lambda\nabla^{2}c))= 0 \\Omega,
%(\nabla\left(\frac{d f}{d c} - \lambda \nabla^{2}c\right)\right)= 0 \partial\Omega
%\lambda \nabla c \cdot n &=& 0 \partial\Omega.
%% there are there cases come from 
%A nonconforming finite element method for the Cahn?Hilliard equation; and
%http://fenicsproject.org/documentation/dolfin/dev/python/demo/pde/cahn-hilliard/python/documentation.html
global efsilonsquare

pde = struct('initial_u',@initial_u,'initial_w',@initial_w,'hh',@hh,'dFdu',@dFdu,'dFdupart1',@dFdupart1,'df2du2',@df2du2,'F',@F);
 

    function z = initial_u(node)   % initial value

x = node(:,1);
y = node(:,2);

        
        z = tanh(1/(sqrt(2*efsilonsquare))*min(sqrt((x+0.3).^2+y.^2)-0.3,sqrt((x-0.3).^2+y.^2)-0.25));
        
        




    end

    function z = initial_w(node)   % initial value
    

%x = p(:,1);
%y = p(:,2);
n = size(node,1);

%**************CASE One***************************************
z = zeros(n,1)+dFdu(initial_u(node));





end

 function z = F(u)
    z = 1.0/4*(u.^2-1).^2;
end

 function z = hh(x) 
%**************CASE ONE***************************************
     z = ones(size(x,1),1);
    part2 = (x>0.05 & x<0.15);  % n = (-1,0); 
    z(part2) =  0.5*(1+sin(10*pi*x(part2)));
    

    part3 = (x>0.15&x<0.5);  % n = (-1,0); 
    z(part3) =  0;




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