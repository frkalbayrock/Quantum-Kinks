clear all 

fileamp = fopen("data/dphidt.dat", "r");
%Initilize the arrays
coordX(1)=0;
coordY(1)=0;
%Get info about left-right ends of discrete space,dx and time steps
infofile = fopen("data/info.dat", "r");
for i=1:4
    a(i) = fscanf(infofile, '%f',1);
end
lx_unitless=a(1);
rx_unitless=a(2);
dx=a(3);
time_steps  = a(4);

%Number of space points 
%(add +1 depending on pbc and definition of lx rx in fortran)
size = rx_unitless-lx_unitless+1; 

%Left and right ends in discrete x-space (now with units)
lx=dx*lx_unitless;
rx=dx*rx_unitless;


%Populate x-coordinate
for n=0:size-1
 coordX(n+1) = lx + n*dx;
end

for m=1:time_steps
    coordY = fscanf(fileamp,'%f', size);
   
    
    if mod(m,10)==0
        plot(coordX,coordY);
        title('Field Configuration of $\dot{\phi}(x)$ Time Evolution','Interpreter','latex') 
        xlabel('x')
        ylabel('$\dot{\phi}$','Interpreter','latex') 
        grid on;
        axis([lx rx -2 2]);
        %axis([-60 60 -2.1 2.1]);
        pbaspect([1 1 1]);
        pause(0.0001)
              
    end
end

         


   