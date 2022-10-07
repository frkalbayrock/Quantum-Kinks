clear all 

fileamp = fopen("renorm2point.dat", "r");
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


coordY = fscanf(fileamp,'%f', size);
plot(coordX,coordY);

%---Decorations
title('Initial State of Renormalized 2-point function <\rho^2>_R') 
xlabel('x')
ylabel('<\rho^2>_R') 
grid on;
axis([lx rx  -0.3 0.3]);
pbaspect([1 1 1]);
pause(0.0001)

        