clear all 

fileamp = fopen("../data/initial configuration_psi.dat", "r");
%fileamp = fopen("data/test_der.dat", "r");
%Initilize the arrays
coordX(1)=0;
coordY(1)=0;
%Get info about left-right ends of discrete space,dx and time steps
a = plotF_info();
lx_unitless=a(1);
rx_unitless=a(2);
dx=a(3);
time_steps  = a(4);
dt=a(5);
nsnaps=a(6);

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

%---Get data
coordY = fscanf(fileamp,'%f', size);

%%
latCounter=0;
for i=1:length(coordY)
    if coordY(i)>10^-3
        latCounter = latCounter+1;
    end
end
fprintf("Number of Lattice points inside Gaussian: %f\n",latCounter)
   
%---Plot
plot(coordX,coordY);

%---Decoration
title('Initial Field Configuration of \psi(x) at t=0') 
xlabel('x')
ylabel('\psi(x)')    
grid on;
axis([lx rx -6 6]);
pbaspect([1 1 1]);
pause(0.000001)
  

%---Save the plot
folderName='Plots and movies/';
graphName='initial_psi.png';
fileName=append(folderName,graphName);
exportgraphics(gcf,fileName,'Resolution',100)        
         


   