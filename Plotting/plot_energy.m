clear all 

fileamp = fopen("data/energy.dat", "r");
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

%Populate x(time) and y(energy) coordinates.
for n=1:nsnaps
 coordX(n) = n;
end

%---Get data
coordY = fscanf(fileamp,'%f', nsnaps); 

%---Plot graph
plot(coordX,coordY);

%---Decoration
title('Energy Over Time ') 
xlabel('t')
ylabel('E(t)') 
grid on;
%axis([0 1800 230 450]);
pbaspect([1 1 1]);
pause(0.0001) 

%---Save the plot
folderName='Plots and movies/';
graphName='energy.png';
fileName=append(folderName,graphName);
exportgraphics(gcf,fileName,'Resolution',100)

   