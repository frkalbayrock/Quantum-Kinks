clear all 

%Plot File(s)
% fileamp = fopen("data/energies/energyPHI.dat", "r");
fileamp = fopen("data/energies/energyPSII.dat", "r");
% fileamp = fopen("data/energies/phiPotenergy.dat", "r");
% fileamp = fopen("data/energies/phiKinenergy.dat", "r");
% fileamp = fopen("data/energies/phiGradenergy.dat", "r");
% fileamp = fopen("data/energies/psiPotenergy.dat", "r");
% fileamp = fopen("data/energies/psiKinenergy.dat", "r");
% fileamp = fopen("data/energies/psiGradenergy.dat", "r");

%Overlay plot files
fileamp2 = fopen("data/energies/psiGradenergy.dat", "r");

%Initilize the arrays
coordX(1)=0;
coordY(1)=0;
%Get info about left-right ends of discrete space,dx and time steps
infofile = fopen("data/info.dat", "r");
for i=1:5
    a(i) = fscanf(infofile, '%f',1);
end
lx_unitless=a(1);
rx_unitless=a(2);
dx=a(3);
time_steps  = a(4);
dt = a(5);

%Number of space points 
%(add +1 depending on pbc and definition of lx rx in fortran)
size = rx_unitless-lx_unitless+1; 

%Left and right ends in discrete x-space (now with units)
lx=dx*lx_unitless;
rx=dx*rx_unitless;

%Main Plot
%Populate x(time) and y(energy) coordinates.
for n=1:time_steps
 coordX(n) = n;
end
coordY = fscanf(fileamp,'%f', time_steps); 

%Overlay
coordY2=fscanf(fileamp2,'%f', time_steps);

plot(coordX,coordY);
% hold on;
% plot(coordX,coordY2)
grid on;
% axis([0 200 0 93]);
pbaspect([1 1 1]);
pause(0.0001) 
hold off;
    




   