clear all 

%Plot File(s)
fileamp = fopen("data/energies/energyPHI.dat", "r");
% fileamp = fopen("data/energies/energyPSII.dat", "r");
% fileamp = fopen("data/energies/phiPotenergy.dat", "r");
% fileamp = fopen("data/energies/phiKinenergy.dat", "r");
% fileamp = fopen("data/energies/phiGradenergy.dat", "r");
% fileamp = fopen("data/energies/psiPotenergy.dat", "r");
% fileamp = fopen("data/energies/psiKinenergy.dat", "r");
% fileamp = fopen("data/energies/psiGradenergy.dat", "r");

%Overlay plot files -1 
% fileamp2 = fopen("data/energies/energyPHI.dat", "r");
fileamp2 = fopen("data/energies/energyPSII.dat", "r");
% fileamp2 = fopen("data/energies/phiPotenergy.dat", "r");
% fileamp2 = fopen("data/energies/phiKinenergy.dat", "r");
% fileamp2 = fopen("data/energies/phiGradenergy.dat", "r");
% fileamp2 = fopen("data/energies/psiPotenergy.dat", "r");
% fileamp2 = fopen("data/energies/psiKinenergy.dat", "r");
% fileamp2 = fopen("data/energies/psiGradenergy.dat", "r");

%Overlay plot files -2 
fileamp3 = fopen("data/energies/energyZ.dat", "r");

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

%Main Plot
%Populate x(time) and y(energy) coordinates.
for n=0:nsnaps
 coordX(n+1) = n*time_steps/nsnaps*dt;
end
coordY = fscanf(fileamp,'%f', nsnaps+1); 

%Overlay
coordY2=fscanf(fileamp2,'%f', nsnaps+1);

%Overlay -2 
coordY3=fscanf(fileamp3,'%f', nsnaps+1); 

plot(coordX,coordY);
hold on;
plot(coordX,coordY2)
hold on;
plot(coordX,coordY3)
grid on;

%--Decorations
% axis([0 200 0 93]);
legend('$\phi$','$\psi$','$\rho$','Interpreter','latex','FontSize',16,'TextColor','blue')
pbaspect([1 1 1]);
title('Energies') 
xlabel('t')
ylabel('E') 
pause(0.0001) 
hold off;

%---Save the plot
folderName='Plots and movies/';
graphName='Total Energies.png';
fileName=append(folderName,graphName);
exportgraphics(gcf,fileName,'Resolution',100)