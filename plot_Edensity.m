clear all 

fileamp(1) = fopen("data/energies/phi-ED.dat", "r");
fileamp(2) = fopen("data/energies/psi-ED.dat", "r");
fileamp(3) = fopen("data/energies/Z-ED.dat", "r");
%Initilize the arrays
coordX(1)=0;
coordY1(1)=0;
coordY2(1)=0;
coordY3(1)=0;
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

%Populate x-coordinate
for n=0:size-1
    coordX(n+1) = lx + n*dx;
end

for m=3:3
    %---Get data
    coordY = fscanf(fileamp(m),'%f',size); 


    %---Plot graph
    plot(coordX,coordY)
    hold on;
end

    %---Decoration
    title('Energy Density of 3-fields ') 
    xlabel('x')
    ylabel('H(x)') 
    legend('$\phi$','$\psi$','$\rho$','Interpreter','latex','FontSize',16,'TextColor','blue')
    grid on;
    % axis([lx rx -5 15]);
    pbaspect([1 1 1]);
    hold off;



% %---Save the plot
% folderName='Plots and movies/';
% graphName='energy.png';
% fileName=append(folderName,graphName);
% exportgraphics(gcf,fileName,'Resolution',100)

   