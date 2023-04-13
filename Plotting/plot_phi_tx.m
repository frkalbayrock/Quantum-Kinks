clear all 

fileamp = fopen("data/phi.dat", "r");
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

%---How fast to go through data
modfactor=1;
frameCounter=0;

for m=1:nsnaps    

    coordY = fscanf(fileamp,'%f', size);
    tCoord(m)=m*time_steps/nsnaps*dt;
    xCoord=coordX;
    txMatrix(m,:) = coordY;

end

%Surf Plot --BEST
surf(xCoord,tCoord,txMatrix,'EdgeColor', 'None', 'facecolor','interp')
view([0 0 1])
axis([lx rx min(tCoord) max(tCoord)]);

%-Pcolor Plot --2ND BEST
    % s=pcolor(xCoord,tCoord,txMatrix);
    % s.EdgeColor='None';
    % shading='interp';

%-Imagesc Plot -- 3RD
    % imagesc(txMatrix,'Interpolation','nearest')
    % set(gca,'ydir','norm')
    % shading flat;

%-Contour Plot -- 4TH
    % contourf(txMatrix,'LineWidth',0.000001)

%---Decorations
pbaspect([1 1 1]);
colorbar
colormap(flipud(hot))
% colormap(parula)
title('\phi(x,t) Evolution') 
xlabel('x')
ylabel('t') 
grid on;


%---Save the plot
folderName='Plots and movies/';
graphName='phi-Spacetime.png';
fileName=append(folderName,graphName);
exportgraphics(gcf,fileName,'Resolution',100)