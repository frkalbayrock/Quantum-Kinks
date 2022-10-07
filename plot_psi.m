clear all 

fileamp = fopen("data/psi.dat", "r");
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

%---How fast to go through data
modfactor=20;
frameCounter=0;

for m=1:time_steps
    coordY = fscanf(fileamp,'%f', size);
   
    if mod(m,20)==0
        %---Plot
        plot(coordX,coordY);

        %---Decorations
        title('Field Configuration of \psi(x) Time Evolution') 
        xlabel('x')
        ylabel('\psi(x)') 
        grid on;
        axis([lx rx -10 10]);
        %axis([-60 60 -2.1 2.1]);
        pbaspect([1 1 1]);
        pause(0.000001)
        
        %--Add frame to the flip book
        frameCounter=frameCounter+1;
        flipBook(frameCounter) = getframe(gcf);
    end
end

%--Movie Recording
folderName='Plots and movies/';
graphName='psi-field evolution';
fileName=append(folderName,graphName);
movieWriter = VideoWriter(fileName,'MPEG-4');
movieWriter.FrameRate=20;
open(movieWriter);
writeVideo(movieWriter,flipBook);
close(movieWriter)
hold off;

         


   