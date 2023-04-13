clear all 
in_file1= fopen("data/initial configuration_phi.dat","r");
in_file2= fopen("data/initial configuration_psi.dat","r");
fileamp = fopen("data/phi.dat", "r");
fileamp2= fopen("data/psi.dat", "r");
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
modfactor=20;
frameCounter=0;

for m=0:nsnaps  %time_steps
    if m==0
        coord_Phi = fscanf(in_file1,'%f', size);
        coord_Psi = fscanf(in_file2,'%f', size);
    else
        coord_Phi = fscanf(fileamp,'%f', size);
        coord_Psi = fscanf(fileamp2,'%f', size);
    end
    if mod(m,modfactor)==0
        %---Plot phi
        yyaxis left
        plot(coordX,coord_Phi);
            %---Decorations
            % title('Field Configuration of \phi(x) and \psi(x) Time Evolution') 
            xlabel('x')
            ylabel('\phi(x)')% \psi(x)') 
            grid on;
            axis([lx rx  -3 3]);
            pbaspect([1 1 1]);
            pause(0.0001)
        %---Plot psi
        yyaxis right
        plot(coordX,coord_Psi,':','LineWidth',1);
            %---Decorations
            % title('Field Configuration of \phi(x) and \psi(x) Time Evolution') 
            xlabel('x')
            ylabel('\psi(x)')% \psi(x)') 
            grid on;
            axis([lx rx  -15 15]);
            pbaspect([1 1 1]);
            pause(0.0001)
    
        %---Save the plot
        folderName='Plots and movies/Snapshot-classical/phi-psi/';
        graphName= append('phi-psi',num2str(frameCounter),'.png');
        fileName=append(folderName,graphName);
        exportgraphics(gcf,fileName,'Resolution',100)  
        frameCounter=frameCounter+1; 
    end
end


