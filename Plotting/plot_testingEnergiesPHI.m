clear all 

%This plotting routine animates the different kinds of energy of a field in a bar graph
%Right now it is plotting potential, kinetic and gradient energy of the field ϕ 
%- as time evolves.
%This routine is written because we seemed to have small energy to creates kinks 
%- although there were kinks. 
%Goal was to check if there is a negative energy to reduce the total energy

%Plot File(s)
fileampPE = fopen("data/energies/phiPotenergy.dat", "r");
fileampKE = fopen("data/energies/phiKinenergy.dat", "r");
fileampGE = fopen("data/energies/phiGradenergy.dat", "r");

%Get info about left-right ends of discrete space,dx and time steps
a = plotF_info();
lx_unitless=a(1);
rx_unitless=a(2);
dx=a(3);
time_steps  = a(4);
dt=a(5);
nsnaps=a(6);


%---------Main Plot---------%
%---How fast to go through data
modfactor=1;
frameCounter=0;


%Populate x(time) and y(energy) coordinates.
coordX = categorical({'Potential','Kinetic','Gradient'});

for i=1:nsnaps+1
    
    %-- ϕ energy
    coordY(1) = fscanf(fileampPE,'%f',1);
    coordY(2) = fscanf(fileampKE,'%f',1);
    coordY(3) = fscanf(fileampGE,'%f',1);
    
    
    if mod(i,modfactor)==0

        %---PLot
        bar(coordX,coordY);
        % barvalues;

        for b=1:3
            barTopper = sprintf('E(%s) = %.3f', coordX(b), coordY(b));
            text(coordX(b), coordY(b)+1, barTopper, 'FontSize', 10);
        end
        %---Decorations
        title('Potential, Kinetic and Gradient Energies of ϕ as Time Evolves') 
        xlabel('Type')
        ylabel('Energy') 
        grid on;
        ylim([-0.5,10]) 
        pbaspect([1 1 1]);
        pause(0.0001)

        %--Add frame to the flip book
        frameCounter=frameCounter+1;
        flipBook(frameCounter) = getframe(gcf);
    end
end
hold off;
    
%--Movie Recording
folderName='Plots and movies/';
graphName='Phi Pot,Kin,Grad Energies';
fileName=append(folderName,graphName);
movieWriter = VideoWriter(fileName,'MPEG-4');
movieWriter.FrameRate=30;
open(movieWriter);
writeVideo(movieWriter,flipBook);
close(movieWriter)
hold off;



   clear all 

%This plotting routine animates the different kinds of energy of a field in a bar graph
%Right now it is plotting potential, kinetic and gradient energy of the field ϕ 
%- as time evolves.
%This routine is written because we seemed to have small energy to creates kinks 
%- although there were kinks. 
%Goal was to check if there is a negative energy to reduce the total energy

%Plot File(s)
fileampPE = fopen("data/energies/phiPotenergy.dat", "r");
fileampKE = fopen("data/energies/phiKinenergy.dat", "r");
fileampGE = fopen("data/energies/phiGradenergy.dat", "r");

%Get info about left-right ends of discrete space,dx and time steps
a = plotF_info();
lx_unitless=a(1);
rx_unitless=a(2);
dx=a(3);
time_steps  = a(4);
dt=a(5);
nsnaps=a(6);


%---------Main Plot---------%
%---How fast to go through data
modfactor=40;
frameCounter=0;


%Populate x(time) and y(energy) coordinates.
coordX = categorical({'Potential','Kinetic','Gradient'});

for i=1:nsnaps+1
    
    %-- ϕ energy
    coordY(1) = fscanf(fileampPE,'%f',1);
    coordY(2) = fscanf(fileampKE,'%f',1);
    coordY(3) = fscanf(fileampGE,'%f',1);
    
    
    if mod(i,modfactor)==0

        %---PLot
        bar(coordX,coordY);
        % barvalues;

        for b=1:3
            barTopper = sprintf('E(%s) = %.3f', coordX(b), coordY(b));
            text(coordX(b), coordY(b)+1, barTopper, 'FontSize', 10);
        end
        %---Decorations
        title('Potential, Kinetic and Gradient Energies of ϕ as Time Evolves') 
        xlabel('Type')
        ylabel('Energy') 
        grid on;
        ylim([-0.5,10]) 
        pbaspect([1 1 1]);
        pause(0.0001)

        %--Add frame to the flip book
        frameCounter=frameCounter+1;
        flipBook(frameCounter) = getframe(gcf);
    end
end
hold off;
    
%--Movie Recording
folderName='Plots and movies/';
graphName='Phi Pot,Kin,Grad Energies';
fileName=append(folderName,graphName);
movieWriter = VideoWriter(fileName,'MPEG-4');
movieWriter.FrameRate=30;
open(movieWriter);
writeVideo(movieWriter,flipBook);
close(movieWriter)
hold off;



   