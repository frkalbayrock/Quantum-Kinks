clear all 

% This plotting routine animates the energy of individual fields. 
% E = pot+kin+grad ---> no interaction energy
% It plots the total energy of fields ϕ and ψ 


%---Plot File(s)
fileamp1 = fopen("data/energies/energyPHI.dat", "r");
fileamp2 = fopen("data/energies/energyPSII.dat", "r");


%---Get info about left-right ends of discrete space,dx and time steps
infofile = fopen("data/info.dat", "r");
for i=1:5
    a(i) = fscanf(infofile, '%f',1);
end
lx_unitless=a(1);
rx_unitless=a(2);
dx=a(3);
time_steps  = a(4);
dt = a(5);


%---------Main Plot---------%
%---How fast to go through data
modfactor=40;
frameCounter=0;


%---Populate x(time) and y(energy) coordinates.
coordX = categorical({'\phi','\psi'});

for i=1:time_steps+1
    
    %-- ϕ energy
    coordY(1) = fscanf(fileamp1,'%f',1);
    %-- ψ  Energy
    coordY(2) = fscanf(fileamp2,'%f',1);
    
    
    if mod(i,modfactor)==0

        %---Plot
        bar(coordX,coordY);

        for b=1:2
            barTopper = sprintf('E(%s) = %.3f', coordX(b), coordY(b));
            text(coordX(b), coordY(b)+5, barTopper, 'FontSize', 10);
        end
        %---Decorations
        title('Individual Energies of ϕ and ψ as Time Evolves') 
        xlabel('Fields')
        ylabel('Energy') 
        grid on;
        ylim([0,coordY(2)*1.1]) 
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
graphName='Energy Transfer';
fileName=append(folderName,graphName);
movieWriter = VideoWriter(fileName,'MPEG-4');
movieWriter.FrameRate=30;
open(movieWriter);
writeVideo(movieWriter,flipBook);
close(movieWriter)
hold off;



   