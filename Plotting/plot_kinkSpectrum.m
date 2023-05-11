clear all 

%This subroutine checks the data coming from 
%Fortran run for 3-field project for kink spectrum 
%in 2-D parameter space of velocity and amplitude.

%Main Directory
mainDir='../dataAll';

%Marker 
count=0;

for ivel=2:3
    
    %Set the velocity of Psi Gaussians
    format short
    vel =  0.0501*ivel;
    stVel = num2str(vel);
    stVel = stVel(1:4);
    velDir=append('vel=',stVel);
    
    for iamp=10:30
    
        %----Set the amplitude of Psi Gaussians
        format short
        amp =  0.5001*iamp;
        stAmp = num2str(amp);  
        %Number of digits causes problem when reading so;
        %single digit values and double digit values treated differently
        if iamp>=20     
            stAmp = stAmp(1:4);
        else
            stAmp = stAmp(1:3);
        end
        ampDir=append('amp=',stAmp);
        currentFolderName=append(maindDir,'/',velDir,'/',ampDir,'/');
        fileName=append(currentFolderName,'kinks.dat');

        fileamp = fopen(fileName,'r');
        fscanf(fileamp,'%s',1);
        numberofKinks = fscanf(fileamp,'%f',1);


        if numberofKinks==0
            fprintf('No kinks, amp= %f, velocity=%f \n',round(amp,2),round(vel,2));
        elseif numberofKinks>0
            count=count+1;
            %Record where the kinks are observed
            coordAmp(count)=round(amp,2);   %"2" means round to 2 digits to the right of the decimal point
            coordVel(count)=round(vel,2); 
        else
            fprintf("There was an error -- number of kinks wasn't read correctly")
        end
    end
end

%--Plot the parameter space where kink are observed
%Plot
plot(coordAmp,coordVel,'square','MarkerSize',10,'MarkerFaceColor',[0,1,0])
%Decorations
axis([4 16 0 1]); %Range of the parameters (approximately)
title('Kink Spectrum on Velocity and Amplitude Parameter Space') 
xlabel('Amplitude')
ylabel('Velocity') 
grid on;
pbaspect([1 1 1]);
pause(0.0001)

%---Save the plot
mkdir 'Plots and movies/'
folderName='Plots and movies/';
graphName='kinkSpectrum.png';
fileName=append(folderName,graphName);
exportgraphics(gcf,fileName,'Resolution',100)