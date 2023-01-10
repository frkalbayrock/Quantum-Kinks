clear all 

%

%Kink counter 
count=0;
for ivel=2:3
    
    %Set the velocity of Psi Gaussians
    format short
    vel =  0.0501*ivel;
    stVel = num2str(vel);
    stVel = stVel(1:4);
    % fprintf("Velocity:%s\n",stVel);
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
        % fprintf("Amplitude:%s\n",stAmp);
        ampDir=append('amp=',stAmp);
        currentFolderName=append('dataAll/',velDir,'/',ampDir,'/');
        fileName=append(currentFolderName,'kinkFound.dat');

        %Check if the kinkFound.dat exists in the current folder and store as boolean
        kinkFlag = isfile(fileName);

        if kinkFlag==1
            fprintf('found one, amp= %f, velocity=%f \n',round(amp,2),round(vel,2));
            count=count+1;

            %Record where the kinks are observed
            coordAmp(count)=round(amp,2);
            coordVel(count)=round(vel,2); 
        end
    end
end

%--Plot the parameter space where kink are observed
%Plot
plot(coordAmp,coordVel,'square','MarkerSize',20)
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