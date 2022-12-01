clear all, close all


mkdir 'Plots and movies/'

for ivel=2:11
    
    %Set the velocity of Psi Gaussians
    format short
    vel =  0.0501*ivel;
    stVel = num2str(vel);
    stVel = stVel(1:4);
    fprintf("Velocity:%s\n",stVel);
    velDir=append('vel=',stVel);
    
    for iamp=2:30
    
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
        fprintf("Amplitude:%s\n",stAmp);
        ampDir=append('amp=',stAmp);
        folderName=append(velDir,'/',ampDir,'/');

        %----Open file to be read
        
        fileamp = fopen(append(folderName,"data/phi.dat"), "r");

        %Initilize the arrays
        coordX(1)=0;
        coordY(1)=0;
        %Get info about left-right ends of discrete space,dx and time steps
        append(velDir,'/',"data/info.dat");
        infofile = fopen(append(folderName,"data/info.dat"), "r");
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
        
            
            if mod(m,modfactor)==0
                %---PLot
                % fig=gcf
                % fig
                plot(coordX,coordY);

                %---Decorations
                title(['\phi(x) Time Evolution with Amplitude: ',stAmp,' and Velocity: ',stVel]) 
                xlabel('x')
                ylabel('\phi(x)') 
                grid on;
                % axis([lx rx 0.99 1.01]);
                axis([lx rx  -3 3]);
                %axis([-60 60 -2.1 2.1]);
                pbaspect([1 1 1]);
                pause(0.0001)

                %--Add frame to the flip book
                frameCounter=frameCounter+1;
                flipBook(frameCounter) = getframe(gcf);
                    
            end
        end

    
        %--Movie Recording
        mFolderName='Plots and movies/';
        graphName='phi-field evolution';
        fileName=append(mFolderName,velDir,'--',ampDir,'-',graphName);
        movieWriter = VideoWriter(fileName,'MPEG-4');
        movieWriter.FrameRate=30;
        open(movieWriter);
        writeVideo(movieWriter,flipBook);
        close(movieWriter)
        hold off;

    end
end
