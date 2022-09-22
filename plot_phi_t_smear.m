clear all 

%------Initialize------%
    fileamp = fopen("data/phi.dat", "r");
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

%--- Animate the Time Evolution ---%
n_time_average=50;    %How many steps will be averaged for smearing?
for m=1:(time_steps/n_time_average)

    %---Time Smear---%

    %Initialize the array to store each 
    %n_time_average (tane) time steps of the whole lattice
    %Columns are for different time steps
    %Rows are for the lattice points
    % i.e. [coordY_not] = 2000x10 (if n_time average=10)
    coordY_not=zeros(size,n_time_average); 
    
    if mod(time_steps,n_time_average)==0

        %Read n_time_average (tane) time steps of the whole lattice
        for i=1:n_time_average
            coordY_not(:,i) = fscanf(fileamp,'%f', size);
        end
        
        %We need average of a particular lattice point over 
        %n_time_averages (tane) time steps
        %We do this for the whole lattice points one-by-one
        %"2" in the below command is to calculate the mean of the "rows" - matlab thing.
        coordY = mean(coordY_not,2); 

        %if mod(m,40)==0
            plot(coordX,coordY);
            title('Field Configuration of \phi(x) Time Evolution') 
            xlabel('x')
            ylabel('\phi(x)') 
            grid on;
            axis([lx rx -2 2]);
            %axis([-60 60 -2.1 2.1]);
            pbaspect([1 1 1]);
            pause(0.0001)
        %end
    else
        fprintf('Enter the number of steps to be averaged so that it is divisible by the total time steps.\n')
        break;
    end   
end

         


   