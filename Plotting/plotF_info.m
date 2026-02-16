function  a = plotF_info()

%Get info about left-right ends of discrete space,dx,time steps,dt,number of snapshots
infofile = fopen("../data/info.dat", "r");
a = fscanf(infofile,'%f',6);
% lx_unitless=a(1);
% rx_unitless=a(2);
% dx=a(3);
% time_steps  = a(4);
% dt=a(5);
% nsnaps=a(6);
end