# Put compiler command in FC

# FC=gfortran
  FC=mpifort
# Put compile time options in FFLAGS

# FLAGS = -O3 -Wall -g -mcmodel=large
  FLAGS = -Ofast -Wall #-fno-automatic #-real-size 64 -->-fno-auto: bu array limitini artiriyor ama sublarda local variable'larda deallocation yapmiyor nedense

OBJ = \
zeroKinkModule.o\
fitPack_subs.o\
findKinks.o\
derivative.o \
encaps.o \
eig.o \
ic.o	\
omegaIC.o \
fieldHalfEuler.o \
fieldLeap.o \
fieldFlux.o \
energy.o \
pbc.o \
photonkinkMain.o \

# kinkSpotter.o\
# kinkSpotter2.o\
# zeros.o \

# Program name
PROGRAM = photonkink.out

# Default make command is all
all: $(PROGRAM) 

# Create the program executable
$(PROGRAM): $(OBJ) 
	$(FC) -o  $@ $^ 
	rm *.o

# Object files (.o) are generated when .f90 files are compiled
%.o: %.f90
	$(FC) $(FLAGS) -c $*.f90

# Clean all the junk
clean:
	rm: -f *.o *.dvi *.aux *.log core.* *~

# In this file, FC, FFLAGS, and PROGRAM are macros (variables) that can be used 
# throughout the file. If we just type make in the terminal, the command all in 
# this file be executed. $(PROGRAM) in all command is it's dependency and this 
# will cause $(PROGRAM) command to execute which, in turn, depends on the 
# object files $(OBJ). $(PROGRAM) commands is then executed. But $(OBJ) again 
# have dependencies on %.f files to be generated. So then the %.o command is 
# executed. Flag -c says to generate the object file, the -o $@ says to put 
# output of the compilation in the file named on the left side of the :, $< is 
# the first term in the dependency list. $@ and $^ are left and right sides of 
#
