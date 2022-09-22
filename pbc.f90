subroutine pbc(j,nnl,nnr)

!This subroutine attaches the lattice's left and right ends 
!for periodic boundary conditions. 

implicit none
include 'parameters.inc'
integer j,nnr,nnl

!~~~~~Periodic B.C.'s
nnl = j-1 !<-- nearest neighbour on the left
nnr = j+1 !<-- nearest neighbour on the right

if (nnl .lt. lx) nnl = rx

if (nnr .gt. rx) nnr = lx
!~~~~~

return
end