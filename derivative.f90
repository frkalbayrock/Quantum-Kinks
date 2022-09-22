subroutine derivative(j,t,f,dfdx)

!This subroutine calculates the first derivative of a function.
!It uses first order centered finite difference scheme
!for non-boundary points
!and one-sided derivatives with stencil +-(0,1,2) for boundaries.
!!{
    !!j=space coordinate, 
    !!t=time coordinate, -->in the code; t=0 present time and t=1 +1 time step
    !!f=field,
    !!dfdx=derivative of the field w.r.t. space coordinate. 
!!}  
  
implicit none
include 'parameters.inc'
double precision , dimension(lx:rx,0:1) :: f
double precision , dimension(lx:rx,0:1), intent(inout) :: dfdx
integer, intent(in) :: j,t
integer :: mltp         !Multipler +1,-1 depending on which boundary we are at. lx->-1 and vice versa.

!Derivative at away from the boundaries of the lattice
    if(j.le.rx-1.AND.j.ge.lx+1) then
      dfdx(j,t) = ( f(j+1,t) - f(j-1,t) )/(2.*dx)
    endif

!One-sided derivatives close to boundary -
!Only first order so only need to consider the lx and rx points.

    !Select the multiplier according to j: (-)ve j => -1 mltp and vice versa.  
    if(j.lt.0) mltp=-1.
    if(j.gt.0) mltp=+1.

    if(j.eq.lx.OR.j.eq.rx) then
        dfdx(j,t) = dfloat(mltp)*( 3*f(j,t) - 4*f(j-1*mltp,t) + f(j-2*mltp,t) )/(2.*dx)
    endif
return 
end