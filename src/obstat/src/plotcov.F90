subroutine plotcov(js,xdim,ydim,ctypar,cpif,lpublish,ldairs,ldiasi,ldplotbias)

   ! Generate an autocovariance plot for stat no.js
   ! In a Magics page of size (xdim,ydim)

   ! Modifications
   !  20080215 P. Poli       Add support for IASI

use globvar
use general
use obsdata
use statsoft
use bufrcodes
implicit none

integer, intent(in) :: js       ! index of soft stat to plot
character (len=*), intent(in) :: ctypar,cpif  !plot title strings summarizing 
                                ! (type,area) and (param,instr,flagselector)
real, intent(in) :: xdim,ydim   ! dimension of allocated plot page
logical, intent(in) :: lpublish ! alters plot for publishing
logical, intent(in) :: ldairs   ! airs data
logical, intent(in) :: ldiasi   ! iasi data
logical, intent(in) :: ldplotbias ! plot bias curves

real, allocatable :: zvalx(:),zvaly(:)

real, parameter :: yamtit=0.2       ! amount of y space used for title
real, parameter :: yamsub=0.2       ! amount of y space used for subtitles
real, parameter :: zgap=0.08      ! amount of x & y space used as margin
                                  ! for axes
real xmin,xmax,xint,ymin,ymax,ymax2,yint             ! min,max,interval for axes
integer idxitm                    ! item index in cobit
logical loddbin   ! true if number of bins is odd
character (len=80) :: cbuf       ! buffer string for subtitles

integer jitm,jbin,ibin
real zpop,zpop2,zlo,xsubdim,zzz

print*,'plotautocovariance is not implemented yet.'

return
end

 
