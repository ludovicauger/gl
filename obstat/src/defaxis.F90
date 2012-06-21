subroutine defaxis(xmin,xmax,xint,xunit)

   ! given min and max of a dataset, find nice values for min,max & interval.

implicit none
real,intent(inout) :: xmin,xmax
real,intent(out) :: xint,xunit
real, parameter :: epsilon=1.e-6   ! smallest interval diameter allowed
real zlog,zamp

if (abs(xmin-xmax)<epsilon) xmax=xmin+epsilon
if (xmin>xmax) call abor1('Error defaxis: min greater than max')

    ! Enlarge bounds to nice numbers:
    !  If bounds of same sign and diff is larger than their average, 
    !    round them off using order of magnitude of their average.
    !  Otherwise, round off using order of mag of their difference.

if ((xmax*xmin>0).and.(abs(xmax-xmin)>abs(xmax+xmin)/2.)) then
  zlog=float(int(log10(abs(xmin+xmax)/2.) ))
  xunit=10.**(zlog)
else
  zamp=abs(xmax-xmin)
  zlog=float(int(log10(zamp)))
  xunit=10.**(zlog)
endif
if (xmin>0.) xmin=xunit*(int(xmin/xunit)-0)
if (xmin<0.) xmin=xunit*(int(xmin/xunit)-1)
if (xmax>0.) xmax=xunit*(int(xmax/xunit)+1)
if (xmax<0.) xmax=xunit*(int(xmax/xunit)+0)

   ! Set interval to a nice value:
   ! One fifth of interval if same sign, One tenth otherwise.

if (xmin*xmax>=0.) then
  xint=abs(xmax-xmin)/5.
else
  xint=abs(xmax-xmin)/10.
endif

! To have enough space to write the tick label
if (xmin < -999.) xint=xint*5./4.

return
end


