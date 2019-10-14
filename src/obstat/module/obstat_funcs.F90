! Module for auxiliary functions
! Initial: 201004 Mohamed DAHOUI
!-----------------------------------------------------------

module  obstat_funcs

use globvar
use obsdata
use statsoft
use bufrcodes
use general

implicit none 

contains

subroutine utc_to_solartime(udate,utime,zlon,stime) 

integer, intent(in) :: utime, udate
integer, intent(out):: stime

integer             :: iyy, idd, ihh, imm, iss
integer             :: isolar_hour, isolar_min, isolar_day, isolar_year
integer             :: iyy1, iyy2, idays_per_yy

real, intent(in)    :: zlon
real :: hour_angle, eot, zb, iutc, itotsec, ifrac
real :: rpi=3.14159265358979

  ihh=utime/10000
  imm=mod(utime/100,100)
  iss=0

  itotsec=imm*60+iss
  ifrac=itotsec/3600
  iutc=ihh+ifrac

  hour_angle=15*(iutc-12)+zlon

  if ( hour_angle  <= -180) then
    hour_angle=hour_angle+360
  elseif ( hour_angle > 180) then
    hour_angle=hour_angle-360
  endif

  hour_angle=hour_angle/15.

  call date_year(udate, idays_per_yy)
  zb=360*(idays_per_yy-1)/365.242
  zb=zb*rpi/180.
  eot=0.258*cos(zb)-7.416*sin(zb)-3.648*cos(2*zb)-9.228*sin(2*zb)

  hour_angle=12+hour_angle
  isolar_hour=floor(hour_angle)
  if ( (hour_angle-isolar_hour) == 0. ) then
     isolar_min=60
  else
     isolar_min=int(60*(hour_angle-isolar_hour))
  endif
  isolar_min=isolar_min+int(eot)
  if ( isolar_min >= 60 ) then
     isolar_min=isolar_min-60
     isolar_hour=isolar_hour+1
  elseif ( isolar_min < 0 ) then
     isolar_min=60-isolar_min
     isolar_hour=isolar_hour-1
  endif
  if (isolar_hour .le. -1) isolar_hour=23
  if (isolar_hour .ge. 24) isolar_hour=0

 stime=int(isolar_hour)

end subroutine utc_to_solartime

subroutine date_year(yyyymmdd,date_yy)
integer, intent(in) :: yyyymmdd
integer, intent(out) :: date_yy
integer :: yyyy, mm, dd 
logical :: is_leap_year
integer :: days_since_beginning_of_the_year(13)=(/0,31, 59, 90, 120, 151, 181,212, 243, 273, 304, 334, 365/)

   yyyy=yyyymmdd/10000
   mm=mod(yyyymmdd/100,100) 
   dd=mod(yyyymmdd,100)

   is_leap_year=(mod(yyyy,400)==0 .or. (mod(yyyy,4) == 0 .and. mod(yyyy,100) /= 0))
   if ( mm <= 2) then
     date_yy=dd+days_since_beginning_of_the_year(mm)
   else
     if (is_leap_year) then
       date_yy=dd+days_since_beginning_of_the_year(mm)+1
     else
       date_yy=dd+days_since_beginning_of_the_year(mm)
     endif
   endif

end subroutine date_year

subroutine solar_elevation(udate,utime,zlon,zlat,zsun_elevation)

integer, intent(inout) :: utime, udate
real, intent(out)   :: zsun_elevation
integer             :: idays_per_yy
integer :: stime

real, intent(inout)    :: zlat, zlon
real :: hour_angle
real :: zsun_decl, zd
real :: rpi=3.14159265358979

  call utc_to_solartime(udate,utime,zlon,stime)

  hour_angle=15*(stime-12)

  call date_year(udate, idays_per_yy)

  !zd=(idays_per_yy-81)*360./365.
  !zd=asin(sind(23.45)*sind(zd))
  !zsun_decl=zd*180/rpi

  !zsun_elevation=asin(sind(zsun_decl)*sind(zlat)+cosd(zsun_decl)*&
  !      &cosd(zlat)*cosd(hour_angle))

  zd=(idays_per_yy-81)*360./365.
  zd=asin(sin(0.4092)*sin(zd*rpi/180.))

  zsun_elevation=asin(sin(zsun_decl)*sin(zlat*rpi/180.)+cos(zsun_decl)*&
        &cos(zlat*rpi/180)*cos(hour_angle*rpi/180.))
  zsun_elevation=zsun_elevation*180./rpi


end subroutine solar_elevation

end module obstat_funcs
