      subroutine uv2sd(pu,pv,pspeed,pdirec)

!     Convert wind components into wind speed and direction.

!     input:
!       u  ............ zonal component,
!       v  ............ meridional component,
!     output:
!       s  ............ wind speed,
!       d  ............ wind direction in degrees,
!         clockwise with respect to the North.

      real, parameter :: rpi=3.1415926535
      real, parameter :: rad2deg=180./rpi

      real, intent(in)  :: pu,pv
      real, intent(out) :: pspeed,pdirec

      pspeed=sqrt(pu*pu+pv*pv)

! Find direction in normal coordinate system terms.

      if (pu.eq.0.) then
        if (pv.ge.0.) then
          ztheta=rpi/2.
        else
          ztheta=-rpi/2.
        endif
      else
        ztheta=atan(pv/pu)
        if (pu.lt.0.) ztheta=ztheta+rpi
      endif

! Convert to 'clockwise with respect to the North' 

      pdirec=mod(630.-ztheta*rad2deg,360.)

      end

