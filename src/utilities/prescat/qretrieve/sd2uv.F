

      subroutine sd2uv(s,d,u,v)

!      Convert wind speed and direction into wind components.

!      input:
!        s  ............ wind speed,
!        d  ............ wind direction in degrees,
!                    clockwise with respect to the North,
!      output:
!        u  ............ zonal component,
!        v  ............ meridional component.

      real, parameter :: rpi=3.1415926535
      real, parameter :: deg2rad=rpi/180.

      real, intent(in)  :: s,d
      real, intent(out) :: u,v

      theta=(270.-d)*deg2rad
      u=s*cos(theta)
      v=s*sin(theta)

      end
