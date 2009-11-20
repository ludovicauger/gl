      subroutine read_data(nx,ny,year,month,day,accu,pmod,pobs,mdv,
     &     delta)
      
c------------------------------------------------------------------------
c     to be filled by the use glkind, only: jpim,jprb
c     to be filled by the user
!     
!     nx         number of gridpoints in x-direction (longitude)
!     ny         number of gridpoints in y-direction (latitude)
!     year       data taken from which year (e.g. year='2007')
!     month      data taken from which month (e.g. month='03' for March)
!     day        data taken from which day (e.g. day='22')
!     accu       time resolution of the datasest (daily sums: accu=24)
!     pmod       precipitation field model (dimension(nx,ny))
!     pobs       precipitation field observations (dimension(nx,ny))
!     mdv        missing data value within the precipitation field      
c------------------------------------------------------------------------
      
      use glkind, only: jpim,jprb
      implicit none
      
!!!   data-variables
      integer(kind=jpim) i,j,nx,ny
      real(kind=jprb) pmod(nx,ny),pobs(nx,ny)
      real(kind=jprb) mdv,delta
      character year*4,month*2,day*2,accu*2

      stop '*** no data field input ***'
      
      return
      end
