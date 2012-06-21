
!     ******************************************************************

      subroutine WINDS

!**** WINDS converts (u,v) to wind speed and direction

!     Ross Hoffman           ECMWF           91-08-09      IFS
!     SCCS keywords W, G: @(#)winds.for 1.3 1/16/92

!     PURPOSE

!     Calculates wind speed and direction from (u,v) components.

!**   INTERFACE

     &     (kN, pVelmin,
     &     pU, pV,
     &     pVEL, pDIR)

      integer kN
      real pVelmin, pU(kN), pV(kN), pVEL(kN), pDIR(kN)

!     kN        Number of data locations              (Input-Constant)
!     pVelmin   Minimum non-zero velocity magnitude   (Input-Constant)
!     pU        U-component wind (lowest layer)       (Input)
!     pV        V-component wind (lowest layer)       (Input)
!     pVEL      Wind speed                            (Output)
!     pDIR      Wind direction (rad)                  (Output)

!**   METHOD

!     Winds less than a minimum wind speed of pVelmin are treated
!     as exactly zero.

!**   EXTERNALS

!     None.

!**   REFERENCES

!     None.

!     ------------------------------------------------------------------

!**   1. Convert to speed and direction.

      do j = 1, kN
        pVEL(j) = sqrt(pU(j)**2 + pV(j)**2)
        if (pVEL(j) .ge. pVelmin) then
          pDIR(j) = atan2(-pU(j), -pV(j))
        else
          pVEL(j) = 0
          pDIR(j) = 0
        endif
      ENDDO

      return
      end


