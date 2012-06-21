
!     ******************************************************************

      subroutine WINDSad

!**** WINDS converts (u,v) to wind speed and direction

!     Ross Hoffman           ECMWF           91-08-09      IFS
!     SCCS keywords W, G: @(#)winds.for 1.3 1/16/92

!     PURPOSE

!     Calculates wind speed and direction from (u,v) components.

!**   INTERFACE

     &     (kN, pVelmin,
     &     pU, pV,
     &     pU5, pV5,
     &     pVEL5, pDIR5,
     &     pVEL, pDIR)

      integer kN
      real pVelmin, pU(kN), pV(kN), pVEL(kN), pDIR(kN)
      real pU5(kN), pV5(kN), pVEL5(kN), pDIR5(kN)

!     kN        Number of data locations              (Input-Constant)
!     pVelmin   Minimum non-zero velocity magnitude   (Input-Constant)
!     pU        U-component wind (lowest layer)       (Input)
!     pV        V-component wind (lowest layer)       (Input)
!     pVEL      Wind speed                            (Output)
!     pDIR      Wind direction (rad)                  (Output)

!     Variables with a 5 suffix are the corresponding trajectory
!     variables.

!**   METHOD

!     Winds less than a minimum wind speed of pVelmin are treated
!     as exactly zero.

!**   EXTERNALS

!     None.

!**   REFERENCES

!     None.

!     ------------------------------------------------------------------

!**   1. Convert to speed and direction.

      do j = kN, 1,-1
        if (pVEL5(j) .ge. pVelmin) then
          pV(j) = pV(j) -(pU5(j)/pVEL5(j))*(pDIR(j)/pVEL5(j))
          pU(j) = pU(j) +(pV5(j)/pVEL5(j))*(pDIR(j)/pVEL5(j))
          pV(j) = pV(j) +(pV5(j)/pVEL5(j))*pVEL(j)
          pU(j) = pU(j) +(pU5(j)/pVEL5(j))*pVEL(j)
        else
          pVEL(j) = 0
          pDIR(j) = 0
        endif
      ENDDO
      return
      end


