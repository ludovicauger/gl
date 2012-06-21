      SUBROUTINE DOLFIL(PTAUS,PDT,KSTEP,LDPRINT,PHW)

#ifdef DOC

!**** *OPTFIL* -  Computing DFI weights for Dolph-Chebyshev filter

!     Purpose :  Computes filtering weights used during
!     -------    digital filter initialization : Dolph-Chebyshev filter


!** Interface :
!   ----------
!              *CALL* *DOLFIL(..)*

!              Explicit arguments :
!              -------------------
!  Input :
! PTAUS   :  Period of stop-band edge (seconds)
! PDT     :  Time-step (seconds)
! KSTEP   :  Half-length of the filter
! LDPRINT :  Logical switch for messages
!  Output :
! PHW :  Impulse Response / Weights : PHW(i)= weight of x(i-1) i=1,2*KSTEP+1

!              Implicit arguments :  None
!              -------------------

!     Method : see reference
!     ------

!     Externals : FCHEBY
!     ---------

!     Reference :     Documentation of ARPEGE/ALADIN
!     ---------       Peter Lynch (1996)

!     Author :        D. Giard  *CNRM/GMAP/MOD*
!     ------

!     Modifications :
!     -------------
!        Original : 96-01-18
!----------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      REAL, EXTERNAL :: FCHEBY 
      REAL ZX(0:90),ZP(0:90)
      REAL PHW(181)
! Everything reset to 0.
      DO J=1,181
        PHW(J)= 0.
      ENDDO
      DO J=0,90
        ZX(J)= 0.
        ZP(J)= 0.
      ENDDO
! Constants
      ZPI= 2.*ASIN(1.)
      ZTETAS= ZPI*PDT/PTAUS
      ZL= REAL(2*KSTEP+1)
! Discretization of [0,pi/2]; computation of Chebyshev polynomials
      ZD= ZPI/ZL
      ZS= 1./COS(ZTETAS)
      DO J=0,KSTEP
        ZX(J)= REAL(J)*ZD
        ZP(J)= FCHEBY(ZS*COS(ZX(J)),2*KSTEP)
      ENDDO
      ZR= 2./ZP(0)
! Computing weights : forward then backward time-steps
      DO JN=0,KSTEP
        ZH= 1.
        DO J=1,KSTEP
          ZH= ZH + ZR*ZP(J)*COS(REAL(2*J)*ZX(JN))
        ENDDO
        PHW(KSTEP+1+JN)= ZH/ZL
      ENDDO
      DO JN=1,KSTEP
        PHW(KSTEP+1-JN)= PHW(KSTEP+1+JN)
      ENDDO
! Printings
      IF (LDPRINT) THEN
        WRITE(6,'('' Dolph-Chebyshev Filter '')')
        WRITE(6,'('' Stop-band period (h), Ripple ratio '',F8.3,F8.4)')
     &       PTAUS/3600.,ZR/2.
      ENDIF 

      RETURN
      END SUBROUTINE DOLFIL


