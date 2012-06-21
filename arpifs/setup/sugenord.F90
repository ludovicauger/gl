SUBROUTINE SUGENORD(KSTTYP,KFPRGP,PSTRET,PMUCEN,PLOCEN,&
                    &PSINLAT,PSINLAM,PCOSLAM,PFPNORX,PFPNORY)
!-----------------------------------------------------------------------
#ifdef DOC
!**** *SUGENORD*  - INITIALIZE DIRECTION OF GEOGRAPHICAL NORTH

!     PURPOSE.
!     --------
!        COMPUTES THE ROTATION MATRIX TO FIND THE GEOGRAPHICAL NORTH, 
!        FROM GRID POINTS ON A TRANSFORMED SHERE.

!**   INTERFACE. *CALL* *SUGENORD*
!     ----------
!        EXPLICIT ARGUMENTS :
!        ------------------
!         KSTTYP           : type of transformation (1 : no rotation ; 2 : rotation) 
!         KFPRGP           : number of points 
!         PSTRET           : stretching factor
!         PMUCEN           : sine of geographical latitude of pole of interest
!         PLOCEN           : geographical longitude of pole of interest
!         PSINLAT          : sine of pseudo-latitude of points
!         PSINLAM, PCOSLAM : sine and cosine of pseudo-longitudes of points
!         PFPNORX          : rotation matrix (sin(alfa))        
!         PFPNORY          : rotation matrix (cos(alfa))       

!        IMPLICIT ARGUMENTS   : none
!        ------------------

!     EXTERNALS.  None
!     ----------
!     AUTHOR.    VINCENT CASSE, RYAD EL KHATIB *METEO-FRANCE*
!     -------
!     MODIFICATIONS.
!     --------------
!        970304 ORIGINAL from previous SUFPG
#endif
!-----------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE


INTEGER_M, INTENT(IN) :: KSTTYP, KFPRGP
REAL_B, INTENT(IN)    :: PSTRET, PMUCEN, PLOCEN
REAL_B, INTENT(IN)    :: PSINLAT(KFPRGP)
REAL_B, INTENT(IN)    :: PSINLAM(KFPRGP), PCOSLAM(KFPRGP)
REAL_B, INTENT(OUT)   :: PFPNORX(KFPRGP), PFPNORY(KFPRGP)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J

!     LOCAL REAL SCALARS
REAL_B :: ZD, ZL2C, ZLA, ZLAP, ZLB, ZLC, ZLC2M1, ZLC2P1,&
          &ZLCDELA, ZLCLAC, ZLCLAP, ZLCLOC, ZLCLOP, &
          &ZLD, ZLSDELA, ZLSLAC, ZLSLAP, ZLSLOC, ZLSLOP, &
          &ZLXX, ZX, ZY


!-----------------------------------------------------------------------

!*       1. COMPUTE ROTATION
!           ----------------

IF (KSTTYP == 1) THEN
  DO J = 1, KFPRGP
    PFPNORX(J) = _ZERO_
    PFPNORY(J) = _ONE_
  ENDDO
ELSEIF(KSTTYP == 2) THEN
  ZLC    = PSTRET
  ZL2C   = _TWO_ * PSTRET
  ZLC2P1 = PSTRET * PSTRET + _ONE_
  ZLC2M1 = PSTRET * PSTRET - _ONE_
  ZLSLAP = PMUCEN
  ZLCLAP = SQRT(_ONE_ - ZLSLAP*ZLSLAP)
  DO J = 1, KFPRGP
    ZLSLAC = PSINLAT(J)
    ZLA    = ZLC2P1 + ZLC2M1 * ZLSLAC
    ZLB    = ZLC2M1 + ZLC2P1 * ZLSLAC
    ZLCLAC = SQRT(_ONE_ - ZLSLAC* ZLSLAC)
    ZLSLOC = PSINLAM(J)
    ZLCLOC = PCOSLAM(J)
    ZLXX   = ZL2C*ZLCLAP*ZLCLAC*ZLCLOC + ZLB*ZLSLAP
    IF (ABS(ZLXX)  >=  ABS(ZLA)) THEN
      ZLAP = ZLC2P1 + ZLC2M1 * ZLSLAP
      ZLD  = - ZL2C * ZLCLAP / (ZLAP * ZLCLAC)
      ZLSLOP = SIN(PLOCEN)
      ZLCLOP = COS(PLOCEN)
      PFPNORX(J) = - ZLD * (ZLSLOC*ZLCLOP-ZLCLOC*ZLSLOP)
      PFPNORY(J) = ZLD * (ZLCLOC*ZLCLOP+ZLSLOC*ZLSLOP)
    ELSE
      ZLD = _ONE_ / SQRT(ZLA*ZLA-ZLXX*ZLXX)
      PFPNORX(J) = - ZLCLAP * ZLSLOC * ZLA * ZLD
      PFPNORY(J) = (ZL2C*ZLSLAP*ZLCLAC-ZLB*ZLCLAP*ZLCLOC)*ZLD
    ENDIF
  ENDDO
ELSEIF(KSTTYP == 3) THEN
!       Computation with respect to a given reference (real or pseudo-geography) 
  ZLSLAP = PMUCEN
  ZLCLAP = SQRT(_ONE_ - ZLSLAP*ZLSLAP)
  ZLSLOP = SIN(PLOCEN)
  ZLCLOP = COS(PLOCEN)
  DO J = 1, KFPRGP
    ZLSLOC = PSINLAM(J)
    ZLCLOC = PCOSLAM(J)
    ZLSLAC = PSINLAT(J)
    ZLCLAC = SQRT(_ONE_ - ZLSLAC* ZLSLAC)
    ZLSDELA = ZLSLOC*ZLCLOP-ZLCLOC*ZLSLOP
    ZLCDELA = ZLCLOC*ZLCLOP+ZLSLOC*ZLSLOP
    ZX = ZLSLAC*ZLCLAP - ZLCLAC*ZLSLAP*ZLCDELA
    ZY = ZLCLAC*ZLSDELA
    ZD=_ONE_ / SQRT(ZX*ZX + ZY*ZY)
    PFPNORX(J) = ZLCLAP*ZLSDELA*ZD
    PFPNORY(J) = (ZLSLAP*ZLCLAC - ZLSLAC*ZLCLAP*ZLCDELA)*ZD
  ENDDO
ENDIF

!-----------------------------------------------------------------------
RETURN
END SUBROUTINE SUGENORD



