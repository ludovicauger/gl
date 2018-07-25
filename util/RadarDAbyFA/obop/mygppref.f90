SUBROUTINE MYGPPREF(KFLEV,PVAH,PVBH,PALPH,PRESH,PRESF)

!**** *GPPREF* - Computes full level pressure

!     Purpose.
!     --------
!           Computes pressures at half and full model levels.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!                                PHk*ln(PHk) - PHk-1*ln(PHk-1)
!     Full level P: ln(PFk) = [ ------------------------------- - 1. ]
!                                        PHk - PHk-1

!     which simplifies to:  PFk = Pk+1/2 * exp(-ALPHA)

!     In case of NDLNPR=1 it becomes even simpler (no need of LAPRXP any
!     more in principle !) :
!                           PFk = Pk+1/2 * (1.-ALPHA) except at the top
!     level :
!                           PF1 = P1.5 / (2+Cv/R)

!     ------------------------------------------------------------------

use mod_kons, only: jpim, jprb, RD, RCVD, TOPPRES, NDLNPR, LAPRXPK 

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=jpim),INTENT(IN)    :: KFLEV 
REAL(KIND=jprb)                  :: PVAH(0:KFLEV) ! Argument NOT used
REAL(KIND=jprb)                  :: PVBH(0:KFLEV) ! Argument NOT used
REAL(KIND=jprb)   ,INTENT(IN)    :: PALPH(KFLEV) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PRESH(0:KFLEV) 
REAL(KIND=jprb)   ,INTENT(OUT)   :: PRESF(KFLEV) 

!     ------------------------------------------------------------------

INTEGER(KIND=jpim) :: IFIRST, JLEV, JLON
REAL(KIND=jprb) :: ZMUL

!     ------------------------------------------------------------------




!*       1.    Level to begin normal computations
!              ----------------------------------

! This is introduced to allow the use of GPPREF without the implicit
! assumption that the top level input for pressure is 0 hPa.
! This restriction is only necessary in the case of use of NDLNPR=1.

IF (NDLNPR == 1) THEN
  IF(PRESH(0) <= TOPPRES)THEN
    IFIRST=2
  ELSE
    IFIRST=1
      IF(PRESH(0) <= TOPPRES)THEN
        IFIRST=2
      ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       2.    COMPUTES FULL LEVEL PRESSURES.
!              ------------------------------

IF (NDLNPR == 0) THEN
  IF (LAPRXPK) THEN
    DO JLEV=1,KFLEV
        PRESF(JLEV)=(PRESH(JLEV-1)+PRESH(JLEV))*0.5_jprb
    ENDDO
  ELSE
    DO JLEV=1,KFLEV
        PRESF(JLEV)=EXP(-PALPH(JLEV))*PRESH(JLEV)
    ENDDO
  ENDIF
ELSEIF (NDLNPR == 1) THEN
  DO JLEV=IFIRST,KFLEV
      PRESF(JLEV)=(1.0_jprb-PALPH(JLEV))*PRESH(JLEV)
  ENDDO
  ZMUL=1.0_jprb/(2.0_jprb+RCVD/RD)
  DO JLEV=1,IFIRST-1
      PRESF(JLEV)=PRESH(JLEV)*ZMUL
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END SUBROUTINE MYGPPREF
