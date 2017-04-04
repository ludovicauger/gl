SUBROUTINE ICESTATENEMO(YDMCC,KSTGLO,KIDIA,KFDIA,PTHKICE,PSNTICE,PALBICE,PTEMPSEA,PTEMPICE)
!
!**** *ICESTATENEMO*  - Retrieve the thickness of the sea ice and the snow layer on top.
!
!     Purpose.
!     --------
!       Retrieve the thickness of the sea ice and the snow layer on top.
!       This data is used to compute the conductivity of the skin layer in the surcace energy balance model.
!
!**   Interface.
!     ----------
!       *CALL*  *ICESTATENEMO(KSTCLO,KIDIA,KFDIA,PTHKICE,PSNTICE)
!
!     Input:
!     -----
!
!     Output:
!     ------
!
!     Method:
!     ------
!       
!     Externals:
!     ---------
!
!     Reference:
!     ---------
!
!     Author:
!     -------
!       C. A. Severijns, KNMI, 7-Jul-2008 (for ECEARTH-R1)
!
!     Modifications.
!     --------------
!     Linus Magnusson, Added to IFS
!     F. Vana  05-Mar-2015  Support for single precision
!
!     -----------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM,  JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMMCC   , ONLY : TMCC

IMPLICIT NONE

TYPE(TMCC)         ,INTENT(INOUT):: YDMCC
INTEGER(KIND=JPIM), INTENT(IN) :: KSTGLO, KIDIA, KFDIA
REAL(KIND=JPRB),INTENT(INOUT), DIMENSION(KIDIA:KFDIA), OPTIONAL :: PTHKICE
REAL(KIND=JPRB),INTENT(INOUT), DIMENSION(KIDIA:KFDIA), OPTIONAL :: PSNTICE
REAL(KIND=JPRB),INTENT(INOUT), DIMENSION(KIDIA:KFDIA), OPTIONAL :: PALBICE
REAL(KIND=JPRB),INTENT(INOUT), DIMENSION(KIDIA:KFDIA), OPTIONAL :: PTEMPSEA
REAL(KIND=JPRB),INTENT(INOUT), DIMENSION(KIDIA:KFDIA), OPTIONAL :: PTEMPICE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: IST,IEND

!     -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ICESTATENEMO',0,ZHOOK_HANDLE)
ASSOCIATE(ALBICE=>YDMCC%ALBICE, LCOUPSIM=>YDMCC%LCOUPSIM, &
 & LNEMOCOUP=>YDMCC%LNEMOCOUP, SNTICE=>YDMCC%SNTICE, TEMPICE=>YDMCC%TEMPICE, &
 & TEMPSEA=>YDMCC%TEMPSEA, THKICE=>YDMCC%THKICE)
IF ((.NOT.LCOUPSIM).OR.LNEMOCOUP) THEN

   IST  = KSTGLO - 1 + KIDIA
   IEND = KSTGLO - 1 + KFDIA

   IF (PRESENT(PTHKICE)) PTHKICE(:) = REAL(THKICE(IST:IEND),JPRB)
   IF (PRESENT(PSNTICE)) PSNTICE(:) = REAL(SNTICE(IST:IEND),JPRB)
   IF (PRESENT(PALBICE)) PALBICE(:) = REAL(ALBICE(IST:IEND),JPRB)
   IF (PRESENT(PTEMPSEA)) PTEMPSEA(:) = REAL(TEMPSEA(IST:IEND),JPRB)
   IF (PRESENT(PTEMPICE)) PTEMPICE(:) = REAL(TEMPICE(IST:IEND),JPRB)

ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ICESTATENEMO',1,ZHOOK_HANDLE)

END SUBROUTINE ICESTATENEMO
