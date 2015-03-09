SUBROUTINE ICESTATENEMO(KSTGLO,KIDIA,KFDIA,PTHKICE,PSNTICE,PALBICE,PTEMPSEA,PTEMPICE)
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
!
!     -----------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM,  JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMMCC   , ONLY : YRMCC

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(in) :: KSTGLO, KIDIA, KFDIA
REAL(KIND=JPRB),INTENT(INOUT), DIMENSION(KIDIA:KFDIA), OPTIONAL :: PTHKICE
REAL(KIND=JPRB),INTENT(INOUT), DIMENSION(KIDIA:KFDIA), OPTIONAL :: PSNTICE
REAL(KIND=JPRB),INTENT(INOUT), DIMENSION(KIDIA:KFDIA), OPTIONAL :: PALBICE
REAL(KIND=JPRB),INTENT(INOUT), DIMENSION(KIDIA:KFDIA), OPTIONAL :: PTEMPSEA
REAL(KIND=JPRB),INTENT(INOUT), DIMENSION(KIDIA:KFDIA), OPTIONAL :: PTEMPICE
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: IST,IEND

!     -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ICESTATENEMO',0,ZHOOK_HANDLE)
ASSOCIATE(ALBICE=>YRMCC%ALBICE, LCOUPSIM=>YRMCC%LCOUPSIM, &
 & LNEMOCOUP=>YRMCC%LNEMOCOUP, SNTICE=>YRMCC%SNTICE, TEMPICE=>YRMCC%TEMPICE, &
 & TEMPSEA=>YRMCC%TEMPSEA, THKICE=>YRMCC%THKICE)

IF ((.NOT.LCOUPSIM).OR.LNEMOCOUP) THEN

   IST  = KSTGLO - 1 + KIDIA
   IEND = KSTGLO - 1 + KFDIA

   IF (PRESENT(PTHKICE)) PTHKICE(:) = THKICE(IST:IEND)
   IF (PRESENT(PSNTICE)) PSNTICE(:) = SNTICE(IST:IEND)
   IF (PRESENT(PALBICE)) PALBICE(:) = ALBICE(IST:IEND)
   IF (PRESENT(PTEMPSEA)) PTEMPSEA(:) = TEMPSEA(IST:IEND)
   IF (PRESENT(PTEMPICE)) PTEMPICE(:) = TEMPICE(IST:IEND)

ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ICESTATENEMO',1,ZHOOK_HANDLE)

END SUBROUTINE ICESTATENEMO
