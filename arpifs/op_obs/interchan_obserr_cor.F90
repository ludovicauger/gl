!OPTIONS NODEBUG
SUBROUTINE INTERCHAN_OBSERR_COR(KOBS,KSENSOR,KLEN,KCHANS,KDSTATS,PDEPAR)

!**** *INTERCHAN_OBSERR_COR* - 

!     A. COLLARD              ECMWF          13/04/05

!     PURPOSE
!     -------

!     Pre-multiply the standard-deviation normalised departures PDEPAR
!     by the inverse of the observation channel error correlation matrix.
!     

!**   INTERFACE
!     ---------
!     *CALL* *INTERCHAN_OBSERR_COR(KOBS,KSENSOR,KLEN,PDEPAR)
!
!     WHERE KOBS     = Variable Index (for LIC_OBSERR_COR)
!           KSENSOR  = Sensor Index (for LIC_OBSERR_COR_RAD1C)
!           KLEN     = Number of data in report
!           KCHANS   = Channel numbers
!           KDSTATS  = Datum status
!           PDEPAR   = On input, departures normalised by std. dev. of 
!                      obs error.  On output this is pre-multiplied by
!                      the inverse of the observation error correlation matrix.
!        INTERCHAN_OBSERR_COR is called from HJO

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------
!**   MODIFICATIONS
!     -------------
!     A. Collard      13/04/05 : Original version
!     C. Lupu         19/11/14 : Updates to sensors and platform lists from rttov_consts
!  -----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMANCS  , ONLY : RMDI 
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULERR
USE YOMCOCTP , ONLY : NSATEM 
USE YOMCOSJO , ONLY : NVAR_RAD, RIC_OERRCOR_RAD1C, NIC_OERRCOR_CHANS
USE RTTOV_CONST, ONLY : INST_ID_AIRS

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENSOR
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN
INTEGER(KIND=JPIM),INTENT(IN)    :: KCHANS(KLEN)
INTEGER(KIND=JPIM),INTENT(IN)    :: KDSTATS(KLEN)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDEPAR(KLEN)

INTEGER(KIND=JPIM), PARAMETER:: IMXNUMCHANS = 200

INTEGER(KIND=JPIM)           :: I, J
INTEGER(KIND=JPIM)           :: INSTA, IDSTA(4)
INTEGER(KIND=JPIM)           :: INUMCHANUSED
INTEGER(KIND=JPIM)           :: ICHANS(IMXNUMCHANS)
REAL(KIND=JPRB)              :: ZHOOK_HANDLE
REAL(KIND=JPRB)              :: ZDEPAR_IN(IMXNUMCHANS)
REAL(KIND=JPRB), ALLOCATABLE :: ZDEPAR_OUT(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZRR(:,:)
LOGICAL                      :: LLINMASK(KLEN)

#include "abor1.intfb.h"
#include "cholesky.intfb.h"
#include "ngedsta.intfb.h"

!     ------------------------------------------------------------------


!           1.0.1 Preset
IF (LHOOK) CALL DR_HOOK('INTERCHAN_OBSERR_COR',0,ZHOOK_HANDLE)

! Determine number of non-missing active and not-passive departures 
! with obs error correlations

INUMCHANUSED = 0
LLINMASK = .FALSE.
DO I = 1, KLEN
  CALL NGEDSTA(KDSTATS(I),INSTA,IDSTA)         
  IF( PDEPAR(I) /= RMDI .AND. NIC_OERRCOR_CHANS(KSENSOR,KCHANS(I)) > 0 &
   & .AND. IDSTA(1) == 1 .AND. IDSTA(2) == 0 )THEN
    IF( INUMCHANUSED < IMXNUMCHANS ) THEN
      INUMCHANUSED = INUMCHANUSED + 1
      ICHANS(INUMCHANUSED) = KCHANS(I)
      ZDEPAR_IN(INUMCHANUSED) = PDEPAR(I)
      LLINMASK(I) = .TRUE.
    ELSE

      ! The routine should work with more channels (increase IMXNUMCHANS) but is 
      ! probably inefficient for too many channels. So, let it abort if too 
      ! many channels are requested.

      WRITE(NULERR,*) 'Too many channels with error correlations for ',&
         KOBS, KSENSOR
      CALL ABOR1('  INTERCHAN_OBSERR_COR: Bad number of channels')
    ENDIF 
  ENDIF
END DO

IF(INUMCHANUSED == 0) THEN
  IF (LHOOK) CALL DR_HOOK('INTERCHAN_OBSERR_COR',1,ZHOOK_HANDLE)
  RETURN
ENDIF

   ! Allocate required arrays

ALLOCATE(ZRR(INUMCHANUSED,INUMCHANUSED))
ALLOCATE(ZDEPAR_OUT(INUMCHANUSED))

! Get error correlations from matrix read earlier

DO I = 1, INUMCHANUSED
  DO J = 1, INUMCHANUSED
    ZRR(I,J) = RIC_OERRCOR_RAD1C(&
     &              NIC_OERRCOR_CHANS(KSENSOR,ICHANS(I)),&
     &              NIC_OERRCOR_CHANS(KSENSOR,ICHANS(J)),&
     &              KSENSOR)
  ENDDO
ENDDO

! Call CHOLESKY routine to calculate ZRR^{-1}.PDEPAR
CALL CHOLESKY ("solve",       & ! in
 &   ZRR(:,:),                & ! in
 &   ZDEPAR_IN(1:INUMCHANUSED),  & ! in
 &   INUMCHANUSED,               & ! in
 &   ZDEPAR_OUT(:))                ! out

PDEPAR(:)=UNPACK(ZDEPAR_OUT(:),LLINMASK,PDEPAR(:))

DEALLOCATE(ZRR)
DEALLOCATE(ZDEPAR_OUT)

IF (LHOOK) CALL DR_HOOK('INTERCHAN_OBSERR_COR',1,ZHOOK_HANDLE)
END SUBROUTINE INTERCHAN_OBSERR_COR




