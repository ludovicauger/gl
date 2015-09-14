SUBROUTINE OBJTRUNC(YDDIMV,PFILTRAW,KTRUNCOBJ)

!*** *OBJTRUNC*
 
!   Purpose.
!   --------
!      To calculate an objective truncation of the filter
!      defined in fltbgerr

!   Interface.
!   ----------

!      CALL OBJTRUNC(...)

!   Explicit arguments : 
!   --------------------           

!   Reference.
!   ----------

!   Author.
!   -------
!      Laure Raynaud

!   Modifications.
!   --------------
!      Original   09-
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------
 
USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMCST   , ONLY : RA, RPI
USE YOMJG    , ONLY : JB_STRUCT
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM),INTENT(INOUT) :: KTRUNCOBJ(YDDIMV%NFLEVL)
REAL(KIND=JPRB),INTENT(IN) :: PFILTRAW(0:JB_STRUCT%CONFIG%NSMAXT,YDDIMV%NFLEVL)
INTEGER(KIND=JPIM) :: JLEV,JN,JTRUNC,JTRUNCMAX

REAL(KIND=JPRB) :: ZFILT(0:JB_STRUCT%CONFIG%NSMAXT)
REAL(KIND=JPRB),ALLOCATABLE :: ZL(:)
REAL(KIND=JPRB) :: ZLFILTER, ZDIFF, ZDIFFMIN, ZDENO
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('OBJTRUNC',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVL=>YDDIMV%NFLEVL)

JTRUNCMAX=300
ALLOCATE(ZL(JTRUNCMAX))

DO JTRUNC=1,JTRUNCMAX
    ZDENO=0
    DO JN=0,JB_STRUCT%CONFIG%NSMAXT
      ZFILT(JN) = COS(0.5_JPRB*RPI*REAL(MIN(JN,JTRUNC),JPRB)/REAL(JTRUNC, &
          & JPRB))**2 
      ZDENO=ZDENO+JN*(JN+1)*ZFILT(JN)
    ENDDO
    ZL(JTRUNC)=SQRT(2*(RA**2)*(SUM (ZFILT(0:JB_STRUCT%CONFIG%NSMAXT)) /ZDENO))
ENDDO

DO JLEV=1,NFLEVL
  ZDIFFMIN=ZL(1)
  ZDENO=0
  DO JN=0,JB_STRUCT%CONFIG%NSMAXT
    ZDENO=ZDENO+JN*(JN+1)*PFILTRAW(JN,JLEV)
  ENDDO
  ZLFILTER=SQRT(2*(RA**2)*(SUM(PFILTRAW(0:JB_STRUCT%CONFIG%NSMAXT,JLEV)) / &
          &                ZDENO))
  
  DO JTRUNC=1,JTRUNCMAX
    ZDIFF=ABS(ZL(JTRUNC)-ZLFILTER)
    IF (ZDIFF<ZDIFFMIN) THEN
      ZDIFFMIN=ZDIFF
      KTRUNCOBJ(JLEV)=JTRUNC
    ENDIF
  ENDDO
ENDDO

DEALLOCATE(ZL)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('OBJTRUNC',1,ZHOOK_HANDLE)

END SUBROUTINE OBJTRUNC
