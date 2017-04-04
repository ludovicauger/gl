SUBROUTINE CPQTUV ( YDECLDP,YGFL,KPROMA, KSTART, KPROF, KFLEV, PDT,&
 !  Variables 2D Input
 & PUT9 ,PVT9 ,PTT9 ,PGFL ,&
 !  Variables 2D In/Out
 & PUT1 ,PVT1 ,PTT1 ,PGFLT1 )  

!     ------------------------------------------------------------------
!     Update wind, temperature and GFL variables.
!     ------------------------------------------------------------------

!     INPUTS
!     ------
!       KPROMA : Horizontal dimension
!       KSTART : Start point
!       KPROF  : End point
!       KFLEV  : Number of levels
!       PDT    : Timestep for physics
!       PUT9   : t-dt U-wind.
!       PVT9   : t-dt V-wind.
!       PTT9   : t-dt temperature.
!       PGFL   : t-dt GFL variables. 

!     INPUT/OUTPUT
!     ------------
!       PUT1   : t+dt U-wind.
!       PVT1   : t+dt V-wind.
!       PTT1   : t+dt temperature.
!       PGFLT1 : t+dt GFL variables.

!     OUTPUTS
!     -------
!  ------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL , ONLY : TYPE_GFLD
USE YOECLDP  , ONLY : TECLDP

!  ------------------------------------------------------------

IMPLICIT NONE

TYPE(TECLDP)      ,INTENT(INOUT) :: YDECLDP
TYPE(TYPE_GFLD)   ,INTENT(INOUT) :: YGFL
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(KPROMA,KFLEV,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(KPROMA,KFLEV,YGFL%NDIM1) 

!  ------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF, JGFL
REAL(KIND=JPRB) :: ZLITOT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!  ------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPQTUV',0,ZHOOK_HANDLE)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, NUMFLDS=>YGFL%NUMFLDS, &
 & YA=>YGFL%YA, YCOMP=>YGFL%YCOMP, YI=>YGFL%YI, YL=>YGFL%YL, YR=>YGFL%YR, &
 & YS=>YGFL%YS, &
 & RAMIN=>YDECLDP%RAMIN, RLMIN=>YDECLDP%RLMIN)
!  ------------------------------------------------------------

!*     1.    TIME STEPPING
!            -------------


DO JLEV = 1, KFLEV
  DO JROF = KSTART, KPROF
    PUT1(JROF,JLEV) = PUT9(JROF,JLEV) + PDT * PUT1(JROF,JLEV)
    PVT1(JROF,JLEV) = PVT9(JROF,JLEV) + PDT * PVT1(JROF,JLEV)
    PTT1(JROF,JLEV) = PTT9(JROF,JLEV) + PDT * PTT1(JROF,JLEV)
  ENDDO
ENDDO

DO JGFL=1,NUMFLDS
  IF(YCOMP(JGFL)%LT1) THEN
    DO JLEV = 1, KFLEV
      DO JROF = KSTART, KPROF
        PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1) = PGFL(JROF,JLEV,YCOMP(JGFL)%MP9_PH) +&
         & PDT * PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1)  
      ENDDO
    ENDDO
  ENDIF
ENDDO

!---------------------------------------------------------------------------
! Checking and Correction of negative values for the cloud variables
! Corrections have been moved from SLTEND to CPQTUV
! The current correction are non conservative in term of total water content
!---------------------------------------------------------------------------
! The LNEG attribute could be used to have a more general loop for all GFL.
! But we would need one more attribute to fix the value of RMIN
!---------------------------------------------------------------------------

  DO JLEV=1,KFLEV
    DO JROF=KSTART, KPROF
      IF (YL%LT1) THEN
        IF (PGFLT1(JROF,JLEV,YL%MP1)<RLMIN) THEN
          PGFLT1(JROF,JLEV,YL%MP1)=0.0_JPRB
        ENDIF
      ENDIF
      IF (YI%LT1) THEN
        IF (PGFLT1(JROF,JLEV,YI%MP1)<RLMIN) THEN
          PGFLT1(JROF,JLEV,YI%MP1)=0.0_JPRB
        ENDIF
      ENDIF
      IF (YR%LT1) THEN
        IF (PGFLT1(JROF,JLEV,YR%MP1)<RLMIN) THEN
          PGFLT1(JROF,JLEV,YR%MP1)=0.0_JPRB
        ENDIF
      ENDIF
      IF (YS%LT1) THEN
        IF (PGFLT1(JROF,JLEV,YS%MP1)<RLMIN) THEN
          PGFLT1(JROF,JLEV,YS%MP1)=0.0_JPRB
        ENDIF
      ENDIF
      IF (YL%LT1.AND.YI%LT1.AND.YA%LT1) THEN
        ZLITOT= PGFLT1(JROF,JLEV,YL%MP1)+PGFLT1(JROF,JLEV,YI%MP1)
       IF (PGFLT1(JROF,JLEV,YA%MP1)<RAMIN.OR.ZLITOT<RLMIN) THEN 
          PGFLT1(JROF,JLEV,YA%MP1)=0.0_JPRB
          PGFLT1(JROF,JLEV,YL%MP1)=0.0_JPRB
          PGFLT1(JROF,JLEV,YI%MP1)=0.0_JPRB
        ENDIF
      ENDIF
      IF (YA%LT1) THEN
        IF( PGFLT1(JROF,JLEV,YA%MP1) > 1.0_JPRB ) THEN
          PGFLT1(JROF,JLEV,YA%MP1)=1.0_JPRB
        ENDIF
      ENDIF
    ENDDO
  ENDDO

!  ------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPQTUV',1,ZHOOK_HANDLE)
END SUBROUTINE CPQTUV

