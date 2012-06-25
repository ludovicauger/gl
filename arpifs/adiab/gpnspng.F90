SUBROUTINE GPNSPNG(KPROMA,KFLEVG,KST,KND,PGFL)

! GPNSPNG - gridpoint sponge for purely grid-point GFL.

! Purpose
! -------

! Interface
! ---------
!   KPROMA  - horizontal dimension     (in)
!   KFLEVG  - vertical dimension       (in)
!   KST     - start of work            (in)
!   KND     - end of work              (in)
!   PGFL    - GFL variables            (inout)

! Externals
! ---------

! Method
! ------

! Reference
! ---------
!   ECMWF Research Department documentation of the IFS

! Author
! ------
!   K. Yessad (CNRM/GMAP), after routine GPSPNG.
!   October 2011

! Modifications
! -------------
! End Modifications
! -----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YQ       ,YL       ,YI       , &
 & YA       ,YO3
USE SPNG_MOD , ONLY : RSPONGF

! -----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEVG
INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KND
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(KPROMA,KFLEVG,YGFL%NDIM)

! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF, JGFL
LOGICAL :: LLDO

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! -----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GPNSPNG',0,ZHOOK_HANDLE)
! -----------------------------------------------------------------------------

! perform sponge calculation for grid-point GFL variables (q,ql,qi,qa,O3 only)
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LGP) THEN
    LLDO=( (YGFLC(JGFL)%MP == YQ%MP) .OR. &
     & (YGFLC(JGFL)%MP == YL%MP) .OR. (YGFLC(JGFL)%MP == YI%MP) .OR. &
     & (YGFLC(JGFL)%MP == YA%MP) .OR. (YGFLC(JGFL)%MP == YO3%MP) )
    IF (LLDO) THEN
      DO JLEV=1,KFLEVG
        DO JROF=KST,KND
          PGFL(JROF,JLEV,YGFLC(JGFL)%MP)=RSPONGF(JLEV,3)*PGFL(JROF,JLEV,YGFLC(JGFL)%MP)
        ENDDO
      ENDDO
    ENDIF
  ENDIF
ENDDO

! -----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GPNSPNG',1,ZHOOK_HANDLE)
END SUBROUTINE GPNSPNG
