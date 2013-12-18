SUBROUTINE ESC2RAD(KLON,KFLEV,KDIMCPL_GMV,KDIMCPL_GMVS,KDIMCPL_GFL,KTIMLEV, &
 & KEFRCL,KSTEP,LDBIAS,LDQCPL,PTSTEP,PEWB,&
 & PGMVCPL,PGMVSCPL,PGFLCPL,PGT3GMV,PGT3GMVS,PGT3GFL)
!----------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!----------------------------------------------------------------------
IMPLICIT NONE
!----------------------------------------------------------------------
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KLON
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GMV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GMVS
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GFL
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KTIMLEV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KEFRCL
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KSTEP
LOGICAL                 ,INTENT(IN)    :: LDBIAS
LOGICAL                 ,INTENT(IN)    :: LDQCPL
REAL(KIND=JPRB)         ,INTENT(IN)    :: PTSTEP
REAL(KIND=JPRB)         ,INTENT(IN)    :: PEWB(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PGMVCPL(:,:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PGMVSCPL(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PGFLCPL(:,:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PGT3GMV(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PGT3GMVS(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PGT3GFL(:,:,:)
!----------------------------------------------------------------------
END SUBROUTINE ESC2RAD
