SUBROUTINE ESPLOCAD(YDGEOMETRY,PSP3D,PSP2D)
  !**** *ESPLOCAD*
  !****

  !     Purpose:
  !     --------
  !       Apply square-root of localization, LAM.
  !       Adjoint

  !**   Interface.
  !     ----------
  !     CALL ESPLOCAD
  !     ------------------------------------------------------------------
  USE GEOMETRY_MOD , ONLY : GEOMETRY
  USE PARKIND1 , ONLY : JPIM, JPRB
  USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
  USE YOMLUN   , ONLY : NULOUT
  USE YOMENSCOV, ONLY : SP_LOC,LAPPLY_LOC_VERT,LAPPLY_LOC_HORZ
  USE YOMMP0   , ONLY : NPROC, MYPROC, NPRTRV, MYSETV
  !     ------------------------------------------------------------------
  IMPLICIT NONE
  !* arguments
  TYPE(GEOMETRY),          INTENT(IN) :: YDGEOMETRY
  REAL(KIND=JPRB)    , INTENT(INOUT) :: PSP3D(:,:,:)
  REAL(KIND=JPRB)    , INTENT(INOUT) :: PSP2D(:,:)
  !     ------------------------------------------------------------------
  REAL(KIND=JPRB)                 :: ZHOOK_HANDLE
  REAL(KIND=JPRB)                 :: ZEVAL
  REAL(KIND=JPRB)   ,  ALLOCATABLE :: ZSPG(:,:)

  INTEGER(KIND=JPIM)                 :: IVSETSC(1)
  INTEGER(KIND=JPIM)      :: ILEV,JROF,KK
  INTEGER(KIND=JPIM)      :: KSPSTA,KSPEND,NVEC,I,J,JNM,JLEV
  INTEGER(KIND=JPIM)      :: ILV, JLV, IKSTAR, NFLEVGP1

  INTEGER(KIND=JPIM) ,  ALLOCATABLE      :: KNVALUE(:)
  INTEGER(KIND=JPIM) ,  ALLOCATABLE      :: KMVALUE(:)

  LOGICAL                 :: LLNOTSQRT=.FALSE.
  !     ------------------------------------------------------------------
#include "einv_trans.h"
#include "fkstar.func.h"
  !     ------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('ESPLOC',0,ZHOOK_HANDLE)
  ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,&
       & YDGEM=>YDGEOMETRY%YRGEM,YDMP=>YDGEOMETRY%YRMP)
  ASSOCIATE(NGPTOT=>YDGEM%NGPTOT,NPROMA=>YDDIM%NPROMA,MYLEVS=>YDMP%MYLEVS,&
       & NFLEVL=>YDDIMV%NFLEVL,NFLEVG=>YDDIMV%NFLEVG,&
       & NGPBLKS=>YDDIM%NGPBLKS,NSPEC2=>YDDIM%NSPEC2,NBSETSP=>YDMP%NBSETSP,&
       & NSMAX=>YDDIM%NSMAX,NMSMAX=>YDDIM%NMSMAX,&
       & YDLAP=>YDGEOMETRY%YRLAP,YDLEP=>YDGEOMETRY%YRELAP)
    !     ------------------------------------------------------------------
  IVSETSC(1) = NBSETSP
  NFLEVGP1=NFLEVG+1
  !--------------------------------------------------------------------
  WRITE(NULOUT,*) "===> ESPLOCAD: Apply localization"
  IF (NPRTRV > 1) CALL ABOR1("ESPLOCAD NOT READY FOR NPRTRV > 1")
  !--------------------------------------------------------------------
  IF (LAPPLY_LOC_HORZ) THEN
     WRITE(NULOUT,*) "===> EHORIZONTAL_LOC_SP"
     KSPSTA=1
     KSPEND=NSPEC2  
     ALLOCATE(KNVALUE,SOURCE=YDLAP%NVALUE)
     ALLOCATE(KMVALUE,SOURCE=YDLEP%MVALUE)
     DO JNM=KSPSTA,KSPEND
        DO JLV=1,NFLEVL
           ILV=MYLEVS(JLV)
           IKSTAR=FKSTAR(KNVALUE(JNM),KMVALUE(JNM),NSMAX,NMSMAX)
           PSP3D(JLV,JNM,1) = PSP3D(JLV,JNM,1)*SP_LOC%HLOCOR(IKSTAR,ILV)
        ENDDO
     ENDDO
     IF (NBSETSP == MYSETV) THEN
        DO JNM=KSPSTA,KSPEND
           IKSTAR=FKSTAR(KNVALUE(JNM),KMVALUE(JNM),NSMAX,NMSMAX)
           PSP2D(JNM,1) = PSP2D(JNM,1)*SP_LOC%HLOCOR(IKSTAR,NFLEVGP1)
        ENDDO
     ENDIF
     DEALLOCATE(KNVALUE)
     DEALLOCATE(KMVALUE)
     WRITE(NULOUT,*) "<=== EHORIZONTAL_LOC_SP"
  ENDIF
  !--------------------------------------------------------------------
  IF (LAPPLY_LOC_VERT) THEN
     WRITE(NULOUT,*) "===> VERTICAL_LOC_SP"
     KSPSTA=1
     KSPEND=NSPEC2
     ! Allocate and init local arrays
     NVEC = CEILING(NFLEVGP1/3.0_JPRB)
     ALLOCATE(ZSPG(NVEC,KSPSTA:KSPEND))
     ZSPG = 0.0_JPRB
     DO JNM=KSPSTA,KSPEND
        DO I=1,NVEC
           DO J=1,NFLEVG
              ZSPG(I,JNM)= &
                   & ZSPG(I,JNM)+SP_LOC%EVECS(J,I)*PSP3D(J,JNM,1)
           ENDDO
           ZSPG(I,JNM)= &
                & ZSPG(I,JNM)+SP_LOC%EVECS(NFLEVGP1,I)*PSP2D(JNM,1)
        ENDDO
     ENDDO
     DO JLEV=1,NVEC
        ZEVAL=SP_LOC%EVALS(JLEV)
        IF (LLNOTSQRT) ZEVAL = ZEVAL*ZEVAL
        DO JNM=KSPSTA,KSPEND
           ZSPG(JLEV,JNM)=ZSPG(JLEV,JNM)*ZEVAL
        ENDDO
     ENDDO
     DO JNM=KSPSTA,KSPEND
        DO I=1,NFLEVG
           PSP3D(I,JNM,1) = 0.0_JPRB
           DO J=1,NVEC
              PSP3D(I,JNM,1)= &
                   & PSP3D(I,JNM,1)+SP_LOC%EVECS(I,J)*ZSPG(J,JNM)
           ENDDO
        ENDDO
        PSP2D(JNM,1) = 0.0_JPRB
        DO J=1,NVEC
           PSP2D(JNM,1)= &
                & PSP2D(JNM,1)+SP_LOC%EVECS(NFLEVGP1,J)*ZSPG(J,JNM)
        ENDDO
     ENDDO
     DEALLOCATE(ZSPG)
     WRITE(NULOUT,*) "<=== VERTICAL_LOC_SP"
  ENDIF
  !     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESPLOCAD',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
END SUBROUTINE ESPLOCAD
