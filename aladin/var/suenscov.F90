SUBROUTINE SUENSCOV(YDGEOMETRY,YDFIELDS,YDMODEL)

  !**** *SUENSCOV*

  !     Purpose. Set up the ensemble covariance model.
  !     --------

  !     Interface. CALL SUENSCOV
  !     ----------
  !  
  !     Author.
  !      -------
  !      Yann Michel, METEO-FRANCE/CNRM/GMAP, 12th June 2018
  !
  !     ------------------------------------------------------------------
  USE TYPE_MODEL         , ONLY : MODEL
  USE FIELDS_MOD , ONLY : FIELDS
  USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD
  USE MTRAJ_MOD  , ONLY : MTRAJ
  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE YOMLUN   , ONLY : NULOUT, NULNAM
  USE YOMCVA   , ONLY : CVA_DATA
  USE YOMJG    , ONLY : JB_STRUCT
  USE YOM_GRIB_CODES,  ONLY : NGRBVO,NGRBD,NGRBT,NGRBQ,&
       & NGRBU,NGRBV,NGRBUCLN,NGRBLNSP
  USE YOMENSCOV
  USE YOMVAR,   ONLY : LWRISIGB
  USE GEOMETRY_MOD , ONLY : GEOMETRY
  !     ------------------------------------------------------------------
  IMPLICIT NONE
   !* arguments
  TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY
  TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
  TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
  !     ------------------------------------------------------------------
  CHARACTER(LEN=100) :: CLFILE

  INTEGER(KIND=JPIM) :: IMEMBER,NENS_LAGGED,JENS,JJ
  INTEGER(KIND=JPIM) :: JKGLO,ISTC,IENDC,IBL,JROF
  INTEGER(KIND=JPIM),ALLOCATABLE :: IGRB3(:), IGRB2(:)

  REAL(KIND=JPRB), ALLOCATABLE :: ZGP3(:,:,:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZGP2(:,:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZGP3_MEAN(:,:,:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZGP2_MEAN(:,:,:)
  REAL(KIND=JPRB) :: ZNORM
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !-----------------------------------------------------------------------
#include "abor1.intfb.h"
#include "sugpensmem.intfb.h"
#include "suensdim.intfb.h"
#include "sugploc.intfb.h"
#include "susploc.intfb.h"
#include "ewritestd.intfb.h"
  !     ------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('SUENSCOV',0,ZHOOK_HANDLE)
  ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM)
  ASSOCIATE(NPROMA=>YDDIM%NPROMA,NGPBLKS=>YDDIM%NGPBLKS,&
       & NVA3D=>CVA_DATA%NVA3D,NVA2D=>CVA_DATA%NVA2D,&
       & NFLEVG=>YDDIMV%NFLEVG,NGPTOT=>YDGEM%NGPTOT,YDSP=>YDFIELDS%YRSPEC)
  !     ------------------------------------------------------------------
  !* Parameters and Namelist (security, already called from su0yomb)
  CALL SUENSDIM
  !     ------------------------------------------------------------------
  !* [1] Setup the localization model
  !     ------------------------------------------------------------------
  IF (LGPLOC) CALL SUGPLOC(YDGEOMETRY,NENS)
  IF (LSPLOC) CALL SUSPLOC(YDGEOMETRY,NENS)
  !* weights: take into account square-root formulation (c.f. Wang 2007)
  IF (ENS_WEIGHT.LT. 0.0) CALL ABOR1("ENS_WEIGHT IS NEGATIVE")
  IF (STC_WEIGHT.LT. 0.0) CALL ABOR1("STC_WEIGHT IS NEGATIVE")
  ENS_WEIGHT=SQRT(ENS_WEIGHT)
  STC_WEIGHT=SQRT(STC_WEIGHT)
  IF (NLAGGED .LT. 1) CALL ABOR1("NUMBER OF ENSEMBLES SHOULD BE AT LEAST 1")
  !     ------------------------------------------------------------------
  !* [2] Setup the ensemble data
  !     ------------------------------------------------------------------
  ALLOCATE(ZGP3(NPROMA,NFLEVG,NVA3D,NGPBLKS))
  ALLOCATE(ZGP2(NPROMA,NVA2D,NGPBLKS))
  !     ------------------------------------------------------------------
  !* Allocate Jb data (this is going to be large arrays !!!)
  !     ------------------------------------------------------------------
  ALLOCATE(ENS%GP3ENS(NPROMA,NFLEVG,NVA3D,NENS,NGPBLKS))
  ALLOCATE(ENS%GP2ENS(NPROMA,NVA2D,NENS,NGPBLKS))
  !     ------------------------------------------------------------------
  !* Read members
  !     ------------------------------------------------------------------
  DO IMEMBER=1,NENS
     WRITE(NULOUT,*)' SUENSCOV :: READ MEMBER ',IMEMBER
     !* Read background member
     CALL SUGPENSMEM(YDGEOMETRY,YDMODEL,YDSP,IMEMBER,ZGP3,ZGP2)
     ENS%GP3ENS(:,:,:,IMEMBER,:)=ZGP3(:,:,:,:)
     ENS%GP2ENS(:,:,IMEMBER,:)=ZGP2(:,:,:)
  ENDDO
  !     ------------------------------------------------------------------
  !* Scales perturbations: remove mean and divide by sqrt(N-1)
  !* This is where lagged ensembles are taken into account
  !     ------------------------------------------------------------------
  ALLOCATE(ZGP3_MEAN(NPROMA,NFLEVG,NVA3D,NGPBLKS))
  ALLOCATE(ZGP2_MEAN(NPROMA,NVA2D,NGPBLKS))
  ALLOCATE(IGRB3(NVA3D))
  ALLOCATE(IGRB2(NVA2D))
  IGRB3(1)=NGRBVO
  IGRB3(2)=NGRBD
  IGRB3(3)=NGRBT
  IGRB3(4)=NGRBQ
  IGRB2(1)=NGRBLNSP
  IF (MODULO(NENS,NLAGGED)/=0) CALL ABOR1("NUMBER OF LAGGED ENS SHOULD DIVIDE TOTAL ENS SIZE")
  NENS_LAGGED=NENS/NLAGGED
  ZNORM=1.0_JPRB/SQRT(REAL(NENS-1,JPRB))
  !* Loop over (lagged or shifted) sub-ensembles
  WRITE(NULOUT,*) 'SUENSCOV:: ',NLAGGED, ' SUB-ENSEMBLES OF SIZE ',NENS_LAGGED
  JJ=1
  DO JENS=1,NLAGGED
     WRITE(NULOUT,*) 'SUENSCOV:: REMOVE MEAN AND SCALE FOR MEMBERS',JJ,' TO ',JJ+NENS_LAGGED-1
     ZGP3_MEAN=SUM(ENS%GP3ENS(:,:,:,JJ:(JJ+NENS_LAGGED-1),:),DIM=4)/REAL(NENS_LAGGED,JPRB)
     ZGP2_MEAN=SUM(ENS%GP2ENS(:,:,JJ:(JJ+NENS_LAGGED-1),:),DIM=3)/REAL(NENS_LAGGED,JPRB)
     IF (LWRISIGB) THEN
        !* Write mean in a GRIB file
        CLFILE="mean_ens_XX.grib"
        WRITE (CLFILE(10:11),'(I2.2)') JENS
        CALL EWRITESTD(YDGEOMETRY,NVA3D,NVA2D,IGRB3,IGRB2,ZGP3_MEAN,ZGP2_MEAN,TRIM(CLFILE))
     ENDIF
     DO IMEMBER=JJ,JJ+NENS_LAGGED-1
        ENS%GP3ENS(:,:,:,IMEMBER,:)=ZNORM*(ENS%GP3ENS(:,:,:,IMEMBER,:)-ZGP3_MEAN)
        ENS%GP2ENS(:,:,IMEMBER,:)=ZNORM*(ENS%GP2ENS(:,:,IMEMBER,:)-ZGP2_MEAN)
     ENDDO
     JJ=JJ+NENS_LAGGED
  ENDDO
  !     ------------------------------------------------------------------
  !* Debug
  !     ------------------------------------------------------------------
  IF (LENSPERT2ONE) THEN
     ENS%GP3ENS=1.0_JPRB
     ENS%GP2ENS=1.0_JPRB
  ENDIF
  !     ------------------------------------------------------------------
  !* Deallocation
  DEALLOCATE(ZGP3)
  DEALLOCATE(ZGP2)
  DEALLOCATE(ZGP3_MEAN)
  DEALLOCATE(ZGP2_MEAN)
  DEALLOCATE(IGRB3)
  DEALLOCATE(IGRB2)
  !     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUENSCOV',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
END SUBROUTINE SUENSCOV
