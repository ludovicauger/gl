SUBROUTINE JBTOMODEL(YDGFL,YDGFL5,YDSPJB,PGP3,PGP2)

!**** *JBTOMODEL * - Routine to transfer control variable spectral fields
!                    to model state fields

!     Purpose.
!     --------
!           Transfer for SPA3JB, SPA2JB and SPA1JB
!           to SPA3, SPA2, SPA1 and possibly GFL

!**   Interface.
!     ----------
!        *CALL* *JBTOMODEL*

!     Explicit arguments :  None
!     --------------------

!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 2004-10-26
!        Mike Fisher : 2005-06-08 Generalize Jb for GEMS
!        C. Fischer 21-May-2005  Aladin spectral transforms added
!        M. Fisher  31-01-2008   PGP3, PGP2
!        A. Dethof  11-11-2008   LOGVAR JB for NOx
!        E. Holm    15-07-2009   When L_IN_SPGFL and LJB_NONLINEAR_CVHUM/O3
!                                then Jb q/o3 are in gridpoint space and need to 
!                                be transformed to spectral space.
!                                O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!                               

USE YOMGFL   , ONLY : TGFL
USE YOMGFL5  , ONLY : TGFL5
USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMSP    , ONLY : SPA3
USE YOMGEM   , ONLY : YRGEM
USE YOMMP    , ONLY : YRMP
USE YOMJG    , ONLY : JB_STRUCT
USE YOMCT0   , ONLY : LELAM
USE YOMGRIB  , ONLY : NGRBQ, NGRBO3, NGRBNOXLOG
USE SPECTRAL_FIELDS_MOD

IMPLICIT NONE

TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGFL5), INTENT(INOUT) :: YDGFL5
TYPE(SPECTRAL_FIELD), INTENT(IN) :: YDSPJB
REAL(KIND=JPRB), INTENT(IN) :: PGP3(:,:,:),PGP2(:,:,:)
REAL(KIND=JPRB) :: ZSPOR(YRDIM%NSPEC2)

INTEGER(KIND=JPIM) :: JFIELD, IPT, IPTJB, J
INTEGER(KIND=JPIM) :: JKGLO, IBL, IST, IEND, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "dir_trans.h"

#include "abor1.intfb.h"
#include "etransinv_jbtomodel.intfb.h"
#include "transinv_jbtomodel.intfb.h"

IF (LHOOK) CALL DR_HOOK('JBTOMODEL',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YRDIM%NPROMA, NRESOL=>YRDIM%NRESOL, NSPEC2=>YRDIM%NSPEC2, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & GFL=>YDGFL%GFL, &
 & GFL5=>YDGFL5%GFL5, &
 & NBSETLEV=>YRMP%NBSETLEV, NPSP=>YRMP%NPSP)

!--- Zero all model-space increments

IF (NPSP>0) THEN
  ZSPOR(:)=SPA3%OROG(:)
  SPA3%SP2D(:,:) = 0.0_JPRB
  SPA3%OROG(:)=ZSPOR(:)
ENDIF

SPA3%SP3D = 0.0_JPRB

SPA3%GFL = 0.0_JPRB

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
DO J=1,SIZE(GFL,4)
  GFL(:,:,:,J) = 0.0_JPRB
ENDDO
!$OMP END PARALLEL DO

!--- Loop over Jb variables

!CALL GSTATS(1454,0)
DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  IPT   = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPT

  IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN

    IF (NPSP>0) THEN
      SPA3%SP2D(:,IPT)= YDSPJB%SP2D(:,IPTJB)
    ENDIF

  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA3) THEN

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
    DO J=1,SIZE(YDSPJB%SP3D,2)
      SPA3%SP3D(:,J,IPT)= YDSPJB%SP3D(:,J,IPTJB)
    ENDDO
!$OMP END PARALLEL DO

  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN

    IF (      (JB_STRUCT%CONFIG%LJB_NONLINEAR_CVHUM .AND. &
      &        JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBQ) &
      &  .OR. (JB_STRUCT%CONFIG%LJB_NONLINEAR_CVO3 .AND.  &
      &        JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBO3) ) THEN
      CALL DIR_TRANS (PGP=PGP3(:,1+(IPTJB-1)*NFLEVG:IPTJB*NFLEVG,:), &
                     & KVSETSC=NBSETLEV, KRESOL=NRESOL, KPROMA=NPROMA, &
                     & PSPSCALAR=SPA3%GFL(:,:,IPT))  
    ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
      DO J=1,SIZE(YDSPJB%SP3D,2)
        SPA3%GFL(:,J,IPT)= YDSPJB%SP3D(:,J,IPTJB)
      ENDDO
!$OMP END PARALLEL DO
    ENDIF

  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL.AND. &
   &      JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE /= NGRBNOXLOG ) THEN

    IF (JB_STRUCT%CONFIG%LSPFCE) THEN
      IF (LELAM) THEN
        CALL ETRANSINV_JBTOMODEL (YDSPJB%SP3D(:,:,IPTJB),GFL(:,:,IPT,:))
      ELSE
        CALL TRANSINV_JBTOMODEL (YDSPJB%SP3D(:,:,IPTJB),GFL(:,:,IPT,:))
      ENDIF
    ELSE

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
      DO J=1,SIZE(PGP3,3)
        GFL(:,:,IPT,J) = PGP3(:,1+(IPTJB-1)*NFLEVG:IPTJB*NFLEVG,J)
      ENDDO
!$OMP END PARALLEL DO

    ENDIF

  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL.AND. &
   &      JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBNOXLOG ) THEN  

    DO JKGLO=1,NGPTOT,NPROMA
      IBL=(JKGLO-1)/NPROMA+1
      IST=1
      IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      DO JROF=IST,IEND
        GFL(JROF,:,IPT,IBL)= &
          &  PGP3(JROF,1+(IPTJB-1)*NFLEVG:IPTJB*NFLEVG,IBL) &
          & *GFL5(JROF,:,IPT,IBL)
      ENDDO
    ENDDO 

  ELSE

    WRITE (NULOUT,*) 'DON''T KNOW WHERE TO PUT JB MODEL FIELD : ',JFIELD
    CALL ABOR1 ('DON''T KNOW WHERE TO PUT JB MODEL FIELD')

  ENDIF
ENDDO
!CALL GSTATS(1454,1)

!-- SPA1 is a special case!

IF (LELAM) SPA3%SP1D(:,:)=YDSPJB%SP1D(:,:)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('JBTOMODEL',1,ZHOOK_HANDLE)

END SUBROUTINE JBTOMODEL
