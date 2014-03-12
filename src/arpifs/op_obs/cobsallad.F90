SUBROUTINE COBSALLAD(YDG,YDGOM,YDECVAR)

!**** *COBSALLAD* 

!     Purpose. 
!     --------

!        Interpolation to Observation points (adjoint)

!     Interface.
!     ----------
!        *CALL* *COBSALLAD(....)

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   see includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        John Hague   

!     Modifications.
!     --------------
!        J.Hague Mar 2011: COBSALLAD replaces part of SCAN2MAD
!        J.Hague Mar-2011: YDGOM Derived type added
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,&
 & NPROMA   ,&
 & NDGENL   ,NDGSAL   ,NDGLG    ,&
 & NDGSAG   ,NDGENG
USE YEMDIM   , ONLY : NNOEXTZY
USE YOMCT0   , ONLY : LOBS, LELAM   
USE YOMGC    , ONLY : YRGSGEOM
USE YOMSC2   , ONLY : NFLDOBB1
USE YOMGEM   , ONLY : NLOENG, NGPTOT_CAP, NGPTOT
USE YOMMP    , ONLY : MYFRSTACTLAT,MYLSTACTLAT ,NFRSTLOFF
USE YOMTNEWT , ONLY : LIDMODEL
USE YOMGMV , ONLY : GMV,GMVS,GMV_DEPART,GMVS_DEPART,&
 & YT0,NDIMGMV
USE YOMGFL     , ONLY : GFL,GFL_DEPART
USE YOM_YGFL , ONLY : YGFL
USE TESTVAR_MIX, ONLY: LTESTADJM
USE YOMVAR, ONLY: LMODERR
USE YOMMODEL_ERROR, ONLY: NTYPE_MODERR, GPMODERR
USE MODULE_OBB1_MIX,ONLY : RPAROB1
USE EINT_MOD, ONLY : YROA
USE YOMGLOBS  , ONLY : TGLOBS
USE GOMS_MIX  , ONLY : TYPE_GOMALL
USE YOMECTAB  , ONLY : TECVAR

!    -------------------------------------------------------------------

IMPLICIT NONE

!    -------------------------------------------------------------------

TYPE(TGLOBS)      ,INTENT(INOUT) :: YDG
TYPE(TYPE_GOMALL) ,INTENT(INOUT) :: YDGOM
TYPE(TECVAR)      ,INTENT(INOUT) :: YDECVAR

REAL(KIND=JPRB), ALLOCATABLE :: ZOBBUF1(:,:)
INTEGER(KIND=JPIM) :: IBL, ICEND, IOFF,JKGLO,IGPCOMP
INTEGER(KIND=JPIM) :: J

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "cobsad.intfb.h"
#include "cobslagad.intfb.h"
#include "slextpolad.intfb.h"
#include "add_modbias_ad.intfb.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COBSALLAD',0,ZHOOK_HANDLE)
!    -------------------------------------------------------------------

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF(.NOT.LELAM) THEN
  IGPCOMP=NGPTOT
ELSE
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ENDIF

!*       4.3 LAGGED PART OF COMPUTATIONS.

  IF (LOBS) THEN
    ALLOCATE(ZOBBUF1(YROA%NASLB1,NFLDOBB1))
    CALL GSTATS(1042,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
    DO J=1,NFLDOBB1
      ZOBBUF1(:,J) = 0.0_JPRB
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1042,1)
    CALL COBSLAGAD(YROA,ZOBBUF1,YDG,YDGOM,YDECVAR)

!*       4.2 DISTRIBUTED MEMORY : COMMUNICATION BETWEEN PROCESSORS

    CALL SLEXTPOLAD(YROA,NDGSAG,NDGENG-NNOEXTZY,NDGSAL,NDGENL,NFLDOBB1,&
     & NDGLG-NNOEXTZY,NLOENG,NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
     & RPAROB1,ZOBBUF1)

! COMMUNICATION NOT NEEDED

    CALL GSTATS(35,0)

    IF (LTESTADJM) THEN
      ZOBBUF1(:,:) = 0.0_JPRB
    ENDIF

!*       4.1 NON-LAGGED PART OF COMPUTATIONS

    CALL GSTATS(1043,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL,IOFF)
    DO JKGLO=1,IGPCOMP,NPROMA
      ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      IOFF=JKGLO

      IF (LMODERR.AND.NTYPE_MODERR==3) THEN
        CALL ADD_MODBIAS_AD(ICEND,IBL,JKGLO,ZOBBUF1,GPMODERR(1),YROA)
      ENDIF

      CALL COBSAD(1,ICEND,YROA,JKGLO,YRGSGEOM(IBL),&
       & GMV(:,:,:,IBL),GMVS(:,:,IBL),GFL(:,:,:,IBL),ZOBBUF1,YDGOM)
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1043,1)
    DEALLOCATE(ZOBBUF1)

    IF (LIDMODEL) THEN
      GMV_DEPART(:,:,1:YT0%NDIM,:) =GMV_DEPART(:,:,1:YT0%NDIM,:)+ &
       & GMV(:,:,1:YT0%NDIM,:)
      GMVS_DEPART(:,1:YT0%NDIMS,:) = GMVS_DEPART(:,1:YT0%NDIMS,:)+ &
       & GMVS(:,1:YT0%NDIMS,:)
      GFL_DEPART(:,:,1:YGFL%NDIM0,:) = GFL_DEPART(:,:,1:YGFL%NDIM0,:)+ &
       & GFL(:,:,1:YGFL%NDIM0,:)
    ENDIF

    CALL GSTATS(35,1)

  ENDIF
!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COBSALLAD',1,ZHOOK_HANDLE)
END SUBROUTINE COBSALLAD
