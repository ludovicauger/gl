SUBROUTINE COBSALLTL(CDCONF,YDG,YDGOM,YDECVAR)

!**** *COBSALLTL* 

!     Purpose. 
!     --------

!        Interpolation to Observation points (TL)

!     Interface.
!     ----------
!        *CALL* *COBSALLTL(....)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   See includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        John Hague

!     Modifications.
!     --------------
!        J.Hague Mar 2011: Central part of SCAN2MTL for Observation Interpolation
!        J.Hague Mar-2011: YDGOM Derived type added
!        J.Hague Jun-2011: Calls to COSBSALL moved to SCAN2MTL, Only YGOM filled
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NDGLG    ,NDGSAG   ,NDGENG   ,&
 & NDGENL   ,NDGSAL  
USE YEMDIM   , ONLY : NNOEXTZY
USE YOMCT0   , ONLY : NPROC, LOBS, LELAM
USE YOMSC2   , ONLY : NFLDOBB1, NFLDOBB1_TLAD
USE YOMGC    , ONLY : YRGSGEOM, YROROG
USE YOMGEM   , ONLY : NGPTOT   ,NLOENG ,NGPTOT_CAP
USE YOMVRTL  , ONLY : LOBSTL
USE YOMMP    , ONLY : NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT
USE YOMVAR   , ONLY : LMODERR
USE YOMTNEWT , ONLY : LIDMODEL
USE YOMGMV , ONLY : GMV,GMVS,GMV_DEPART,GMVS_DEPART,&
 & YT0
USE YOMGFL     , ONLY : GFL,GFL_DEPART
USE YOM_YGFL , ONLY : YGFL
USE YOMMODEL_ERROR, ONLY: NTYPE_MODERR, GPMODERR
USE MODULE_OBB1_MIX,ONLY : RPAROB1_TLAD
USE EINT_MOD, ONLY : YROB
USE YOMGLOBS, ONLY : TGLOBS
USE GOMS_MIX   , ONLY : TYPE_GOMALL
USE YOMECTAB   , ONLY : TECVAR

!    -------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9) , INTENT(IN)    :: CDCONF
TYPE(TGLOBS)     , INTENT(INOUT) :: YDG
TYPE(TYPE_GOMALL), INTENT(INOUT) :: YDGOM
TYPE(TECVAR)     , INTENT(INOUT) :: YDECVAR

!    -------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZOBBUF1(:,:)
INTEGER(KIND=JPIM) :: IBL, ICEND,  IOFF, JKGLO, IGPCOMP
INTEGER(KIND=JPIM) :: IDUMARR(2)
LOGICAL :: LLINC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cobslagtl.intfb.h"
#include "cobstl.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"
#include "eslextpol.intfb.h"
#include "add_modbias_tl.intfb.h"

IF (LHOOK) CALL DR_HOOK('COBSALLTL',0,ZHOOK_HANDLE)


! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF(.NOT.LELAM) THEN
  IGPCOMP=NGPTOT
ELSE
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ENDIF
LLINC=.FALSE.

  IF (LIDMODEL) THEN
    GMV(:,:,1:YT0%NDIM,:) = GMV_DEPART(:,:,1:YT0%NDIM,:)
    GMVS(:,1:YT0%NDIMS,:) = GMVS_DEPART(:,1:YT0%NDIMS,:)
    GFL(:,:,1:YGFL%NDIM0,:) = GFL_DEPART(:,:,1:YGFL%NDIM0,:)
  ENDIF

!*       4.1 NON-LAGGED PART OF COMPUTATIONS

  IF (LOBS) THEN
    IF (.NOT. ALLOCATED(ZOBBUF1))   ALLOCATE (ZOBBUF1(YROB%NASLB1,NFLDOBB1))

    CALL GSTATS(1041,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)&
!$OMP&PRIVATE(JKGLO,ICEND,IBL,IOFF)
    DO JKGLO=1,IGPCOMP,NPROMA
      ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      IOFF=JKGLO
      IF(LOBSTL)THEN
!                 Grab & fill trajectory buffers first
!                 fill perturbation buffers later
        CALL COBSTL(1,ICEND,YROB,JKGLO,YRGSGEOM(IBL),YROROG(IBL),&
         & GMV(:,:,:,IBL),GMVS(:,:,IBL),GFL(:,:,:,IBL),ZOBBUF1,YDGOM)  

        IF (LMODERR.AND.NTYPE_MODERR==3) THEN
          CALL ADD_MODBIAS_TL(ICEND,IBL,JKGLO,ZOBBUF1,GPMODERR(1),YROB)
        ENDIF

      ELSE
         CALL ABOR1(' LOBSTL=false should not occur in COBSALLTL')
      ENDIF
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1041,1)

!*       4.2 DISTRIBUTED MEMORY : COMMUNICATION BETWEEN PROCESSORS

    IF (NPROC > 1) THEN
      CALL GSTATS(59,0)
      CALL SLCOMM(YROB,IDUMARR,NFLDOBB1_TLAD,LLINC,0,ZOBBUF1)
      CALL GSTATS(59,1)
    ENDIF

    IF (.NOT.LELAM) THEN
      CALL SLEXTPOL(YROB,NDGSAG,NDGENG-NNOEXTZY,NDGSAL,NDGENL,NFLDOBB1_TLAD,&
       & NDGLG-NNOEXTZY,NLOENG,NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,IDUMARR,1,&
       & RPAROB1_TLAD,ZOBBUF1)
    ELSE
      CALL ESLEXTPOL(YROB,NDGSAG,NDGENG-NNOEXTZY,NDGSAL,NDGENL,NFLDOBB1_TLAD,&
       & NLOENG,NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,IDUMARR,1,&
       & ZOBBUF1)
    ENDIF

!*       4.3 LAGGED PART OF COMPUTATIONS.

    IF(LOBSTL)THEN
!              Interpolate perturbation into GOMU arrays, release buffers
      CALL COBSLAGTL(YROB,.FALSE.,ZOBBUF1,YDG,YDGOM,YDECVAR)

    ELSE
!             Interpolate X5+X0 into GOMU arrays, release buffers
      CALL ABOR1(' LOBSTL=false should not occur in COBSALLTL')
!     CALL COBSLAG(YROB,.FALSE.,ZOBBUF1,YDG,YDGOM,YDECVAR)
    ENDIF

    IF (ALLOCATED(ZOBBUF1)) DEALLOCATE(ZOBBUF1)

  ENDIF


!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COBSALLTL',1,ZHOOK_HANDLE)
END SUBROUTINE COBSALLTL
