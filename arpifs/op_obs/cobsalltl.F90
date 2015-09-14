SUBROUTINE COBSALLTL(YDGEOMETRY,YDMTRAJ,YDGMV,YDSURF,YDGOM,YDECVAR,PGFL,PGMV,PGMVS,PSD_VD,LDGP_DONE,LDAFTER_GP_MODEL)

!**** *COBSALLTL* 

!     Purpose. 
!     --------

!        Interpolation to Observation points (TL). Called twice, both before
!        and after the GP model, so as to allow the use of diagnostic 
!        fields in observation operators. 

!     Interface.
!     ----------
!        *CALL* *COBSALLTL(....)

!        Explicit arguments :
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
!        J.Hague Aug-2011: RPAROB1 part of YDGOM
!        A.Geer  Dec-2011: Called both before and after physics, for diagnostic fields
!        J Hague May-2012: Updated for new_gom
!        G. Mozdzynski (May 2012): further cleaning
!        A.Geer  Nov-2012  GOMS more private: new access methods
!        T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!    -------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE MTRAJ_MOD  , ONLY : MTRAJ
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGMV     , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LOBS, LELAM
USE YOMMP0   , ONLY : NPROC
USE YOMGSGEOM, ONLY : YRGSGEOM
USE YOMOROG  , ONLY : YROROG
USE YOMVRTL  , ONLY : LOBSTL, LIDMODEL
USE YOM_YGFL , ONLY : YGFL
USE EINT_MOD , ONLY : YROB
USE GOM_MOD  , ONLY : TYPE_GOM, GOM_MAKE_PRE_INTERP, GOM_FINISH_PRE_INTERP,&
 & TYPE_PRE_INTERP_ACCESS, GOM_PRE_INTERP_ACCESS, GOM_SENDOBS_NUMBER
USE YOMECTAB , ONLY : TECVAR

!    -------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(MTRAJ), INTENT(INOUT)       :: YDMTRAJ
TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE(TYPE_GOM)   , INTENT(INOUT) :: YDGOM
TYPE(TECVAR)     , INTENT(INOUT) :: YDECVAR
REAL(KIND=JPRB)  , INTENT(INOUT) :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)  , INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)  , INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VD(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_VDD%NDIM,YDGEOMETRY%YRDIM%NGPBLKS)
LOGICAL          , INTENT(IN)    :: LDAFTER_GP_MODEL
LOGICAL          , INTENT(IN)    :: LDGP_DONE ! To handle the last timestep, when GP model
                                             ! does not run
!    -------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IBL, ICEND,  IOFF, JKGLO, IGPCOMP, JTSLOT
INTEGER(KIND=JPIM) :: IDUMARR(2)
TYPE(TYPE_PRE_INTERP_ACCESS) :: YLPRE
LOGICAL :: LLINC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "abor1.intfb.h"
#include "obshor.intfb.h"
#include "cobs.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"
#include "eslextpol.intfb.h"

IF (LHOOK) CALL DR_HOOK('COBSALLTL',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, YDGMV5=>YDMTRAJ%YRGMV5, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
  & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM0=>YGFL%NDIM0, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOT_CAP=>YDGEM%NGPTOT_CAP, &
 & GFL_DEPART=>YDGFL5%GFL_DEPART, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT0=>YDGMV%YT0, &
 & GMVS_DEPART=>YDGMV5%GMVS_DEPART, GMV_DEPART=>YDGMV5%GMV_DEPART, &
 & YSD_VDD=>YDSURF%YSD_VDD)


! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF(.NOT.LELAM) THEN
  IGPCOMP=NGPTOT
ELSE
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ENDIF
LLINC=.FALSE.

IF (LIDMODEL .AND. (.NOT. LDAFTER_GP_MODEL)) THEN
  PGMV(:,:,1:YT0%NDIM,:) = GMV_DEPART(:,:,1:YT0%NDIM,:)
  PGMVS(:,1:YT0%NDIMS,:) = GMVS_DEPART(:,1:YT0%NDIMS,:)
  PGFL(:,:,1:NDIM0,:) = GFL_DEPART(:,:,1:NDIM0,:)
ENDIF

IF (LOBS) THEN
  IF (.NOT. LDAFTER_GP_MODEL) CALL GOM_MAKE_PRE_INTERP(YROB%NASLB1,YDGOM)

  CALL GSTATS(1041,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)&
!$OMP&PRIVATE(JKGLO,ICEND,IBL,IOFF)
  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    IF(LOBSTL)THEN
      CALL COBS(YDGEOMETRY,YDGMV,YDSURF,1,ICEND,NDIMGMV,YROB,JKGLO,YRGSGEOM(IBL),YROROG(IBL),&
        & PGMV(:,:,:,IBL),PGMVS(:,:,IBL),PGFL(:,:,:,IBL),&
        & YDGOM,LDGP_DONE,LDAFTER_GP_MODEL,&
        & PSD_VD=PSD_VD(:,:,IBL))
    ELSE
      CALL ABOR1(' LOBSTL=false should not occur in COBSALLTL')
    ENDIF
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1041,1)
ENDIF

IF (LOBS .AND. LDAFTER_GP_MODEL) THEN

  CALL GOM_PRE_INTERP_ACCESS(YDGOM,YLPRE)

  ! Distributed memory : communication between processors
  IF (NPROC > 1) THEN
    CALL GSTATS(59,0)
    CALL SLCOMM(YROB,IDUMARR,YLPRE%ILEN_STORAGE,LLINC,0,YLPRE%STORAGE)
    CALL GSTATS(59,1)
  ENDIF

  IF (.NOT.LELAM) THEN
    CALL SLEXTPOL(YDDIM,YROB,YLPRE%ILEN_STORAGE,IDUMARR,1,YLPRE%RPAROB1,YLPRE%STORAGE)
  ELSE
    CALL ESLEXTPOL(YDDIM,YROB,YLPRE%ILEN_STORAGE,IDUMARR,1,YLPRE%STORAGE)
  ENDIF

  IF(LOBSTL)THEN
    DO JTSLOT = YDECVAR%NTSLOTNOS,YDECVAR%NTSLOTNOE
      YDECVAR%NTSLOTNO  = JTSLOT

      ! Interpolation by timeslot
      CALL OBSHOR(YDGEOMETRY,YROB,.FALSE.,GOM_SENDOBS_NUMBER(YDGOM,JTSLOT),YDGOM,JTSLOT)

    ENDDO
  ELSE
    CALL ABOR1(' LOBSTL=false should not occur in COBSALLTL')
  ENDIF

  CALL GOM_FINISH_PRE_INTERP(YDGOM)

ENDIF

!    -------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('COBSALLTL',1,ZHOOK_HANDLE)
END SUBROUTINE COBSALLTL
