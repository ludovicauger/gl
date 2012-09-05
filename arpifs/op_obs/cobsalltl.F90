SUBROUTINE COBSALLTL(CDCONF,YDG,YDGOM,YDECVAR,PGFL,PGMV,PGMVS,PSD_VD,LDGP_DONE,LDAFTER_GP_MODEL)

!**** *COBSALLTL* 

!     Purpose. 
!     --------

!        Interpolation to Observation points (TL). Called twice, both before
!        and after the GP model, so as to allow the use of diagnostic 
!        fields in observation operators. 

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
!        J.Hague Aug-2011: RPAROB1 part of YDGOM
!        A.Geer  Dec-2011: Called both before and after physics, for diagnostic fields
!        J Hague May-2012: Updated for new_gom
!        G. Mozdzynski (May 2012): further cleaning
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG, NPROMA, NGPBLKS
USE YOMCT0   , ONLY : NPROC, LOBS, LELAM
USE YOMGC    , ONLY : YRGSGEOM, YROROG
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOT_CAP
USE YOMVRTL  , ONLY : LOBSTL, LIDMODEL
USE YOMGMV   , ONLY : YT0, NDIMGMV, NDIMGMVS
USE YOMGMV5  , ONLY : GMV_DEPART, GMVS_DEPART
USE YOMGFL5  , ONLY : GFL_DEPART
USE YOM_YGFL , ONLY : YGFL
USE EINT_MOD, ONLY : YROB
USE YOMGLOBS, ONLY : TGLOBS
USE GOM_MOD    , ONLY : TYPE_GOM, GOM_MAKE_PRE_INTERP, GOM_FINISH_PRE_INTERP
USE YOMJG      , ONLY : JB_STRUCT
USE YOMECTAB   , ONLY : TECVAR, NTSLTOB
USE SURFACE_FIELDS_MIX, ONLY : YSD_VDD

!    -------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9) , INTENT(IN)    :: CDCONF
TYPE(TGLOBS)     , INTENT(INOUT) :: YDG
TYPE(TYPE_GOM)   , INTENT(INOUT) :: YDGOM
TYPE(TECVAR)     , INTENT(INOUT) :: YDECVAR
REAL(KIND=JPRB)  , INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM,NGPBLKS)
REAL(KIND=JPRB)  , INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV,NGPBLKS)
REAL(KIND=JPRB)  , INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VD(NPROMA,YSD_VDD%NDIM,NGPBLKS)
LOGICAL          , INTENT(IN)    :: LDAFTER_GP_MODEL
LOGICAL          , INTENT(IN)    :: LDGP_DONE ! To handle the last timestep, when GP model
                                             ! does not run

!    -------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IBL, ICEND,  IOFF, JKGLO, IGPCOMP, JTSLOT, IPROMB, IPROMBMP
INTEGER(KIND=JPIM) :: IDUMARR(2)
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
  PGFL(:,:,1:YGFL%NDIM0,:) = GFL_DEPART(:,:,1:YGFL%NDIM0,:)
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
      CALL COBS(1,ICEND,NDIMGMV,YROB,JKGLO,YRGSGEOM(IBL),YROROG(IBL),&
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

  ! Distributed memory : communication between processors
  IF (NPROC > 1) THEN
    CALL GSTATS(59,0)
    CALL SLCOMM(YROB,IDUMARR,YDGOM%PRE%ILEN_STORAGE,LLINC,0,YDGOM%PRE%STORAGE)
    CALL GSTATS(59,1)
  ENDIF

  IF (.NOT.LELAM) THEN
    CALL SLEXTPOL(YROB,YDGOM%PRE%ILEN_STORAGE,IDUMARR,1, &
      & YDGOM%PRE%RPAROB1,YDGOM%PRE%STORAGE)
  ELSE
    CALL ESLEXTPOL(YROB,YDGOM%PRE%ILEN_STORAGE,IDUMARR,1,YDGOM%PRE%STORAGE)
  ENDIF

  IF(LOBSTL)THEN
    DO JTSLOT = YDECVAR%NTSLOTNOS,YDECVAR%NTSLOTNOE
      YDECVAR%NTSLOTNO  = JTSLOT

      ! Find out starting/ending obs. number in timeslot
      IPROMB   = YDGOM%GLOB%MAPSENDOBS(YDECVAR%NTSLOTNO)
      IPROMBMP = NTSLTOB(YDECVAR%NTSLOTNO)

      ! Interpolation by timeslot
      CALL OBSHOR(YROB,.FALSE.,IPROMB,IPROMBMP,YDGOM,YDECVAR)

    ENDDO
  ELSE
    CALL ABOR1(' LOBSTL=false should not occur in COBSALLTL')
  ENDIF

  CALL GOM_FINISH_PRE_INTERP(YDGOM)

ENDIF

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COBSALLTL',1,ZHOOK_HANDLE)
END SUBROUTINE COBSALLTL
