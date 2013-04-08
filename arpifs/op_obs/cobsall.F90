SUBROUTINE COBSALL(KDIMGMV,YDGOM,YDECVAR,PGFL,PGMV,PGMVS, &
 & PSP_SB,PSP_SG,PSP_RR,PSP_CL,PSP_X2,PSP_CI, &
 & PSD_VF,PSD_VV,PSD_VD,PSD_WS,PSD_VX,LDGP_DONE,LDAFTER_GP_MODEL)

!**** *COBSALL*

!     Purpose.
!     --------

!        Interpolation to Observation points. Called twice, both before
!        and after the GP model, so as to allow the use of diagnostic 
!        fields in observation operators. 

!     Interface.
!     ----------
!        *CALL* *COBSALL(....)

!        Explicit arguments :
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
!        J.Hague Mar 2011: COBSALL replaces part of SCAN2M
!        J.Hague Mar-2011: YDGOM Derived type added
!        J.Hague Jun-2011: Can be called from SCAN2MTL to fill YGOM5
!        J.Hague Aug-2011: YOBB1 part of YDGOM
!        J.Hague Sep-2011: Call to COBSALL moved from SCAN2MTL to SCAN2M
!        A.Geer  Dec-2011: Called both before and after physics, for diagnostic fields
!        A.Geer  Mar-2012: GOM rewrite
!        G. Mozdzynski (May 2012): further cleaning
!        A.Geer  Nov-2012: GOM increased privacy (access methods)
!    -------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : NPROMA, NGPBLKS
USE YOMDIMV  , ONLY : NFLEVG
USE YOMGEM   , ONLY : NGPTOT, NGPTOT_CAP
USE YOMGC    , ONLY : YRGSGEOM, YROROG
USE YOMGMV   , ONLY : NDIMGMVS 
USE YOMCT0   , ONLY : NPROC, LELAM, LCANARI
USE QASSET   , ONLY : ESIG
USE EINT_MOD , ONLY : YROB
USE GOM_MOD  , ONLY : TYPE_GOM, GOM_MAKE_PRE_INTERP, GOM_FINISH_PRE_INTERP, &
 & TYPE_PRE_INTERP_ACCESS, GOM_PRE_INTERP_ACCESS, GOM_SENDOBS_NUMBER
USE YOMECTAB , ONLY : TECVAR 
USE YOMVRTL  , ONLY : LOBSTL 
USE YOM_YGFL , ONLY : YGFL
USE SURFACE_FIELDS_MIX, ONLY : &
 & YSP_SBD, YSP_SGD, YSP_RRD, YSP_X2D, YSP_CLD, YSP_CID, &
 & YSD_VXD, YSD_VVD, YSD_VFD, YSD_VDD, YSD_WSD

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIMGMV
TYPE(TYPE_GOM),   INTENT(INOUT)  :: YDGOM
TYPE(TECVAR)     ,INTENT(INOUT) :: YDECVAR
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(NPROMA,NFLEVG,YGFL%NDIM,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMV(NPROMA,NFLEVG,KDIMGMV,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVS(NPROMA,NDIMGMVS,NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP_SB(NPROMA,YSP_SBD%NLEVS,YSP_SBD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP_SG(NPROMA,YSP_SGD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP_RR(NPROMA,YSP_RRD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP_CL(NPROMA,YSP_CLD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP_X2(NPROMA,YSP_X2D%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP_CI(NPROMA,YSP_CID%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VF(NPROMA,YSD_VFD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VV(NPROMA,YSD_VVD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VD(NPROMA,YSD_VDD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_WS(NPROMA,YSD_WSD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VX(NPROMA,YSD_VXD%NDIM,NGPBLKS)
LOGICAL           ,INTENT(IN)    :: LDAFTER_GP_MODEL 
LOGICAL           ,INTENT(IN)    :: LDGP_DONE ! To handle the last timestep, when GP model
                                              ! does not run

INTEGER(KIND=JPIM) :: IBL,ICEND,JKGLO,IGPCOMP,IOFF,JTSLOT
INTEGER(KIND=JPIM) :: IDUMARR(2)
LOGICAL :: LLINC, LL5
TYPE(TYPE_PRE_INTERP_ACCESS) :: YLPRE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cobs.intfb.h"
#include "obshor.intfb.h"
#include "eslextpol.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COBSALL',0,ZHOOK_HANDLE)
!    -------------------------------------------------------------------

LL5=.NOT.(LCANARI.OR. .NOT.LOBSTL)  ! true when filling YGOM5 (i.e. in minimisation)

IF (LELAM) THEN
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ELSE
  IGPCOMP=NGPTOT
ENDIF

IF (.NOT. LDAFTER_GP_MODEL) CALL GOM_MAKE_PRE_INTERP(YROB%NASLB1,YDGOM)

  CALL GSTATS(1034,0)

IF(.NOT.LCANARI)THEN
  !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ICEND,IBL,IOFF)
  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    CALL COBS(1,ICEND,KDIMGMV,YROB,JKGLO,YRGSGEOM(IBL),YROROG(IBL),&
     & PGMV(:,:,:,IBL),PGMVS(:,:,IBL),PGFL(:,:,:,IBL),&
     & YDGOM,LDGP_DONE,LDAFTER_GP_MODEL,&
     & PSP_SB=PSP_SB(:,:,:,IBL),PSP_SG=PSP_SG(:,:,IBL),PSP_RR=PSP_RR(:,:,IBL),&
     & PSP_CL=PSP_CL(:,:,IBL),PSP_X2=PSP_X2(:,:,IBL),PSP_CI=PSP_CI(:,:,IBL),&
     & PSD_VF=PSD_VF(:,:,IBL),PSD_VV=PSD_VV(:,:,IBL),PSD_VD=PSD_VD(:,:,IBL),&
     & PSD_WS=PSD_WS(:,:,IBL),PSD_VX=PSD_VX(:,:,IBL))
  ENDDO
  !$OMP END PARALLEL DO
ELSE
  !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ICEND,IBL,IOFF)
  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    ! AJGDB COPY AND PASTE!
    CALL COBS(1,ICEND,KDIMGMV,YROB,JKGLO,YRGSGEOM(IBL),YROROG(IBL),&
      & PGMV(:,:,:,IBL),PGMVS(:,:,IBL),PGFL(:,:,:,IBL),&
      & YDGOM,LDGP_DONE,LDAFTER_GP_MODEL,&
      & PSP_SB=PSP_SB(:,:,:,IBL),PSP_SG=PSP_SG(:,:,IBL),PSP_RR=PSP_RR(:,:,IBL),&
      & PSP_CL=PSP_CL(:,:,IBL),PSP_X2=PSP_X2(:,:,IBL),PSP_CI=PSP_CI(:,:,IBL),&
      & PSD_VF=PSD_VF(:,:,IBL),PSD_VV=PSD_VV(:,:,IBL),PSD_VD=PSD_VD(:,:,IBL),&
      & PSD_WS=PSD_WS(:,:,IBL),PSD_VX=PSD_VX(:,:,IBL), &
      & PESIG=ESIG(:,IOFF:IOFF-1+NPROMA))
  ENDDO
  !$OMP END PARALLEL DO
ENDIF

CALL GSTATS(1034,1)

IF (LDAFTER_GP_MODEL) THEN

  ! Distributed memory : communication between processors

  CALL GSTATS(8,2)
 
    CALL GOM_PRE_INTERP_ACCESS(YDGOM,YLPRE)
    IF (NPROC > 1) THEN
      CALL GSTATS(59,0)
      LLINC=.FALSE.
      CALL SLCOMM(YROB,IDUMARR,YLPRE%ILEN_STORAGE,LLINC,0,YLPRE%STORAGE)
      CALL GSTATS(59,1)
    ENDIF
    IF (.NOT.LELAM) THEN
      CALL SLEXTPOL(YROB,YLPRE%ILEN_STORAGE,IDUMARR,1, &
       & YLPRE%RPAROB1,YLPRE%STORAGE)
    ELSE
      CALL ESLEXTPOL(YROB,YLPRE%ILEN_STORAGE,IDUMARR,1,YLPRE%STORAGE)
    ENDIF

  ! Interpolation by timeslot

  DO JTSLOT = YDECVAR%NTSLOTNOS,YDECVAR%NTSLOTNOE
    YDECVAR%NTSLOTNO  = JTSLOT
    CALL OBSHOR(YROB,LL5,GOM_SENDOBS_NUMBER(YDGOM,JTSLOT),YDGOM,JTSLOT)
  ENDDO

  CALL GSTATS(8,3)

  CALL GOM_FINISH_PRE_INTERP(YDGOM)

ENDIF

IF (LHOOK) CALL DR_HOOK('COBSALL',1,ZHOOK_HANDLE)
!    -------------------------------------------------------------------

END SUBROUTINE COBSALL
