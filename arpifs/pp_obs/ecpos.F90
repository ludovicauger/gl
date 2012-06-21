SUBROUTINE ECPOS(CDCONF,KST,KEND,KPCT,KSTGLO,&
                &PUT0 ,PUT0L ,PVIDT0,PVT0 ,PVT0L ,PVORT0,&
                &PTT0 ,PTT0L ,PTT0M ,PQT0 ,PQT0L ,PQT0M ,&
                &PLT0 ,PLT0L ,PLT0M ,PIT0 ,PIT0L ,PIT0M ,&
                &PSPT0,PSPT0L,PSPT0M,PSVT0,PAT0  ,PO3T0 ,PSPD0 ,PSVD0,&
                &POROG,PRCORI,POROGL,POROGM,PGM,PGT1,KFLDSGT1)


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSDYN
USE FULLPOS_TYPES, ONLY : ALLOCATE_FULLPOS_REQUEST, &
                         &DEALLOCATE_FULLPOS_REQUEST
USE YOMAFN   , ONLY : TFP_U    ,TFP_V    ,TFP_MSL  ,TFP_Q    ,&
            &TFP_W   ,TFP_S    ,TFP_CLF  ,TFP_O3MX ,TFP_MG   ,&
            &TFP_Z   ,TFP_HU   ,TFP_VV   ,TFP_T    ,TFP_SCVA
USE YOMVPOS  , ONLY : QFPTYPE
USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NFTHER   ,NFPASS   ,&
            &NPROMA   ,NFGPUA   ,NGT1     ,LGPUA    ,LGPQ     ,&
            &LGPL     ,LGPI     ,LGPA     ,LSPQ     ,LSPL     ,&
            &LSPI     ,LSPA     ,NFPAUXB  ,LSPO3    ,LGPO3
USE YOMGEM   , ONLY : VBH      ,VAH
USE YOMPPC   , ONLY : M3DSPP   ,M3DGGP   ,NO3DSP   ,NOPLEV   ,&
            &NO3DGGP  ,LRPLP    ,LMSLP
USE YOMPPW   , ONLY : XPLEV
USE YOMGRB   , ONLY : NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBW    ,&
            &NGRBVO   ,NGRBD    ,NGRBR    ,NGRBCLWC ,NGRBCIWC ,&
            &NGRBCC   ,NGRBO3   ,NGRBMONT
USE YOMAUXB  , ONLY : GAUXBUF

#ifdef DOC

!**** *ECPOS*  - VERTICAL POST-PROCESSING - ECMWF

!     PURPOSE.
!     --------
!        Interface to POS for ECMWF

!**   INTERFACE.
!     ----------
!       *CALL* *ECPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF    : configuration of work                     (input)
!        KST,KEND  : first and last column of computations     (input)
!        KSTGLO    : end   position in computation vector      (input)
!        KGPTSK    : for ALLOCA                                (input)
!        PUT0      : zonal wind time t                         (input)
!        PVT0      : meridional wind time t                    (input)
!        PTT0      : temperature time t                        (input)
!        PQT0      : humidity time t                           (input)
!        PVIDT0    : divergence  time t                        (input)
!        PVORT0    : vorticity  time t                         (input)
!        PSVT0     : passiv scalars time t                     (input)
!        PSPT0     : surface pressure variable time t          (input)
!        PLT0      : liquid water time t                       (input)
!        PIT0      : snow time t                               (input)
!        PAT0      : cloud fraction time t                     (input)
!        PO3T0     : ozone mixing ratio time t                 (input)
!        PSPD0     : Scaled Pressure Departure time t          (input)
!        PSVD0     : Scaled Vertical Divergence time t         (input)
!   --  longitudinal derivatives ---
!        PTT0L     : temperature time t                        (input)
!        PSPT0L    : surface pressure variable time t          (input)
!        PUT0L     : longitudl gradient of u compenent         (input)
!        PVT0L     : longitudl gradient of v component         (input)
!   --  meridional derivatives ---
!        PTT0M     : temperature time t                        (input)
!        PSPT0M    : surface pressure variable time t          (input)

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        L. Isaksen 96-02-20  Adapted for Message Passing
!        JPh Piedelievre 97-06-17  Fixing a bug with the AUX fields
!     R. El Khatib : 97-06-06 Update POS interface
!     D.Dent       : 99-05-06 Support for log surface pressure
!     R. El Khatib : 00-08-17 remove ZXTCORR
!     R. El Khatib : 00-10-17 New interface to POS
!     D. Dent      : 00-04-12 Support for computation of 
!                             Montgomery geopotential in full-pos
!     R. El Khatib : 01-03-28 Secondary pointer %IGT1
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KFLDSGT1
INTEGER_M :: KPCT
INTEGER_M :: KST
INTEGER_M :: KSTGLO


CHARACTER*1 CDCONF

!     ==== MODEL FIELDS ===

REAL_B :: PUT0  (NPROMA,NFLEVG), PUT0L (NPROMA,NFLEVG)
REAL_B :: PVT0  (NPROMA,NFLEVG), PVT0L (NPROMA,NFLEVG)
REAL_B :: PVIDT0(NPROMA,NFLEVG), PVORT0(NPROMA,NFLEVG)
REAL_B :: PTT0  (NPROMA,NFLEVG), PQT0(NPROMA,NFLEVG)
REAL_B :: PLT0  (NPROMA,NFLEVG), PIT0(NPROMA,NFLEVG)
REAL_B :: PTT0L (NPROMA,NFLEVG), PTT0M(NPROMA,NFLEVG)
REAL_B :: PQT0L (NPROMA,NFLEVG), PQT0M(NPROMA,NFLEVG)
REAL_B :: PLT0L (NPROMA,NFLEVG), PLT0M(NPROMA,NFLEVG)
REAL_B :: PIT0L (NPROMA,NFLEVG), PIT0M(NPROMA,NFLEVG)
REAL_B :: PSPD0 (NPROMA,NFLEVG), PSVD0(NPROMA,NFLEVG)
REAL_B :: PAT0  (NPROMA,NFLEVG), PO3T0(NPROMA,NFLEVG) 
REAL_B :: PSVT0(NPROMA,NFLEVG,NFPASS)

REAL_B :: PSPT0(NPROMA), PSPT0L(NPROMA), PSPT0M(NPROMA)
REAL_B :: ZEVT0(NPROMA)

REAL_B ::    POROG(NPROMA), PRCORI(NPROMA), PGM(NPROMA)
REAL_B ::    PGT1(NPROMA,NGT1)
REAL_B ::    ZAUX(NPROMA,NFGPUA)
REAL_B ::    POROGL(NPROMA), POROGM(NPROMA)

!     ==== OTHER POST-PROCESSED FIELDS ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGPAUX, IGT1, J, JVAR, JLEVP, ICOD

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLQ, LLSNOWI, LLSNOWO

!     LOCAL REAL SCALARS
REAL_B :: ZEXTRA, ZITSURF, ZPBL, ZXOROG, ZXTSURF


INTERFACE
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    COMPUTE A "FULLPOS-STYLE" REQUEST
!              ---------------------------------

CALL ALLOCATE_FULLPOS_REQUEST(QFPTYPE,1,NOPLEV,JPOSDYN)
QFPTYPE%LL(:)=.FALSE.
IGT1 = 1

! U
ICOD=TFP_U%ICOD
QFPTYPE%LL(ICOD)=.FALSE.
QFPTYPE%ILEV(ICOD)=NOPLEV
DO JLEVP=1,NOPLEV
  QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
ENDDO
QFPTYPE%IFIT(ICOD)=1
QFPTYPE%IGT1(ICOD,1)=IGT1
IGT1 = IGT1 + NFLEVG

! V
ICOD=TFP_V%ICOD
QFPTYPE%LL(ICOD)=.FALSE.
QFPTYPE%ILEV(ICOD)=NOPLEV
DO JLEVP=1,NOPLEV
  QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
ENDDO
QFPTYPE%IFIT(ICOD)=1
QFPTYPE%IGT1(ICOD,1)=IGT1
IGT1 = IGT1 + NFLEVG

! MSL pressure	       
ICOD=TFP_MSL%ICOD
QFPTYPE%LL(ICOD)=LMSLP
QFPTYPE%ILEV(ICOD)=1
QFPTYPE%ILVP(1,ICOD)=1
QFPTYPE%IFIT(ICOD)=1
QFPTYPE%IGT1(ICOD,1)=IGT1
IGT1 = IGT1 + 1

! T	       
ICOD=TFP_T%ICOD
QFPTYPE%LL(ICOD)=.FALSE.
QFPTYPE%ILEV(ICOD)=NOPLEV
DO JLEVP=1,NOPLEV
  QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
ENDDO
QFPTYPE%IFIT(ICOD)=1
QFPTYPE%IGT1(ICOD,1)=IGT1
IGT1 = IGT1 + NFLEVG

! Q	       
IF (LSPQ) THEN
  ICOD=TFP_Q%ICOD
  QFPTYPE%LL(ICOD)=.FALSE.
  QFPTYPE%ILEV(ICOD)=NOPLEV
  DO JLEVP=1,NOPLEV
    QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
  ENDDO
  QFPTYPE%IFIT(ICOD)=1
  QFPTYPE%IGT1(ICOD,1)=IGT1
  IGT1 = IGT1 + NFLEVG
ENDIF

! Liquid water	       
IF (LSPL) THEN
  ICOD=TFP_W%ICOD
  QFPTYPE%LL(ICOD)=.FALSE.
  QFPTYPE%ILEV(ICOD)=NOPLEV
  DO JLEVP=1,NOPLEV
    QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
  ENDDO
  QFPTYPE%IFIT(ICOD)=1
  QFPTYPE%IGT1(ICOD,1)=IGT1
  IGT1 = IGT1 + NFLEVG
ENDIF

! Ice	       
IF (LSPI) THEN
  ICOD=TFP_S%ICOD
  QFPTYPE%LL(ICOD)=.FALSE.
  QFPTYPE%ILEV(ICOD)=NOPLEV
  DO JLEVP=1,NOPLEV
    QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
  ENDDO
  QFPTYPE%IFIT(ICOD)=1
  QFPTYPE%IGT1(ICOD,1)=IGT1
  IGT1 = IGT1 + NFLEVG
ENDIF

! Cloud fraction	       
IF (LSPA) THEN
  ICOD=TFP_CLF%ICOD
  QFPTYPE%LL(ICOD)=.FALSE.
  QFPTYPE%ILEV(ICOD)=NOPLEV
  DO JLEVP=1,NOPLEV
    QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
  ENDDO
  QFPTYPE%IFIT(ICOD)=1
  QFPTYPE%IGT1(ICOD,1)=IGT1
  IGT1 = IGT1 + NFLEVG
ENDIF

! Ozone mixing ratio	       
IF (LSPO3) THEN
  ICOD=TFP_O3MX%ICOD
  QFPTYPE%LL(ICOD)=.FALSE.
  QFPTYPE%ILEV(ICOD)=NOPLEV
  DO JLEVP=1,NOPLEV
    QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
  ENDDO
  QFPTYPE%IFIT(ICOD)=1
  QFPTYPE%IGT1(ICOD,1)=IGT1
  IGT1 = IGT1 + NFLEVG
ENDIF

! SV	       
IF (NFPASS > 0) THEN
  DO JVAR=1,NFPASS
    ICOD=TFP_SCVA(JVAR)%ICOD
    QFPTYPE%LL(ICOD)=.FALSE.
    QFPTYPE%ILEV(ICOD)=NOPLEV
    DO JLEVP=1,NOPLEV
      QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
    ENDDO
    QFPTYPE%IFIT(ICOD)=1
    QFPTYPE%IGT1(ICOD,1)=IGT1
    IGT1 = IGT1 + NFLEVG
  ENDDO
ENDIF

IF (2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG /= IGT1-1) THEN
  CALL ABOR1('ECPOS : ERROR ON IGT1')
ENDIF

!    Warning: if LSPRT is .TRUE., then TT0L and TT0M contain the
!             gradients of 'TV' rather than those of T


!*       2.    PREPARATIONS FOR VERTICAL POST-PROCESSING
!              -----------------------------------------

DO J=1, NO3DSP
  IF (M3DSPP(J) == NGRBZ) QFPTYPE%LL(TFP_Z%ICOD)=.TRUE.
  IF (M3DSPP(J) == NGRBMONT) QFPTYPE%LL(TFP_MG%ICOD)=.TRUE. 
  IF (M3DSPP(J) == NGRBT) QFPTYPE%LL(TFP_T%ICOD)=.TRUE.
  IF (M3DSPP(J) == NGRBQ) QFPTYPE%LL(TFP_Q%ICOD)=.TRUE.
  IF (M3DSPP(J) == NGRBW) QFPTYPE%LL(TFP_VV%ICOD)=.TRUE.
  IF (M3DSPP(J) == NGRBVO.OR.M3DSPP(J) == NGRBD) THEN
    QFPTYPE%LL(TFP_U%ICOD)=.TRUE.
    QFPTYPE%LL(TFP_V%ICOD)=.TRUE.
  ENDIF
  IF (M3DSPP(J) == NGRBR) QFPTYPE%LL(TFP_HU%ICOD)=.TRUE.
  DO JVAR=1,NFPASS
    IF (M3DSPP(J) == (300+JVAR)) QFPTYPE%LL(TFP_SCVA(JVAR)%ICOD)=.TRUE.
  ENDDO
ENDDO
DO J=1,NO3DGGP
  IF (M3DGGP(J) == NGRBQ)    QFPTYPE%LL(TFP_Q%ICOD)=.TRUE.
  IF (M3DGGP(J) == NGRBCLWC) QFPTYPE%LL(TFP_W%ICOD)=.TRUE.
  IF (M3DGGP(J) == NGRBCIWC) QFPTYPE%LL(TFP_S%ICOD)=.TRUE.
  IF (M3DGGP(J) == NGRBCC)   QFPTYPE%LL(TFP_CLF%ICOD)=.TRUE.
  IF (M3DGGP(J) == NGRBO3)   QFPTYPE%LL(TFP_O3MX%ICOD)=.TRUE.
ENDDO

! Geopotential 	       
ICOD=TFP_Z%ICOD
IF (QFPTYPE%LL(ICOD)) THEN
  QFPTYPE%ILEV(ICOD)=NOPLEV
  DO JLEVP=1,NOPLEV
    QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
  ENDDO
  QFPTYPE%IFIT(ICOD)=1
  QFPTYPE%IGT1(ICOD,1)=IGT1
  IGT1 = IGT1 + NFLEVG
ENDIF

! relative moisture 	       
ICOD=TFP_HU%ICOD
IF (QFPTYPE%LL(ICOD)) THEN
  QFPTYPE%ILEV(ICOD)=NOPLEV
  DO JLEVP=1,NOPLEV
    QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
  ENDDO
  QFPTYPE%IFIT(ICOD)=1
  QFPTYPE%IGT1(ICOD,1)=IGT1
  IGT1 = IGT1 + NFLEVG
ENDIF

! Vertical velocity omega 	       
ICOD=TFP_VV%ICOD
IF (QFPTYPE%LL(ICOD)) THEN
  QFPTYPE%ILEV(ICOD)=NOPLEV
  DO JLEVP=1,NOPLEV
    QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
  ENDDO
  QFPTYPE%IFIT(ICOD)=1
  QFPTYPE%IGT1(ICOD,1)=IGT1
  IGT1 = IGT1 + NFLEVG
ENDIF

KFLDSGT1 = IGT1-1

!    Warning: if LSPRT is .TRUE., then TT0L and TT0M contain the
!             gradients of 'TV' rather than those of T

!    Now the AUX fields are taken into account, one can define
!    the pointers for grid point water fields

IF (LGPUA) THEN
  IGPAUX = 1
! Q	       
  IF (LGPQ) THEN
    ICOD=TFP_Q%ICOD
    QFPTYPE%LL(ICOD)=.TRUE.
    QFPTYPE%ILEV(ICOD)=NOPLEV
    DO JLEVP=1,NOPLEV
      QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
    ENDDO
    QFPTYPE%IFIT(ICOD)=0
    QFPTYPE%IGT1(ICOD,1)=IGPAUX
    IGPAUX = IGPAUX + NFLEVG
  ENDIF

! Liquid water	       
  IF (LGPL) THEN
    ICOD=TFP_W%ICOD
    QFPTYPE%LL(ICOD)=.TRUE.
    QFPTYPE%ILEV(ICOD)=NOPLEV
    DO JLEVP=1,NOPLEV
      QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
    ENDDO
    QFPTYPE%IFIT(ICOD)=0
    QFPTYPE%IGT1(ICOD,1)=IGPAUX
    IGPAUX = IGPAUX + NFLEVG
  ENDIF

! Ice	       
  IF (LGPI) THEN
    ICOD=TFP_S%ICOD
    QFPTYPE%LL(ICOD)=.TRUE.
    QFPTYPE%ILEV(ICOD)=NOPLEV
    DO JLEVP=1,NOPLEV
      QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
    ENDDO
    QFPTYPE%IFIT(ICOD)=0
    QFPTYPE%IGT1(ICOD,1)=IGPAUX
    IGPAUX = IGPAUX + NFLEVG
  ENDIF

! Cloud fraction	       
  IF (LGPA) THEN
    ICOD=TFP_CLF%ICOD
    QFPTYPE%LL(ICOD)=.TRUE.
    QFPTYPE%ILEV(ICOD)=NOPLEV
    DO JLEVP=1,NOPLEV
      QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
    ENDDO
    QFPTYPE%IFIT(ICOD)=0
    QFPTYPE%IGT1(ICOD,1)=IGPAUX
    IGPAUX = IGPAUX + NFLEVG
  ENDIF

! Ozone mixing ratio	       
  IF (LGPO3) THEN
    ICOD=TFP_O3MX%ICOD
    QFPTYPE%LL(ICOD)=.TRUE.
    QFPTYPE%ILEV(ICOD)=NOPLEV
    DO JLEVP=1,NOPLEV
      QFPTYPE%ILVP(JLEVP,ICOD)=JLEVP
    ENDDO
    QFPTYPE%IFIT(ICOD)=0
    QFPTYPE%IGT1(ICOD,1)=IGPAUX
    IGPAUX = IGPAUX + NFLEVG
  ENDIF
ENDIF

PGT1(KST:KEND,1:NGT1)=_ZERO_
ZAUX(KST:KEND,1:NFGPUA)=_ZERO_


!*       3.    PERFORM VERTICAL POST-PROCESSING
!              --------------------------------

IF (LRPLP.OR.LMSLP) THEN
  CALL POS(CDCONF,KST,KEND,XPLEV,NOPLEV,ZPBL,LLQ,LLSNOWI,&
   &LLSNOWO,VAH,VBH,NFLEVG,ZXOROG,ZITSURF,ZXTSURF,&
   &PUT0  ,PUT0L ,PVIDT0,PVT0  ,PVT0L ,PVORT0,PTT0  ,PTT0L ,&
   &PTT0M ,PQT0  ,PQT0L ,PQT0M ,PLT0  ,PLT0L ,PLT0M ,PIT0  ,&
   &PIT0L ,PIT0M ,PSPT0 ,PSPT0L,PSPT0M,PSVT0 ,PAT0  ,PO3T0 ,PSPD0 ,&
   &PSVD0 ,ZEVT0 ,POROG ,PRCORI,PGM   ,POROGL,POROGM,&
   &PGT1,NGT1,ZAUX,NFGPUA,&
   &ZEXTRA)
ENDIF

IF (LGPUA) THEN
  CALL SC2WRG (GAUXBUF,KPCT,KSTGLO,KST,KEND,ZAUX)
ENDIF

CALL DEALLOCATE_FULLPOS_REQUEST(QFPTYPE)

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE ECPOS
