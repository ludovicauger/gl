SUBROUTINE ECPOS(CDCONF,KST,KEND,KPCT,KSTGLO,&
                &PUT0 ,PUT0L ,PVIDT0,PVT0 ,PVT0L ,PVORT0,&
                &PTT0 ,PTT0L ,PTT0M ,PQT0 ,PQT0L ,PQT0M ,&
                &PLT0 ,PLT0L ,PLT0M ,PIT0 ,PIT0L ,PIT0M ,&
                &PSPT0,PSPT0L,PSPT0M,PSVT0,PAT0  ,PO3T0 ,PSPD0 ,PSVD0,&
                &POROG,PRCORI,POROGL,POROGM,PGM,PGT1,KFLDSGT1)


#include "tsmbkind.h"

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
!     D. Dent      : 00-04-12 Support for computation of 
!                             Montgomery geopotential in full-pos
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
REAL_B ::    PGT1(NPROMA,NGT1+NFGPUA)
REAL_B ::    POROGL(NPROMA), POROGM(NPROMA)

!     ==== CONTROL VARIABLES ===

INTEGER_M :: IPLEV(NOPLEV)
LOGICAL LLSCVA(NFPASS)
INTEGER_M :: IOPLEVSV(NFPASS), IPLEVSV(NFLEVG,NFPASS)


!     ==== OTHER POST-PROCESSED FIELDS ===

REAL_B ::   ZSURF1(NPROMA)
REAL_B ::   ZALT1(NPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAT1, IO3T1, IGEOPT1, IGPAUX, IGT1, IIT1, ILT1,&
             &IPTR, IQT1, IRELHT1, ISPD1, ISPT1, IST1, &
             &ISVD1, ISVT1, ITOTGT1, ITT1, IUT1, IVT1, &
             &IVVELPP, IWT1, J, JFLD, JL, JLEV, JVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCLFR, LLEPTH, LLFOL, LLGEOP, LLHVEL, LLLDIV,&
           &LLLNSP, LLLVOR, LLLWAT, LLPDEP, LLPOTV, LLPRES, &
           &LLQ, LLRHUM, LLSHDF, LLSHUM, LLSNOW, LLSNOWI, &
           &LLSNOWO, LLSP, LLSTDF, LLSU1, LLSU2, LLSU3, &
           &LLSU4, LLSU5, LLTEMP, LLTETA, LLTHPW, LLUA01, &
           &LLUA02, LLUA03, LLUA04, LLUA05, LLUA06, LLUA07, &
           &LLUA08, LLUA09, LLUA10, LLUA11, LLUA12, LLUA13, &
           &LLUA14, LLUA15, LLUA16, LLVDIV, LLVVEL, LLWEPV, &
           &LLWIND, LLWVEL, LLWWS , LLMG  , LLO3

!     LOCAL REAL SCALARS
REAL_B :: ZEXTRA, ZITSURF, ZPBL, ZXOROG, ZXTCORR, ZXTSURF


INTERFACE
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------


!*       1.    COMPUTE POINTERS
!              ----------------


!    The optional pointers are set to 1 to avoid false alarms
!    with the "f90 -Rabc"
IGPAUX=1
IQT1=1
IO3T1=1
IWT1=1
IST1=1
ILT1=1
IIT1=1
IAT1=1
ISPD1=1
ISVD1=1
!    The basic pointers are set
IGT1 = 1
IUT1 = IGT1
IVT1 = IUT1 + NFLEVG
ISPT1= IVT1 + NFLEVG
ITT1 = ISPT1+ 1
IPTR = ITT1 + NFLEVG
IF (LSPQ) THEN
  IQT1 = IPTR
  IPTR = IPTR + NFLEVG
ENDIF
IF (LSPL) THEN
  IWT1 = IPTR
  IPTR = IPTR + NFLEVG
ENDIF
IF (LSPI) THEN
  IST1 = IPTR
  IPTR = IPTR + NFLEVG
ENDIF
IF (LSPA) THEN
  IAT1 = IPTR
  IPTR = IPTR + NFLEVG
ENDIF
ISVT1 = IPTR
KFLDSGT1 = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG

!JPH  IGEOPT1 = IGT1   + KFLDSGT1
!JPH  KFLDSGT1 = KFLDSGT1+ NFLEVG
!JPH  IRELHT1 = IGT1   + KFLDSGT1
!JPH  KFLDSGT1 = KFLDSGT1+ NFLEVG
!JPH  IVVELPP = IGT1   + KFLDSGT1
!JPH  KFLDSGT1 = KFLDSGT1+ NFLEVG
!JPH  ITOTGT1  = KFLDSGT1

!    Warning: if LSPRT is .TRUE., then TT0L and TT0M contain the
!             gradients of 'TV' rather than those of T

!JPH  IF (LGPUA) THEN
!JPH     IGPAUX = 1+KFLDSGT1
!JPH     IPTR   = IGPAUX
!JPH     IF (LGPQ) THEN
!JPH        IQT1 = IPTR
!JPH        IPTR = IPTR+NOPLEV
!JPH        ITOTGT1 = ITOTGT1+ NFLEVG
!JPH     ENDIF
!JPH     IF (LGPL) THEN
!JPH        ILT1 = IPTR
!JPH        IPTR = IPTR+NOPLEV
!JPH        ITOTGT1 = ITOTGT1+ NFLEVG
!JPH     ENDIF
!JPH     IF (LGPI) THEN
!JPH        IIT1 = IPTR
!JPH        IPTR = IPTR+NOPLEV
!JPH        ITOTGT1 = ITOTGT1+ NFLEVG
!JPH     ENDIF
!JPH     IF (LGPA) THEN
!JPH        IAT1 = IPTR
!JPH        IPTR = IPTR+NOPLEV
!JPH        ITOTGT1 = ITOTGT1+ NFLEVG
!JPH     ENDIF
!JPH  ENDIF

!*       2.    PREPARATIONS FOR VERTICAL POST-PROCESSING
!              -----------------------------------------


LLWIND = .FALSE.
LLTEMP = .FALSE.
LLGEOP = .FALSE.
LLMG   = .FALSE.
LLVVEL = .FALSE.
LLSHUM = .FALSE.
LLRHUM = .FALSE.
LLLWAT = .FALSE.
LLSNOW = .FALSE.
LLCLFR = .FALSE.
LLO3   = .FALSE.
DO JVAR=1,NFPASS
  LLSCVA(JVAR)=.FALSE.
ENDDO

LLFOL=.FALSE.
LLSU1=.FALSE.
LLSU2=.FALSE.
LLSU3=.FALSE.
LLSU4=.FALSE.
LLSU5=.FALSE.
LLSP =.FALSE.
LLLNSP =.FALSE.
LLWWS=.FALSE.
LLTHPW = .FALSE.
LLTETA = .FALSE.
LLEPTH = .FALSE.
LLSTDF = .FALSE.
LLSHDF = .FALSE.
LLPOTV = .FALSE.
LLWEPV = .FALSE.
LLPRES = .FALSE.
LLUA01 = .FALSE.
LLUA02 = .FALSE.
LLUA03 = .FALSE.
LLUA04 = .FALSE.
LLUA05 = .FALSE.
LLUA06 = .FALSE.
LLUA07 = .FALSE.
LLUA08 = .FALSE.
LLUA09 = .FALSE.
LLUA10 = .FALSE.
LLUA11 = .FALSE.
LLUA12 = .FALSE.
LLUA13 = .FALSE.
LLUA14 = .FALSE.
LLUA15 = .FALSE.
LLUA16 = .FALSE.
LLLDIV = .FALSE.
LLLVOR = .FALSE.
LLHVEL = .FALSE.
LLPDEP = .FALSE.
LLVDIV = .FALSE.
LLWVEL = .FALSE.

DO J=1, NO3DSP
  IF (M3DSPP(J) == NGRBZ)                        LLGEOP=.TRUE.
  IF (M3DSPP(J) == NGRBMONT)                     LLMG  =.TRUE.
  IF (M3DSPP(J) == NGRBT)                        LLTEMP=.TRUE.
  IF (M3DSPP(J) == NGRBQ)                        LLSHUM=.TRUE.
  IF (M3DSPP(J) == NGRBW)                        LLVVEL=.TRUE.
  IF (M3DSPP(J) == NGRBVO.OR.M3DSPP(J) == NGRBD) LLWIND=.TRUE.
  IF (M3DSPP(J) == NGRBR)                        LLRHUM=.TRUE.
  DO JVAR=1,NFPASS
    IF (M3DSPP(J) == (300+JVAR))             LLSCVA(JVAR)=.TRUE.
  ENDDO
ENDDO
DO J=1,NO3DGGP
  IF (M3DGGP(J) == NGRBQ)                        LLSHUM=.TRUE.
  IF (M3DGGP(J) == NGRBCLWC)                     LLLWAT=.TRUE.
  IF (M3DGGP(J) == NGRBCIWC)                     LLSNOW=.TRUE.
  IF (M3DGGP(J) == NGRBCC)                       LLCLFR=.TRUE.
  IF (M3DGGP(J) == NGRBO3)                       LLO3  =.TRUE.
ENDDO

DO JLEV=1,NOPLEV
  IPLEV(JLEV)=JLEV
ENDDO

DO JVAR=1,NFPASS
  IOPLEVSV(JVAR)=NOPLEV
  DO JLEV=1,IOPLEVSV(JVAR)
    IPLEVSV(JLEV,JVAR)=JLEV
  ENDDO
ENDDO

IGEOPT1=1
IF (LLGEOP) THEN
  IGEOPT1 = IGT1   + KFLDSGT1
  KFLDSGT1 = KFLDSGT1+ NFLEVG
ENDIF
IRELHT1=1
IF (LLRHUM) THEN
  IRELHT1 = IGT1   + KFLDSGT1
  KFLDSGT1 = KFLDSGT1+ NFLEVG
ENDIF
IVVELPP=1
IF (LLVVEL) THEN
  IVVELPP = IGT1   + KFLDSGT1
  KFLDSGT1 = KFLDSGT1+ NFLEVG
ENDIF
ITOTGT1  = KFLDSGT1

!    Warning: if LSPRT is .TRUE., then TT0L and TT0M contain the
!             gradients of 'TV' rather than those of T

!    Now the AUX fields are taken into account, one can define
!    the pointers for grid point water fields
IF (LGPUA) THEN
  IGPAUX = 1+KFLDSGT1
  IPTR   = IGPAUX
  IF (LGPQ) THEN
    IQT1 = IPTR
    IPTR = IPTR+NOPLEV
    ITOTGT1 = ITOTGT1+ NFLEVG
  ENDIF
  IF (LGPO3) THEN
    IO3T1 = IPTR
    IPTR = IPTR+NOPLEV
    ITOTGT1 = ITOTGT1+ NFLEVG
  ENDIF
  IF (LGPL) THEN
    ILT1 = IPTR
    IPTR = IPTR+NOPLEV
    ITOTGT1 = ITOTGT1+ NFLEVG
  ENDIF
  IF (LGPI) THEN
    IIT1 = IPTR
    IPTR = IPTR+NOPLEV
    ITOTGT1 = ITOTGT1+ NFLEVG
  ENDIF
  IF (LGPA) THEN
    IAT1 = IPTR
    IPTR = IPTR+NOPLEV
    ITOTGT1 = ITOTGT1+ NFLEVG
  ENDIF
ENDIF

DO JFLD=1,ITOTGT1
  DO JL=KST,KEND
    PGT1(JL,JFLD)=_ZERO_
  ENDDO
ENDDO


!*       3.    PERFORM VERTICAL POST-PROCESSING
!              --------------------------------

IF (LRPLP.OR.LMSLP.OR.LLFOL.OR.LLSU1.OR.LLSU2.OR.LLSU3.OR.&
    &LLSU4.OR.LLSU5.OR.LLWWS) THEN
  CALL POS(CDCONF,KST,KEND,XPLEV,NOPLEV,NFLEVG,ZPBL,LLQ,LLSNOWI,&
   &LLSNOWO,VAH,VBH,NFLEVG,ZXOROG,ZITSURF,ZXTSURF,ZXTCORR,LLSP,&
   &LLLNSP,LMSLP,LLFOL,LLSU1,LLSU2,LLSU3,LLSU4,LLSU5,LLWWS,&
   &LLWIND,LLTEMP,LLGEOP,LLVVEL,LLSHUM,LLRHUM,LLSCVA,LLLWAT,LLSNOW,&
   &LLCLFR,LLO3,LLTHPW,LLTETA,LLEPTH,LLSTDF,LLSHDF,LLPOTV,LLWEPV,LLPRES,&
   &LLUA01,LLUA02,LLUA03,LLUA04,LLUA05,LLUA06,LLUA07,LLUA08,LLUA09,&
   &LLUA10,LLUA11,LLUA12,LLUA13,LLUA14,LLUA15,LLUA16,LLPDEP,LLVDIV,&
   &LLWVEL,LLLDIV,LLLVOR,LLHVEL,&
   &LLMG  ,&
   &PUT0  ,PUT0L ,PVIDT0,PVT0  ,PVT0L ,PVORT0,PTT0  ,PTT0L ,&
   &PTT0M ,PQT0  ,PQT0L ,PQT0M ,PLT0  ,PLT0L ,PLT0M ,PIT0  ,&
   &PIT0L ,PIT0M ,PSPT0 ,PSPT0L,PSPT0M,PSVT0 ,PAT0  ,PO3T0 ,PSPD0 ,&
   &PSVD0 ,ZEVT0 ,POROG ,PRCORI,PGM   ,POROGL,POROGM,&
   &NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,IOPLEVSV,NOPLEV,&
   &NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,&
   &NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,&
   &NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,&
   &NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,&
   &IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEVSV, IPLEV, &
   &IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV,&
   &IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV,&
   &IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV,&
   &IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV,&
   &ZSURF1         ,ZSURF1        ,PGT1(1,ISPT1) ,ZSURF1         ,&
   &ZSURF1         ,ZSURF1        ,ZSURF1         ,&
   &ZSURF1         ,ZSURF1        ,ZSURF1         ,&
   &PGT1(1,IUT1)   ,PGT1(1,IVT1)  ,PGT1(1,ITT1)   ,PGT1(1,IGEOPT1),&
   &PGT1(1,IVVELPP),PGT1(1,IQT1)  ,PGT1(1,IRELHT1),PGT1(1,ISVT1)  ,&
   &PGT1(1,ILT1)   ,PGT1(1,IIT1)  ,PGT1(1,IAT1)   ,PGT1(1,IO3T1)  ,&
   &ZALT1          ,ZALT1         ,ZALT1          ,ZALT1          ,&
   &ZALT1          ,ZALT1         ,ZALT1          ,ZALT1          ,&
   &ZALT1          ,ZALT1         ,ZALT1          ,ZALT1          ,&
   &ZALT1          ,ZALT1         ,ZALT1          ,ZALT1          ,&
   &ZALT1          ,ZALT1         ,ZALT1          ,ZALT1          ,&
   &ZALT1          ,ZALT1         ,ZALT1          ,ZALT1          ,&
   &ZALT1          ,ZALT1         ,ZALT1          ,ZALT1          ,&
   &ZALT1          ,ZALT1         ,ZALT1 ,&
   &ZEXTRA)
ENDIF

IF (LGPUA) THEN
  CALL SC2WRG (GAUXBUF,KPCT,KSTGLO,KST,KEND, &
                 & PGT1(:,IGPAUX:IGPAUX+NFPAUXB-1))
ENDIF
!     ------------------------------------------------------------------
RETURN
END SUBROUTINE ECPOS
