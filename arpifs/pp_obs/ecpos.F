      SUBROUTINE ECPOS(CDCONF,KST,KEND,KPCT,KSTART,KSTGLO,
     &  PUT0,PVT0,PTT0,PTT0L,PTT0M,PQT0,PVIDT0,PSVT0,PSPT0,
     &  PSPT0L,PSPT0M,PVORT0,PUT0L,PVT0L,PLT0,PIT0,PAT0,PSPD0,PSVD0,
     &  POROG,PRCORI,PGM,PGT1,KFLDSGT1)


      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NFTHER   ,NFPASS   ,
     &            NPROMA   ,NFGPUA   ,NGT1     ,LGPUA    ,LGPQ     ,
     &            LGPL     ,LGPI     ,LGPA     ,LSPQ     ,LSPL     ,
     &            LSPI     ,LSPA     ,NFPAUXB
      USE YOMCT0   , ONLY : LIOGAUX  ,LNHDYN
      USE YOMIOS   , ONLY : NIOGAUX  ,NPCKFGX  ,NEXPBGX
      USE YOMGEM   , ONLY : VBH      ,VAH
      USE YOMPPC   , ONLY : M3DSPP   ,M3DGGP   ,NO3DSP   ,NOPLEV   ,
     &            NO3DGGP  ,LRPLP    ,LMSLP
      USE YOMPPW   , ONLY : XPLEV
      USE YOMGRB   , ONLY : NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBW    ,
     &            NGRBVO   ,NGRBD    ,NGRBR    ,NGRBCLWC ,NGRBCIWC ,
     &            NGRBCC
      USE YOMAUXB  , ONLY : NLENAUXB ,GAUXBUF  ,NSTAAUXB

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
!        KSTART    : start position in computation vector      (input)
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
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      CHARACTER*1 CDCONF

!     ==== MODEL FIELDS ===

      REAL    PUT0(NPROMA,NFLEVG),      PVT0(NPROMA,NFLEVG)
      REAL    PTT0(NPROMA,NFLEVG),      PTT0L(NPROMA,NFLEVG)
      REAL    PTT0M(NPROMA,NFLEVG)
      REAL    PQT0(NPROMA,NFLEVG),      PLT0(NPROMA,NFLEVG)
      REAL    PIT0(NPROMA,NFLEVG),      PAT0(NPROMA,NFLEVG)
      REAL    PVIDT0(NPROMA,NFLEVG),    PVORT0(NPROMA,NFLEVG)
      REAL    PUT0L(NPROMA,NFLEVG),     PVT0L(NPROMA,NFLEVG)
      REAL    PSVT0(NPROMA,NFLEVG,NFPASS)
      REAL    PSPT0(NPROMA),           PSPT0L(NPROMA)
      REAL    PSPT0M(NPROMA)
      REAL    PSPD0(NPROMA,NFLEVG), PSVD0(NPROMA,NFLEVG)
      REAL    POROG(NPROMA), PRCORI(NPROMA), PGM(NPROMA)
      REAL    PGT1(NPROMA,NGT1+NFGPUA)


!     ==== CONTROL VARIABLES ===

      INTEGER IPLEV(NOPLEV)
      LOGICAL LLSCVA(NFPASS)
      INTEGER IOPLEVSV(NFPASS), IPLEVSV(NFLEVG,NFPASS)


!     ==== OTHER POST-PROCESSED FIELDS ===

      REAL   ZSURF1(NPROMA)
      REAL   ZALT1(NPROMA,NFLEVG)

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
      IF (LNHDYN) THEN
        ISPD1= IPTR
        IPTR = IPTR + NFLEVG
        ISVD1= IPTR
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
      LLVVEL = .FALSE.
      LLSHUM = .FALSE.
      LLRHUM = .FALSE.
      LLLWAT = .FALSE.
      LLSNOW = .FALSE.
      LLCLFR = .FALSE.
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

      DO J=1, NO3DSP
        IF (M3DSPP(J).EQ.NGRBZ)                        LLGEOP=.TRUE.
        IF (M3DSPP(J).EQ.NGRBT)                        LLTEMP=.TRUE.
        IF (M3DSPP(J).EQ.NGRBQ)                        LLSHUM=.TRUE.
        IF (M3DSPP(J).EQ.NGRBW)                        LLVVEL=.TRUE.
        IF (M3DSPP(J).EQ.NGRBVO.OR.M3DSPP(J).EQ.NGRBD) LLWIND=.TRUE.
        IF (M3DSPP(J).EQ.NGRBR)                        LLRHUM=.TRUE.
        DO JVAR=1,NFPASS
          IF (M3DSPP(J).EQ.(300+JVAR))             LLSCVA(JVAR)=.TRUE.
        ENDDO
      ENDDO
      DO J=1,NO3DGGP
        IF (M3DGGP(J).EQ.NGRBQ)                        LLSHUM=.TRUE.
        IF (M3DGGP(J).EQ.NGRBCLWC)                     LLLWAT=.TRUE.
        IF (M3DGGP(J).EQ.NGRBCIWC)                     LLSNOW=.TRUE.
        IF (M3DGGP(J).EQ.NGRBCC)                       LLCLFR=.TRUE.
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
          PGT1(JL,JFLD)=0.0
        ENDDO
      ENDDO


!*       3.    PERFORM VERTICAL POST-PROCESSING
!              --------------------------------

      IF (LRPLP.OR.LMSLP.OR.LLFOL.OR.LLSU1.OR.LLSU2.OR.LLSU3.OR.
     &    LLSU4.OR.LLSU5) THEN
        CALL POS(CDCONF,KST,KEND,XPLEV,NOPLEV,NFLEVG,ZPBL,LLQ,LLSNOWI,
     &   LLSNOWO,VAH,VBH,NFLEVG,ZXOROG,ZITSURF,ZXTSURF,ZXTCORR,LLSP,
     &   LMSLP,LLFOL,LLSU1,LLSU2,LLSU3,LLSU4,LLSU5,
     &   LLWIND,LLTEMP,LLGEOP,LLVVEL,LLSHUM,LLRHUM,LLSCVA,LLLWAT,LLSNOW,
     &   LLCLFR,LLTHPW,LLTETA,LLEPTH,LLSTDF,LLSHDF,LLPOTV,LLWEPV,LLPRES,
     &   LLUA01,LLUA02,LLUA03,LLUA04,LLUA05,LLUA06,LLUA07,LLUA08,LLUA09,
     &   LLUA10,LLUA11,LLUA12,LLUA13,LLUA14,LLUA15,LLUA16,
     &   LLLDIV,LLLVOR,LLHVEL,
     &   PUT0,PVT0,PTT0,PTT0L,PTT0M,PQT0,PVIDT0,PSVT0,PSPT0,PSPT0L,
     &  PSPT0M,
     &   PVORT0,PUT0L,PVT0L,PLT0,PIT0,PAT0,PSPD0,PSVD0,POROG,PRCORI,PGM,
     &   NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,IOPLEVSV,NOPLEV,
     &  NOPLEV,
     &   NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,
     &   NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,
     &   NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,NOPLEV,
     &   NOPLEV,
     &   IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEVSV, IPLEV, 
     &  IPLEV,
     &   IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV,
     &   IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV,
     &   IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV, IPLEV,
     &   IPLEV,
     &   PGT1(1,IUT1)   ,PGT1(1,IVT1)   ,PGT1(1,ITT1),
     &   PGT1(1,IQT1)   ,PGT1(1,IGEOPT1),PGT1(1,IRELHT1),
     &   PGT1(1,IVVELPP),PGT1(1,ISVT1)  ,PGT1(1,ISPT1),
     &   PGT1(1,ILT1)   ,PGT1(1,IIT1)   ,PGT1(1,IAT1),
     &   ZALT1,ZSURF1,ZSURF1,ZSURF1,ZSURF1,ZSURF1,ZSURF1,ZALT1,ZALT1,
     &   ZALT1,ZALT1,ZALT1,ZALT1,ZALT1,ZALT1,ZALT1,ZALT1,ZALT1,ZALT1,
     &   ZALT1,ZALT1,ZALT1,ZALT1,ZALT1,ZALT1,ZALT1,ZALT1,ZALT1,ZALT1,
     &   ZALT1,ZALT1,ZALT1,ZALT1,ZSURF1,ZALT1)
      ENDIF

      IF (LGPUA) THEN
        CALL SC2WRG(NPROMA,KPCT,NFPAUXB,NIOGAUX,NDGSA,
     &   GAUXBUF,NLENAUXB,
     &   NSTAAUXB(KPCT)+(KSTGLO-KSTART)*NFPAUXB,LIOGAUX,
     &   KST,KEND,NPCKFGX,NEXPBGX,PGT1(1,IGPAUX))
      ENDIF
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE ECPOS
