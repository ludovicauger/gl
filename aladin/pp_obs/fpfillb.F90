SUBROUTINE FPFILLB(KST,KEND,KFPROMA,KFPCT,KSTAFPB,PFP,&
 &KDIM,PRFP,KSTAAUX,PFPAUX,PCBUF1,KLEN1,CDCONF,CDNAME)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAL   ,NFPPHYB  ,NFPDYNB
USE YOMFPIOS , ONLY : NPCKFFPD ,&
                      &NEXPBFPD ,&
                      &NPCKFFPP ,NEXPBFPP
USE YOMAFN   , ONLY : CNAMPDS  ,CNAMCDS  ,CNAMXDS  ,CNST     ,TFP_SP   ,&
           &CNDST    ,CNSSW    ,CNFSSW   ,CNDSW    ,CNFDSW   ,CNSD     ,&
           &CNX2T    ,CNX2RH   ,CNACOT   ,CNDPAT   ,CNSDOG
USE YOMFPC   , ONLY : NFPCLI   ,WSXI     ,WDXI
USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB
USE PTRFP4   , ONLY : NFLDFPP
USE YOMFP4L  , ONLY : NDYNFPL, NGT0FPL, NGT03FPL, NSPAFPL,&
                     &NSPDFPL,NAUX3FPL, NFLDFPL
USE PTRFPB2  , ONLY : NFPVT0   ,MATS0    ,MAHS0    ,MADOU    ,MADOV
USE YOMFPSC2 , ONLY : NFPROMAL ,NFPTBSRL
USE YOMRFPDS , ONLY : NRFPOS   ,MFPLSMO  ,MFPCSTO  ,MFPCSWO  ,MFPSDO   ,&
                     &MFPDSTO  ,MFPDSWO  ,MFPDEVO  ,MFPANIO  ,MFPDIRO  ,&
                     &MFPIVEGO ,MFPARGO  ,MFPSABO  ,MFPD2O 
USE YOMPHY  , ONLY  : LHMTO
USE YOMFPEZO, ONLY  : GFPAUXBUF,NLENAUXFPBL

#ifdef DOC
!**** *FPFILLB*  - FULL-POS:
!               PREPARATION FOR BIPERIODICIZATION OF FULLPOS FIELDS
!               OR FIELDS IN E923
!               corrections before biperiodicization
!        EXPLICIT ARGUMENTS
!        --------------------
!                KST    :(input) first point of computation
!                KEND   :(input) last point of computation
!                KFPROMA:(input) length of one field
!                KFPCT  :(input) packet number
!                KSTAFPB:(input) starting address in buffer
!                PFP    :(input) array to be biperiodicized (dyn or phys)
!                KDIM   :(input) max num of fields in PFP
!                PRFP   :(input) array of output climate fields
!                KSTAAUX:(input) starting address in aux buffer
!                PFPAUX :(input) array of auxilliary fields
!                PCBUF1 :(output) corrected dyn or phys buffer
!                KLEN1  :(input) length of buffer
!                CDCONF :(input) 'D' for dyn 'P' for phys fields 'C' for e923
!                CDNAME:(input) array of names of climate fields in E923
!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     Calls SC2WRG, ACSOLW, CVLANISO
!     Is called by EPOS
!     AUTHOR.
!     -------
!        G. Radnoti

!     MODIFICATIONS.
!     --------------
!        980909 ORIGINAL
!        990315 D. Giard (Wdf,Wsf,ACSOLW)
!        001109 D. Giard (cleaning)
!       00-11-02 R. Randriamampianina remove one argument (KIOFP)
!    R. El Khatib : 00-08-18 derived type
!     ------------------------------------------------------------------

#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KST,KEND,KFPROMA,KFPCT,KSTAFPB,KDIM,KSTAAUX,KLEN1,KIOFP

REAL_B :: PCBUF1(KLEN1)
REAL_B :: PFP(KFPROMA,KDIM)
REAL_B :: PRFP(NFPROMAL,NRFPOS),PFPAUX(NFPROMAL,NFPVT0)
CHARACTER*1 CDCONF
CHARACTER*16 CDNAME(KDIM)

REAL_B :: ZWFC(NFPROMAL),ZWPMX(NFPROMAL),ZWSAT(NFPROMAL),&
         &ZWSMX(NFPROMAL),ZWWILT(NFPROMAL),ZDUMM(NFPROMAL),&
         &ZFP(KFPROMA,KDIM)
CHARACTER*7 CLLOCK

CHARACTER*16 CL2FIELD

!     LOCAL INTEGER SCALARS
INTEGER_M :: IANI, IDIR, IFLD, ISTO, JF1, JF2, JFLD, JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCONV, LLHMT, LLU, LLV

!     LOCAL REAL SCALARS
REAL_B :: Z1SWDX, Z1SWSX, ZDUM


INTERFACE
#include "sc2wrgfp.h"
END INTERFACE

! Filling PCBUF1 with dynamical fields

IF  (CDCONF == 'D') THEN
!  Overwriting Ps by logPs
  DO JFLD=1,NDYNFPL
    IF(NFLDFPL(JFLD) == TFP_SP%ICOD)&
     &PFP(KST:KEND,JFLD)=LOG(PFP(KST:KEND,JFLD))
  ENDDO
  CALL SC2WRGFP(NFPROMAL,KFPCT,NFPDYNB,NDGSAL,&
   &PCBUF1,KLEN1,KSTAFPB,1,KST,KEND,&
   &NPCKFFPD,NEXPBFPD,PFP)
ENDIF


! Filling PCBUF1 and PCBUF2 with physical fields + auxilliary surface fields + fluxes

IF (CDCONF == 'P') THEN
  DO JFLD=1,NPHYFPB
    CL2FIELD=CNAMPDS(NFLDFPP(JFLD))
!  anomaly Ts-Ts*
    IF (NFPCLI > 1.AND.CL2FIELD == CNST) THEN
      DO JROF=KST,KEND
        PFP(JROF,JFLD)=PFP(JROF,JFLD)-PRFP(JROF,MFPCSTO)
      ENDDO
    ENDIF
!  Tp-Ts or Tp-Ts*
    IF (CL2FIELD == CNDST) THEN
      IF (NFPCLI <= 1) THEN
        IF (MATS0 <= 0)&
         &CALL ABOR1 &
         &(' Ts not in auxilliary, Tds requested!!, and NFPCLI<2')
        DO JROF=KST,KEND
          PFP(JROF,JFLD)=PFP(JROF,JFLD)-PFPAUX(JROF,MATS0)
        ENDDO
      ELSE
        DO JROF=KST,KEND
          PFP(JROF,JFLD)=PFP(JROF,JFLD)-PRFP(JROF,MFPDSTO)
        ENDDO
      ENDIF
    ENDIF
! Ws/wsmax or anomaly of Ws/wsmax or ISBA
    IF (CL2FIELD == CNSSW) THEN
      Z1SWSX=_ONE_/WSXI
      IF (NFPCLI <= 1) THEN
        DO JROF=KST,KEND
          PFP(JROF,JFLD)=PFP(JROF,JFLD)*Z1SWSX
        ENDDO
      ELSEIF (NFPCLI == 2) THEN
        DO JROF=KST,KEND
          PFP(JROF,JFLD)=PFP(JROF,JFLD)*Z1SWSX-PRFP(JROF,MFPCSWO)
        ENDDO
      ELSE
        LLHMT=.FALSE.
        CLLOCK='ACSOLW '
        CALL ACSOLW(KST,KEND,NFPROMAL,PRFP(1,MFPARGO),&
                   &PRFP(1,MFPD2O),PRFP(1,MFPLSMO),PRFP(1,MFPIVEGO),&
                   &PRFP(1,MFPSABO),LLHMT,&
                   &ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK)
        DO JROF=KST,KEND
          PFP(JROF,JFLD)=PFP(JROF,JFLD)/ZWSMX(JROF)- PRFP(JROF,MFPCSWO)
        ENDDO
      ENDIF
    ENDIF
! Wsf or Wsf/Wsmax
    IF (CL2FIELD == CNFSSW) THEN
      IF (NFPCLI > 2) THEN
        LLHMT=.FALSE.
        CLLOCK='ACSOLW '
        CALL ACSOLW(KST,KEND,NFPROMAL,PRFP(1,MFPARGO),&
                   &PRFP(1,MFPD2O),PRFP(1,MFPLSMO),PRFP(1,MFPIVEGO),&
                   &PRFP(1,MFPSABO),LLHMT,&
                   &ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK)
        DO JROF=KST,KEND
          PFP(JROF,JFLD)=PFP(JROF,JFLD)/ZWSMX(JROF)
        ENDDO
      ENDIF
    ENDIF
! Wd/wdmax or anomaly of Wd/wdmax or ISBA
    IF (CL2FIELD == CNDSW) THEN
      Z1SWDX=_ONE_/WDXI
      IF (NFPCLI <= 1) THEN
        DO JROF=KST,KEND
          PFP(JROF,JFLD)=PFP(JROF,JFLD)*Z1SWDX
        ENDDO
      ELSEIF (NFPCLI == 2) THEN
        DO JROF=KST,KEND
          PFP(JROF,JFLD)=PFP(JROF,JFLD)*Z1SWDX- PRFP(JROF,MFPDSWO)
        ENDDO
      ELSE
        LLHMT=.FALSE.
        CLLOCK='ACSOLW '
        CALL ACSOLW(KST,KEND,NFPROMAL,PRFP(1,MFPARGO),&
                   &PRFP(1,MFPD2O),PRFP(1,MFPLSMO),PRFP(1,MFPIVEGO),&
                   &PRFP(1,MFPSABO),LLHMT,&
                   &ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK)
        DO JROF=KST,KEND
          PFP(JROF,JFLD)=PFP(JROF,JFLD)/ZWPMX(JROF)- PRFP(JROF,MFPDSWO)
        ENDDO
      ENDIF
    ENDIF
! Wdf or Wdf/Wdmax
    IF (CL2FIELD == CNFDSW) THEN
      IF (NFPCLI > 2) THEN
        LLHMT=.FALSE.
        CLLOCK='ACSOLW '
        CALL ACSOLW(KST,KEND,NFPROMAL,PRFP(1,MFPARGO),&
                   &PRFP(1,MFPD2O),PRFP(1,MFPLSMO),PRFP(1,MFPIVEGO),&
                   &PRFP(1,MFPSABO),LLHMT,&
                   &ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK)
        DO JROF=KST,KEND
          PFP(JROF,JFLD)=PFP(JROF,JFLD)/ZWPMX(JROF)
        ENDDO
      ENDIF
    ENDIF
! Snow depth anomaly
    IF (CL2FIELD == CNSD.AND.NFPCLI > 1) THEN
      DO JROF=KST,KEND
        PFP(JROF,JFLD)=PFP(JROF,JFLD)- PRFP(JROF,MFPSDO)
      ENDDO
    ENDIF
    IF (CL2FIELD == 'SURF.U.ANISO.DIR') THEN
! convolution of anisotropy&angle of sub-grid scale orography
      LLCONV=.TRUE.
      LLU=.TRUE.
      LLV=.FALSE.
      IF (NFPCLI >= 1) THEN
        CALL CVLANISO(KST,KEND,NFPROMAL,LLCONV,LLU,LLV,&
                     &PRFP(1,MFPANIO),PRFP(1,MFPDIRO),&
                     &PFP(1,JFLD),ZDUMM,PRFP(1,MFPDEVO))
      ELSEIF (MADOU > _ZERO_) THEN
        PFP(KST:KEND,JFLD)=PFPAUX(KST:KEND,MADOU)
      ELSE
        CALL ABOR1('subgrid orog. params not in clim and in aux')
      ENDIF
    ENDIF
    IF (CL2FIELD == 'SURF.V.ANISO.DIR') THEN
! convolution of anisotropy&angle of sub-grid scale orography
      LLCONV=.TRUE.
      LLU=.FALSE.
      LLV=.TRUE.
      IF (NFPCLI >= 1) THEN
        CALL CVLANISO(KST,KEND,NFPROMAL,LLCONV,LLU,LLV,&
                     &PRFP(1,MFPANIO),PRFP(1,MFPDIRO),&
                     &ZDUMM,PFP(1,JFLD),PRFP(1,MFPDEVO))
      ELSEIF (MADOV > 0) THEN
        PFP(KST:KEND,JFLD)=PFPAUX(KST:KEND,MADOV)
      ELSE
        CALL ABOR1('subgrid orog. params not in clim and in aux')
      ENDIF
    ENDIF
    IF (CL2FIELD == 'SURFHUMI.RELATIV') THEN
      IF (MAHS0 <= 0)CALL ABOR1(' HUs not in auxilliary')
      DO JROF=KST,KEND
        PFP(JROF,IFLD)=PFPAUX(JROF,MAHS0)
      ENDDO
    ENDIF
  ENDDO

!  Instantaneous fluxes
  IFLD=MAX(0,NPHYFPB) + MAX(0,NCFUFPB)
  DO JFLD=1,NXFUFPB
    IFLD=IFLD+1
    CL2FIELD=CNAMXDS(NFLDFPP(IFLD))
! T2m-Ts
    IF (CL2FIELD == CNX2T.AND.LHMTO) THEN
      IF (MATS0 <= 0)CALL ABOR1(' Ts not in auxilliary for T2m')
      DO JROF=KST,KEND
        PFP(JROF,IFLD)=PFP(JROF,IFLD)-PFPAUX(JROF,MATS0)
      ENDDO
    ENDIF
!HU2m-HUs
    IF (CL2FIELD == CNX2RH.AND.LHMTO) THEN

      IF (MAHS0 <= 0)CALL ABOR1(' HUs not in auxilliary for HU2m')
      DO JROF=KST,KEND
        PFP(JROF,IFLD)=PFP(JROF,IFLD)-PFPAUX(JROF,MAHS0)
      ENDDO
    ENDIF
  ENDDO
  CALL SC2WRGFP(NFPROMAL,KFPCT,NFPPHYB,NDGSAL,&
   &PCBUF1,KLEN1,KSTAFPB,1,KST,KEND,&
   &NPCKFFPP,NEXPBFPP,PFP)

! Fill auxilliary buffer
  DO JFLD=1,NFPVT0
! Ts - Ts*
    IF (JFLD == MATS0.AND.NFPCLI > 1) THEN
      DO JROF=KST,KEND
        PFPAUX(JROF,JFLD)=PFPAUX(JROF,JFLD)-PRFP(JROF,MFPCSTO)
      ENDDO
    ENDIF
! convolution of anisotropy&angle of sub-grid scale orography
    IF (JFLD == MADOU) THEN
      LLCONV=.TRUE.
      LLU=.TRUE.
      LLV=.FALSE.
      IF (NFPCLI >= 1) THEN
        CALL CVLANISO(KST,KEND,NFPROMAL,LLCONV,LLU,LLV,&
                     &PRFP(1,MFPANIO),PRFP(1,MFPDIRO),&
                     &PFPAUX(1,JFLD),ZDUMM,PRFP(1,MFPDEVO))
      ENDIF
    ENDIF
    IF (JFLD == MADOV) THEN
! convolution of anisotropy&angle of sub-grid scale orography
      LLCONV=.TRUE.
      LLU=.FALSE.
      LLV=.TRUE.
      IF (NFPCLI >= 1) THEN
        CALL CVLANISO(KST,KEND,NFPROMAL,LLCONV,LLU,LLV,&
                     &PRFP(1,MFPANIO),PRFP(1,MFPDIRO),&
                     &ZDUMM,PFPAUX(1,JFLD),PRFP(1,MFPDEVO))
      ENDIF
    ENDIF
  ENDDO
  CALL SC2WRGFP(NFPROMAL,KFPCT,NFPVT0,NDGSAL,&
   &GFPAUXBUF,NLENAUXFPBL,KSTAAUX,1,KST,KEND,&
             &NPCKFFPP,NEXPBFPP,PFPAUX)
ENDIF


IF (CDCONF == 'C') THEN
  IANI=-999
  IDIR=-999
  ISTO=-999
  DO JF1=1,KDIM
    IF (CDNAME(JF1) == CNDST) THEN
      DO JF2=1,KDIM
        IF (CDNAME(JF2) == CNST) THEN
!  Tp-Ts
          DO JROF=KST,KEND
            PFP(JROF,JF1)=PFP(JROF,JF1)-PFP(JROF,JF2)
          ENDDO
        ENDIF
      ENDDO
    ENDIF
    IF (CDNAME(JF1) == CNACOT) IANI=JF1
    IF (CDNAME(JF1) == CNDPAT) IDIR=JF1
    IF (CDNAME(JF1) == CNSDOG) ISTO=JF1
  ENDDO
  IF (IANI /= -999.AND.IDIR /= -999.AND.ISTO /= -999) THEN
! convolution of anisotropy&angle of sub-grid scale orography
    ZFP=PFP
    LLCONV=.TRUE.
    LLU=.TRUE.
    LLV=.TRUE.
    CALL CVLANISO(KST,KEND,KFPROMA,LLCONV,LLU,LLV,&
                 &ZFP(1,IANI),ZFP(1,IDIR),&
                 &PFP(1,IANI),PFP(1,IDIR),PFP(1,ISTO))
  ENDIF
ENDIF

RETURN
END SUBROUTINE FPFILLB
