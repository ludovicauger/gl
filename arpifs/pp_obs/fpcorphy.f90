SUBROUTINE FPCORPHY(KST,KEND,KFPROMA,KFIELDS,KFLDROW,PROW,KAUX,&
                    &PAUX,KCLI,PCLI,CDNAME,LDUSE)


#include "tsmbkind.h"

USE YOMAFN   , ONLY : CNLSM    ,CNST     ,CNDST    ,CNCVGW   ,&
            &CNSSW    ,CNDSW    ,CNSD     ,CNSR     ,CNCUGW   ,&
            &CNAL     ,CNEMIS   ,CNSDOG   ,CNVEG    ,CNSWL1   ,&
            &CNSWL2   ,CNSWL3   ,CNSWL4   ,CNSRC    ,CNASQ    ,&
            &CNCHAR   ,CNCLSP   ,CNCCP    ,CNCLSS   ,&
            &CNCCSF   ,CNCSSR   ,CNCTSR   ,CNXTCC   ,CNX2T    ,&
            &CNX2RH   ,CNXCCC   ,CNXHCC   ,CNXMCC   ,CNXLCC   ,&
            &CNXX2T   ,CNXN2T   ,CNXLSP   ,CNXCP    ,CNXLSS   ,&
            &CNXCSF   ,CNXSSR   ,CNXTSR   ,CNIVEG   ,CNALSN   ,&
            &CNSNDE   ,CNFDSW   ,CNCUSS   ,CNCVSS   ,CNFIS    ,&
            &CNDPAT   ,CND2     ,CNARG    ,CNSAB    ,CNRSMIN  ,&
            &CNLAN    ,CNCDSW   ,CNCSSW   ,CNRDSW   ,CNBSR    ,&
            &CNZ0H    ,CNLAI
USE YOMFPC   , ONLY : WSXO     ,WDXO     ,NFPCLI
USE YOMCST   , ONLY : RG       ,RTT
USE YOMSTA   , ONLY : RDTDZ1
USE YOMPHY1  , ONLY : ALBMAX   ,ALBMIN   ,RHOMAX   ,RHOMIN   ,GWPIMX
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMRFPDS , ONLY : MFPLSMO  ,MFPFISO  ,MFPCSTO  ,MFPCSWO  ,&
            &MFPSDO   ,MFPDSTO  ,MFPDSWO  ,MFPIVEGO ,MFPARGO  ,&
            &MFPSABO  ,MFPD2O   ,MFPVEGO  ,MFPGZ0O  ,MFPBSRO
USE PTRFPB2  , ONLY : MATS0    ,MAHS0    ,MAFIS    ,MAACT    ,MASDO
USE YOMCLI   , ONLY : SMASK    ,SZZ0N    ,SALBN    ,SALBX    ,&
            &SALBM    ,SEMIN    ,SEMIX    ,SEMIM    ,SDEPN    ,&
            &SDEPX    ,SARGN    ,SARGX    ,SSABN    ,SSABX    ,&
            &SRSMN    ,SRSMX    ,SZZ0M

#ifdef DOC

!**** *FPCORPHY*  - FULL-POS corrector on physical fields after 
!                   horizontal interpolations

!     PURPOSE.
!     --------
!        To correct physical fields after the horizontal interpolations or
!        biperiodicisations that may create overshoots, 
!        or to recover the requested fields after relative interpolations or
!        biperiodicisations.

!**   INTERFACE.
!     ----------
!       *CALL* *FPCORPHY*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KST    : first output point in row
!         KEND   : last output point in row
!         KFPROMA: length of the output row
!         KFIELDS   : number of fields to correct in output row
!         KFLDROW: total number of fields in output row
!         KAUX   : number of fields in auxilary row
!         PAUX   : auxilary fields row
!         KCLI   : number of fields in climatology row
!         PCLI   : climatology fields row
!         CDNAME : field names
!         LDUSE  : .TRUE. to use the auxilary buffer

!        OUTPUT:
!         PROW  : output row for physics

!        IMPLICIT ARGUMENTS
!        --------------------
!          None

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       FPHOR12

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-09-07 from FPINTPHY
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLDROW



INTEGER_M,  INTENT(IN) :: KST, KEND, KFPROMA, KFIELDS, KAUX, KCLI
REAL_B,     INTENT(IN) :: PAUX(KFPROMA,KAUX), PCLI(KFPROMA,KCLI)
CHARACTER,INTENT(IN) :: CDNAME(KFIELDS)*16
LOGICAL,  INTENT(IN) :: LDUSE

REAL_B,  INTENT(OUT) :: PROW(KFPROMA,KFLDROW)

!     ZTT   : Threshold
!     ZSCAL : scaling factor
!     ZMIN  : minimum value of the field
!     ZMAX  : maximum value of the field
!     ZSEA  : field value over sea
!     ZLSM  : land-sea mask

REAL_B :: ZTT(KFPROMA), ZSCAL(KFPROMA), ZMIN(KFPROMA), ZMAX(KFPROMA)
REAL_B :: ZSEA(KFPROMA), ZLSM (KFPROMA)

!     ISBA arrays : 
CHARACTER CLLOCK*7
REAL_B :: ZC1   (KFPROMA), ZC2   (KFPROMA), ZC3  (KFPROMA),&
     &ZCG   (KFPROMA), ZCN   (KFPROMA), ZCT  (KFPROMA),&
     &ZNEIJG(KFPROMA), ZNEIJV(KFPROMA), ZWFC (KFPROMA),&
     &ZWPMX (KFPROMA), ZWSEQ (KFPROMA), ZWSMX(KFPROMA),&
     &ZWWILT(KFPROMA), ZSNDE (KFPROMA), ZGEL (KFPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAACT, IAFIS, IAHS0, IASDO, IATS0, ICOR, JF, JI

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLHMT

!     LOCAL REAL SCALARS
REAL_B :: ZD, ZDTSGDZ


!     ZDTSGDZ: (1./g)*(dT/dz)

!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

IF (NFPCLI > 1.AND.LEPHYS) THEN
  CALL ABOR1('FPCORPHY : NOT READY FOR NFPCLI > 1.AND.LEPHYS')
ENDIF

!     Search some fields in the working row itself : 
IAFIS=-999
IAACT=-999
IASDO=-999
IATS0=-999
IAHS0=-999
DO JF=1,KFIELDS
  IF (CDNAME(JF) == CNFIS) THEN
!         Interpolated orography
    IAFIS=JF
  ELSEIF (CDNAME(JF) == CNLSM) THEN
!         Land-sea mask
    IAACT=JF
  ELSEIF (CDNAME(JF) == CNSDOG) THEN
!         standardt deviation of orography
    IASDO=JF
  ELSEIF (CDNAME(JF) == CNST) THEN
!         Surface temperature
    IATS0=JF
  ELSEIF (CDNAME(JF) == 'SURFHUMI.RELATIV') THEN
!         Surface relative moisture
    IAHS0=JF
  ENDIF
ENDDO

!     Setup constants extremas
IF (LMPHYS) THEN
  CALL VAL923(.TRUE.)
ENDIF

!*       2. PRELIMINARY CORRECTIONS
!           -----------------------

!     First : correct land-sea mask, surface temperature, relative 
!     surface moisture and standart deviation of orography, 
!     because these fields may be used to correct the other fields

DO JF=1,KFIELDS

!       Security presets :
  ZLSM (KST:KEND)=+10000._JPRB
  ZSEA (KST:KEND)=-99999._JPRB
  ZMIN (KST:KEND)=+99999._JPRB
  ZMAX (KST:KEND)=-99999._JPRB
  ZSCAL(KST:KEND)=+10000._JPRB
  ZTT  (KST:KEND)=-99999._JPRB

  IF (CDNAME(JF) == CNST) THEN
!         Surface temperature
    IF (NFPCLI <= 1) THEN
      IF (NFPCLI == 1) THEN
!             Don't do altitude correction if ECMWF
        IF (LMPHYS) THEN
          ZDTSGDZ=RDTDZ1/RG
          IF (LDUSE.AND.MAFIS > 0) THEN
            DO JI=KST,KEND
              PROW(JI,JF)=PROW(JI,JF)&
               &+ZDTSGDZ*(PCLI(JI,MFPFISO)-PAUX(JI,MAFIS))
            ENDDO
          ELSEIF (IAFIS > 0) THEN
            DO JI=KST,KEND
              PROW(JI,JF)=PROW(JI,JF)&
               &+ZDTSGDZ*(PCLI(JI,MFPFISO)-PROW(JI,IAFIS))
            ENDDO
          ELSE
            CALL ABOR1('FPCORPHY : CANNOT FIND OROG.')
          ENDIF
        ENDIF
      ENDIF
    ELSEIF (NFPCLI >= 2) THEN
!           Anomaly Ts-T*  => Ts
      PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+PCLI(KST:KEND,MFPCSTO)
    ENDIF
    ICOR=0
  ELSEIF (CDNAME(JF) == CNSDOG) THEN
!         Standard deviation of orography
    IF (LMPHYS) THEN
      ICOR=4
      ZMIN(KST:KEND)=_ZERO_
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNLSM) THEN
!         Land-sea mask
    IF (LMPHYS) THEN
      ICOR=5
      ZTT(KST:KEND)=SMASK
    ELSE
      ICOR=0
    ENDIF
  ELSE
    ICOR=0
  ENDIF

  IF (ICOR /= 0) THEN
    CALL FPHOR12(JF,KST,KEND,PROW,KFLDROW,KFPROMA,ICOR,ZSEA,ZLSM,&
     &ZMIN,ZMAX,ZSCAL,ZTT)

  ENDIF

ENDDO

DO JF=1,KFIELDS

!       Security presets :
  ZLSM (KST:KEND)=+10000._JPRB
  ZSEA (KST:KEND)=-99999._JPRB
  ZMIN (KST:KEND)=+99999._JPRB
  ZMAX (KST:KEND)=-99999._JPRB
  ZSCAL(KST:KEND)=+10000._JPRB
  ZTT  (KST:KEND)=-99999._JPRB

  IF (CDNAME(JF) == 'SURFHUMI.RELATIV') THEN
!         Relative surface moisture
    ZMIN(KST:KEND)=_ZERO_
    ZMAX(KST:KEND)=_ONE_
    ZSCAL(KST:KEND)=_ONE_
    IF (MFPLSMO > 0) THEN
      ZLSM(KST:KEND)=PCLI(KST:KEND,MFPLSMO)
    ELSEIF(LDUSE.AND.MAACT > 0) THEN
      ZLSM(KST:KEND)=PAUX(KST:KEND,MAACT)
    ELSEIF (IAACT > 0) THEN
      ZLSM(KST:KEND)=PROW(KST:KEND,IAACT)
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF
    ICOR=3
  ELSE
    ICOR=0
  ENDIF

  IF (ICOR /= 0) THEN
    CALL FPHOR12(JF,KST,KEND,PROW,KFLDROW,KFPROMA,ICOR,ZSEA,ZLSM,&
     &ZMIN,ZMAX,ZSCAL,ZTT)

  ENDIF

ENDDO


!*       3. CURRENT CORRECTIONS ON OTHER FIELDS
!           -----------------------------------

DO JF=1,KFIELDS

!       Security presets :
  ZLSM (KST:KEND)=+10000._JPRB
  ZSEA (KST:KEND)=-99999._JPRB
  ZMIN (KST:KEND)=+99999._JPRB
  ZMAX (KST:KEND)=-99999._JPRB
  ZSCAL(KST:KEND)=+10000._JPRB
  ZTT  (KST:KEND)=-99999._JPRB

  IF (CDNAME(JF) == CNDST) THEN
!         Deep soil temperature
    ICOR=1
    ZSCAL(KST:KEND)=_ONE_
    IF (MFPLSMO > 0) THEN
      ZLSM(KST:KEND)=PCLI(KST:KEND,MFPLSMO)
    ELSEIF(LDUSE.AND.MAACT > 0) THEN
      ZLSM(KST:KEND)=PAUX(KST:KEND,MAACT)
    ELSEIF (IAACT > 0) THEN
      ZLSM(KST:KEND)=PROW(KST:KEND,IAACT)
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF
    IF (LDUSE.AND.MATS0 > 0) THEN
      ZSEA(KST:KEND)=PAUX(KST:KEND,MATS0)
    ELSEIF(IATS0 > 0) THEN
      ZSEA(KST:KEND)=PROW(KST:KEND,IATS0)
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND SURF.TEMPERATURE')
    ENDIF
    IF (NFPCLI <= 1) THEN
!           Anomaly Tp-Ts  => Tp
      PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+ZSEA(KST:KEND)
    ELSEIF (NFPCLI >= 2) THEN
!           Anomaly Tp-T*  => Tp
      PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+PCLI(KST:KEND,MFPDSTO)
    ENDIF
  ELSEIF (CDNAME(JF) == CNSSW) THEN
!         Surface water content
    IF (MFPLSMO > 0) THEN
      ZLSM(KST:KEND)=PCLI(KST:KEND,MFPLSMO)
    ELSEIF(LDUSE.AND.MAACT > 0) THEN
      ZLSM(KST:KEND)=PAUX(KST:KEND,MAACT)
    ELSEIF (IAACT > 0) THEN
      ZLSM(KST:KEND)=PROW(KST:KEND,IAACT)
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF
    IF (NFPCLI <= 1) THEN
!           Ws/Wsmax 
!           Wsmax is the max. value from input field (or namelist)
      ZSCAL(KST:KEND)=WSXO
    ELSE
!           Anomaly (Ws/Wsmax - Wsr)
      PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+PCLI(KST:KEND,MFPCSWO)
      IF (NFPCLI == 2) THEN
!             Wsmax is the max. value from input field (or namelist)
        ZSCAL(KST:KEND)=WSXO
      ELSE
!             Wsmax is computed by ACSOL (ISBA scheme)
        LLHMT=.FALSE.
        CLLOCK='ACSOL  '
        ZSNDE(KST:KEND)=RHOMAX
        ZGEL(KST:KEND)=_ZERO_ ! unuseful to compute Wsmax
        ZSEA(KST:KEND)=_ZERO_ ! unuseful to compute Wsmax
        CALL ACSOL(KST,KEND,KFPROMA,PCLI(1,MFPARGO),&
         &PCLI(1,MFPD2O),PCLI(1,MFPGZ0O),PCLI(1,MFPBSRO),&
         &ZLSM,PCLI(1,MFPIVEGO),ZSNDE,PCLI(1,MFPSABO),&
         &PCLI(1,MFPSDO),ZSEA,PCLI(1,MFPVEGO),&
         &PCLI(1,MFPDSWO),ZGEL,PCLI(1,MFPCSWO),LLHMT,ZC1,ZC2,ZC3,&
         &ZCG,ZCN,ZCT,ZNEIJG,ZNEIJV,ZWFC,ZWPMX,ZWSEQ,ZWSMX,ZWWILT,&
         &CLLOCK)
        ZSCAL(KST:KEND)=ZWSMX(KST:KEND)
      ENDIF
    ENDIF
    ZMIN(KST:KEND)=_ZERO_
    IF (LMPHYS) THEN
      ZMAX(KST:KEND)=_ONE_
      ICOR=3
    ELSE
      ICOR=-3
    ENDIF
  ELSEIF (CDNAME(JF) == CNSRC) THEN
!         ECMWF extra fields : soil reservoir contents 
    ICOR=7
    IF (MFPLSMO > 0) THEN
      ZLSM(KST:KEND)=PCLI(KST:KEND,MFPLSMO)
    ELSEIF(LDUSE.AND.MAACT > 0) THEN
      ZLSM(KST:KEND)=PAUX(KST:KEND,MAACT)
    ELSEIF (IAACT > 0) THEN
      ZLSM(KST:KEND)=PROW(KST:KEND,IAACT)
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF
    ZMIN(KST:KEND)=_ZERO_
    ZSEA(KST:KEND)=_ZERO_
  ELSEIF (CDNAME(JF) == CNCHAR) THEN
!         ECMWF extra fields : Charnock parameter  
!         => use option #7 by reversing land and sea roles : 
    ICOR=7
    IF (MFPLSMO > 0) THEN
      ZLSM(KST:KEND)=PCLI(KST:KEND,MFPLSMO)
    ELSEIF(LDUSE.AND.MAACT > 0) THEN
      ZLSM(KST:KEND)=PAUX(KST:KEND,MAACT)
    ELSEIF (IAACT > 0) THEN
      ZLSM(KST:KEND)=PROW(KST:KEND,IAACT)
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF
    DO JI=KST,KEND
      ZLSM(JI)=_ONE_-ZLSM(JI)
    ENDDO
    ZSEA(KST:KEND)=0.018_JPRB
    ZMIN(KST:KEND)=0.005_JPRB
  ELSEIF (CDNAME(JF) == CNDSW) THEN
!         Deep soil water content
    IF (MFPLSMO > 0) THEN
      ZLSM(KST:KEND)=PCLI(KST:KEND,MFPLSMO)
    ELSEIF(LDUSE.AND.MAACT > 0) THEN
      ZLSM(KST:KEND)=PAUX(KST:KEND,MAACT)
    ELSEIF (IAACT > 0) THEN
      ZLSM(KST:KEND)=PROW(KST:KEND,IAACT)
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF
    IF (NFPCLI <= 1) THEN
!           Wd/Wdmax
!           Wsmax is the max. value from input field (or namelist)
      ZSCAL(KST:KEND)=WDXO
    ELSE
!           Anomaly (Wd/Wdmax -Wdr)
      PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+PCLI(KST:KEND,MFPDSWO)
      IF(NFPCLI == 2)THEN
!             Wsmax is the max. value from input field (or namelist)
        ZSCAL(KST:KEND)=WDXO
      ELSE
!             Wdmax is computed by ACSOL (ISBA scheme)
        LLHMT=.FALSE.
        CLLOCK='ACSOL  '
        ZSNDE(KST:KEND)=RHOMAX
        ZGEL(KST:KEND)=_ZERO_ ! unuseful to compute Wsmax
        ZSEA(KST:KEND)=_ZERO_ ! unuseful to compute Wsmax
        CALL ACSOL(KST,KEND,KFPROMA,PCLI(1,MFPARGO),&
         &PCLI(1,MFPD2O),PCLI(1,MFPGZ0O),PCLI(1,MFPBSRO),&
         &ZLSM,PCLI(1,MFPIVEGO),ZSNDE,PCLI(1,MFPSABO),&
         &PCLI(1,MFPSDO),ZSEA,PCLI(1,MFPVEGO),&
         &PCLI(1,MFPDSWO),ZGEL,PCLI(1,MFPCSWO),LLHMT,ZC1,ZC2,ZC3,&
         &ZCG,ZCN,ZCT,ZNEIJG,ZNEIJV,ZWFC,ZWPMX,ZWSEQ,ZWSMX,ZWWILT,&
         &CLLOCK)
        ZSCAL(KST:KEND)=ZWPMX(KST:KEND)
      ENDIF
    ENDIF
    ZMIN(KST:KEND)=_ZERO_
    IF (LMPHYS) THEN
      ICOR=3
      ZMAX(KST:KEND)=_ONE_
    ELSE
      ICOR=-3
    ENDIF
  ELSEIF (CDNAME(JF) == CNFDSW) THEN
!         Deep soil ice content
    IF (LMPHYS) THEN
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=GWPIMX
      ICOR=6
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNSWL1) THEN
!         ECMWF extra fields SWL1
    ZD=0.07_JPRB
    ZMIN(KST:KEND)=_ZERO_
    ZMAX(KST:KEND)=0.472_JPRB*ZD*1000._JPRB
    ZSEA(KST:KEND)=_ZERO_
    ICOR=8
    IF (MFPLSMO > 0) THEN
      ZLSM(KST:KEND)=PCLI(KST:KEND,MFPLSMO)
    ELSEIF(LDUSE.AND.MAACT > 0) THEN
      ZLSM(KST:KEND)=PAUX(KST:KEND,MAACT)
    ELSEIF (IAACT > 0) THEN
      ZLSM(KST:KEND)=PROW(KST:KEND,IAACT)
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF
  ELSEIF (CDNAME(JF) == CNSWL2) THEN
!         ECMWF extra fields SWL2
    ZD=0.21_JPRB
    ZMIN(KST:KEND)=_ZERO_
    ZMAX(KST:KEND)=0.472_JPRB*ZD*1000._JPRB
    ZSEA(KST:KEND)=_ZERO_
    ICOR=8
    IF (MFPLSMO > 0) THEN
      ZLSM(KST:KEND)=PCLI(KST:KEND,MFPLSMO)
    ELSEIF(LDUSE.AND.MAACT > 0) THEN
      ZLSM(KST:KEND)=PAUX(KST:KEND,MAACT)
    ELSEIF (IAACT > 0) THEN
      ZLSM(KST:KEND)=PROW(KST:KEND,IAACT)
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF
  ELSEIF (CDNAME(JF) == CNSWL3) THEN
!         ECMWF extra fields SWL3
    ZD=0.72_JPRB
    ZMIN(KST:KEND)=_ZERO_
    ZMAX(KST:KEND)=0.472_JPRB*ZD*1000._JPRB
    ZSEA(KST:KEND)=_ZERO_
    ICOR=8
    IF (MFPLSMO > 0) THEN
      ZLSM(KST:KEND)=PCLI(KST:KEND,MFPLSMO)
    ELSEIF(LDUSE.AND.MAACT > 0) THEN
      ZLSM(KST:KEND)=PAUX(KST:KEND,MAACT)
    ELSEIF (IAACT > 0) THEN
      ZLSM(KST:KEND)=PROW(KST:KEND,IAACT)
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF
  ELSEIF (CDNAME(JF) == CNSWL4) THEN
!         ECMWF extra fields SWL4
    ZD=1.89_JPRB
    ZMIN(KST:KEND)=_ZERO_
    ZMAX(KST:KEND)=0.472_JPRB*ZD*1000._JPRB
    ZSEA(KST:KEND)=_ZERO_
    ICOR=8
    IF (MFPLSMO > 0) THEN
      ZLSM(KST:KEND)=PCLI(KST:KEND,MFPLSMO)
    ELSEIF(LDUSE.AND.MAACT > 0) THEN
      ZLSM(KST:KEND)=PAUX(KST:KEND,MAACT)
    ELSEIF (IAACT > 0) THEN
      ZLSM(KST:KEND)=PROW(KST:KEND,IAACT)
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF
  ELSEIF (CDNAME(JF) == CNASQ) THEN
!         Apparent surface humidity
    ZMIN(KST:KEND)=_ZERO_
    ZMAX(KST:KEND)=_ONE_
    ICOR=0
!!!!!!!!! Should be ICOR=6 ?
  ELSEIF (CDNAME(JF) == CNSD) THEN
!         Snow cover
    IF (NFPCLI <= 1) THEN
!           Absolute snow cover
    ELSE
!           Snow cover anomaly => Snow cover
      PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+PCLI(KST:KEND,MFPSDO)
    ENDIF
    IF (LMPHYS) THEN
      ICOR=2
      IF (LDUSE.AND.MATS0 > 0) THEN
        ZSEA(KST:KEND)=PAUX(KST:KEND,MATS0)
      ELSEIF(IATS0 > 0) THEN
        ZSEA(KST:KEND)=PROW(KST:KEND,IATS0)
      ELSE
        CALL ABOR1('FPCORPHY : CANNOT FIND SURF.TEMPERATURE')
      ENDIF
      ZTT(KST:KEND)=RTT
      ZSCAL(KST:KEND)=_ONE_
    ELSE
      ICOR=7
      ZSEA(KST:KEND)=_ZERO_
      ZMIN(KST:KEND)=_ZERO_
    ENDIF
    IF (MFPLSMO > 0) THEN
      ZLSM(KST:KEND)=PCLI(KST:KEND,MFPLSMO)
    ELSEIF(LDUSE.AND.MAACT > 0) THEN
      ZLSM(KST:KEND)=PAUX(KST:KEND,MAACT)
    ELSEIF (IAACT > 0) THEN
      ZLSM(KST:KEND)=PROW(KST:KEND,IAACT)
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF
  ELSEIF (CDNAME(JF) == CNAL) THEN
!         Albedo
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=SALBN
      ZMAX(KST:KEND)=SALBX
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == 'SURFALBEDO.COMPL') THEN
!         Albedo complementaire
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=SALBN
      ZMAX(KST:KEND)=SALBX
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNEMIS) THEN
!         Emissivity
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=SEMIN
      ZMAX(KST:KEND)=SEMIX
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNVEG) THEN
!         Vegetation
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=_ONE_
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNSR.OR.CDNAME(JF) == CNBSR.OR.&
   &CDNAME(JF) == CNZ0H) THEN
!         Roughness lenth * g
    IF (LMPHYS) THEN
      IF (MFPLSMO > 0) THEN
        ZLSM(KST:KEND)=PCLI(KST:KEND,MFPLSMO)
      ELSEIF(LDUSE.AND.MAACT > 0) THEN
        ZLSM(KST:KEND)=PAUX(KST:KEND,MAACT)
      ELSEIF (IAACT > 0) THEN
        ZLSM(KST:KEND)=PROW(KST:KEND,IAACT)
      ELSE
        CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
      ENDIF
      ICOR=7
      ZMIN(KST:KEND)=_ZERO_
      ZSEA(KST:KEND)=SZZ0M*RG
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CND2) THEN
!         Soil depth 
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=SDEPN
      ZMAX(KST:KEND)=SDEPX
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNARG) THEN
!         Clay
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=SARGN
      ZMAX(KST:KEND)=SARGX
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNSAB) THEN
!         Sand
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=SSABN
      ZMAX(KST:KEND)=SSABX
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNLAI) THEN
!         Leaf Area Index
    IF (LMPHYS) THEN
      ICOR=4
      ZMIN(KST:KEND)=_ZERO_
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNRSMIN) THEN
!         Stomatal Minimum resistance
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=SRSMN
      ZMAX(KST:KEND)=SRSMX
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNIVEG) THEN
!         Index of vegetation
!         Security to pseudo-interpolations :
    DO JI=KST,KEND
      PROW(JI,JF)=NINT(PROW(JI,JF))
    ENDDO
    ICOR=0
  ELSEIF (CDNAME(JF) == CNALSN) THEN
!         Snow albedo
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=ALBMIN
      ZMAX(KST:KEND)=ALBMAX
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNSNDE) THEN
!         Snow density
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=RHOMIN
      ZMAX(KST:KEND)=RHOMAX
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNDPAT) THEN
!         Direction of principal axis of topography
    IF (LMPHYS) THEN
      DO JI=KST,KEND
        PROW(JI,JF)=ATAN(TAN(PROW(JI,JF)))
      ENDDO
    ENDIF
    ICOR=0
  ELSEIF (CDNAME(JF) == CNLAN) THEN
!         Percentage of land
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=_ONE_
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == 'SURFPROP.URBANIS') THEN
!         Percentage urbanisation
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=_ONE_
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == 'SURFEPAI.SOL.MAX') THEN
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=SDEPN
      ZMAX(KST:KEND)=SDEPX
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == 'SURFPROP.VEG.MAX') THEN
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=_ONE_
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == 'SURFZ0VEG.FOIS.G') THEN
    IF (LMPHYS) THEN
      ICOR=4
      ZMIN(KST:KEND)=_ZERO_
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNRDSW.OR.CDNAME(JF) == CNCSSW &
   &.OR.CDNAME(JF) == CNCDSW) THEN
!         Climatological proportion of water contents
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=_ONE_
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == 'SURF.U.ANISO.DIR'.OR.&
   &CDNAME(JF) == 'SURF.V.ANISO.DIR') THEN
!         Components of vector anisotropy
    IF (MFPSDO > 0) THEN
      ZMIN(KST:KEND)=-PCLI(KST:KEND,MFPSDO)**2
      ZMAX(KST:KEND)=+PCLI(KST:KEND,MFPSDO)**2
    ELSEIF(LDUSE.AND.MASDO > 0) THEN
      ZMIN(KST:KEND)=-PAUX(KST:KEND,MASDO)**2
      ZMAX(KST:KEND)=+PAUX(KST:KEND,MASDO)**2
    ELSEIF(IASDO > 0) THEN
      ZMIN(KST:KEND)=-PROW(KST:KEND,IASDO)**2
      ZMAX(KST:KEND)=+PROW(KST:KEND,IASDO)**2
    ELSE
      CALL ABOR1('FPCORPHY : MISSING STD.DEV OF OROG.')
    ENDIF
    ICOR=6
  ELSEIF (CDNAME(JF) == CNCLSP.OR.CDNAME(JF) == CNCCP &
   &.OR.CDNAME(JF) == CNCLSS.OR.CDNAME(JF) == CNCCSF &
   &.OR.CDNAME(JF) == CNXLSP.OR.CDNAME(JF) == CNXCP &
   &.OR.CDNAME(JF) == CNXLSS.OR.CDNAME(JF) == CNXCSF) THEN
!         Precipitations
    IF (LMPHYS) THEN
      ICOR=4
      ZMIN(KST:KEND)=_ZERO_
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNCSSR.OR.CDNAME(JF) == CNCTSR &
   &.OR.CDNAME(JF) == CNXSSR.OR.CDNAME(JF) == CNXTSR) THEN
!         solar flux
    IF (LMPHYS) THEN
      ICOR=4
      ZMIN(KST:KEND)=_ZERO_
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNXX2T.OR.CDNAME(JF) == CNXN2T) THEN
!         Extrema of temperature at 2 meters
    IF (NFPCLI > 0) THEN
      ZDTSGDZ=RDTDZ1/RG
      IF (LDUSE.AND.MAFIS > 0) THEN
        DO JI=KST,KEND
          PROW(JI,JF)=PROW(JI,JF)+ZDTSGDZ*(PCLI(JI,MFPFISO)-PAUX(JI,MAFIS))
        ENDDO
      ELSEIF (IAFIS > 0) THEN
        DO JI=KST,KEND
          PROW(JI,JF)=PROW(JI,JF)+ZDTSGDZ*(PCLI(JI,MFPFISO)-PROW(JI,IAFIS))
        ENDDO
      ELSE
        CALL ABOR1('FPCORPHY : CANNOT FIND OROG.')
      ENDIF
    ENDIF
    ZMIN(KST:KEND)=_ZERO_
    ICOR=4
  ELSEIF (CDNAME(JF) == CNX2T) THEN
!         Anomaly T2m-Ts => T2m
    IF (LDUSE.AND.MATS0 > 0) THEN
      PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+PAUX(KST:KEND,MATS0)
    ELSEIF(IATS0 > 0) THEN
      PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+PROW(KST:KEND,IATS0)
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND SURF.TEMPERATURE')
    ENDIF
    ZMIN(KST:KEND)=_ZERO_
    ICOR=4
  ELSEIF (CDNAME(JF) == CNX2RH) THEN
!         Anomaly HU2m-HUs => HU2m
    IF (LDUSE.AND.MAHS0 > 0) THEN
      PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+PAUX(KST:KEND,MAHS0)
    ELSEIF(IAHS0 > 0) THEN
      PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+PROW(KST:KEND,IAHS0)
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND SURF. REL MOISTURE')
    ENDIF
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=_ONE_
    ELSE
      ICOR=0
    ENDIF
  ELSEIF (CDNAME(JF) == CNXTCC.OR.CDNAME(JF) == CNXCCC &
   &.OR.CDNAME(JF) == CNXHCC.OR.CDNAME(JF) == CNXMCC &
   &.OR.CDNAME(JF) == CNXLCC) THEN
!         Cloudiness
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=_ONE_
    ELSE
      ICOR=0
    ENDIF
  ELSE
    ICOR=0
  ENDIF

  IF (ICOR /= 0) THEN
    CALL FPHOR12(JF,KST,KEND,PROW,KFLDROW,KFPROMA,ICOR,ZSEA,ZLSM,&
     &ZMIN,ZMAX,ZSCAL,ZTT)

  ENDIF

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPCORPHY
