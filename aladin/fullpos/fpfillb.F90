SUBROUTINE FPFILLB(YDML_PHY_MF,KST,KND,KFPROMA,LDFPOSHOR,PGIN,KCOD,PCLI,PAUX,CDCONF,KFIELDS,POUT)

!**** *FPFILLB*

!     PURPOSE
!     -------
!       To fill a biperiodicization buffer.

!     EXPLICIT ARGUMENTS
!     ------------------

!       KST     : First point of computation
!       KND     : Last point of computation
!       KFPROMA : maximum number of gridpoint in row
!       LDFPOSHOR: .TRUE. if actual horizontal interpolations
!       PGIN    : Array of input fields
!       KCOD    : Array of fields code
!       PCLI    : Climatology fields array
!       PAUX    : Auxilary fields array
!       CDCONF  : Configuration of work :
!                 'A' <=> Dynamics / gridpoint fields
!                 'F' <=> Dynamics / fitted gridpoint fields
!                 'B' <=> Dynamics / all fields
!                 'P' <=> Physics (auxilary fields possibly available)
!                 'G' <=> auxilary fields (no auxilary data)
!       KFIELDS : number of fields
!       POUT    : Array of fields to biperiodicize

!     METHOD.
!     -------
!       To fill a buffer with the proper data to biperiodicize.

!     EXTERNALS
!     ---------

!       ACSOLW

!     AUTHOR.
!     -------
!      G. Radnoti
!      980909 ORIGINAL

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Jul 2009): remove CDLOCK + some cleanings
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      R. El Khatib 04-Nov-2015 Bugfix for Tx, Tn
!      R. El Khatib 09-Sep-2016 Allow NFPCLI=2 again for interoperability
!     ------------------------------------------------------------------

USE MODEL_PHYSICS_MF_MOD , ONLY : MODEL_PHYSICS_MF_TYPE
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMAFN   , ONLY : TFP_SP   ,GFP_ST   ,GFP_DST  ,GFP_ARG  ,GFP_LSM  , GFP_XN2T, &
 & GFP_IVEG  ,GFP_SAB  ,GFP_CDSW ,GFP_CSSW ,GFP_SSW  ,GFP_FSSW , GFP_SST ,&
 & GFP_DSW   ,GFP_FDSW ,GFP_SD   , GFP_X2T ,GFP_X2RH ,GFP_PSRHU, GFP_XX2T, &
 & GFP_D2    ,GFP_PHYDS  
USE YOMFPC   , ONLY : NFPCLI   ,LFPLOSP
USE PTRFPB2  , ONLY : NFPVT0   ,MAFPTR
USE YOMRFPDS , ONLY : NFPVSO   ,MOFPTR
USE YOMRFPB  , ONLY : WSXI     ,WDXI

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(MODEL_PHYSICS_MF_TYPE),INTENT(IN):: YDML_PHY_MF
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPROMA
LOGICAL           ,INTENT(IN)    :: LDFPOSHOR
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGIN(KFPROMA,KFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOD(KFIELDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLI(KFPROMA,0:NFPVSO) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAUX(KFPROMA,NFPVT0) 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(KFPROMA,KFIELDS) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZWSMX(KFPROMA), ZWPMX(KFPROMA)
REAL(KIND=JPRB) :: ZWFC(KFPROMA), ZWSAT(KFPROMA), ZWWILT(KFPROMA)
REAL(KIND=JPRB) :: ZSAB(KFPROMA), ZIVG(KFPROMA), ZD2(KFPROMA), ZLSM(KFPROMA)
REAL(KIND=JPRB) :: ZARG(KFPROMA), ZRHS(KFPROMA), ZTS(KFPROMA), ZTCLS(KFPROMA)

INTEGER(KIND=JPIM) :: JF, JI, IC, IANO
INTEGER(KIND=JPIM) :: IXTS0, IXHS0, IATS0, IAHS0, IXSST, IASST, IXT2M, IAT2M 
INTEGER(KIND=JPIM) :: ICSSW, ICDSW, ICTS0, ICTD0, ICSND
INTEGER(KIND=JPIM) :: IAARG, IASAB, IAD2, IALSM, IAIVG
INTEGER(KIND=JPIM) :: IXARG, IXSAB, IXD2, IXLSM, IXIVG
INTEGER(KIND=JPIM) :: ICARG, ICSAB, ICD2, ICLSM, ICIVG

LOGICAL :: LLHMT
LOGICAL :: LLARG, LLSAB, LLD2, LLSM, LLIVG, LLTS0, LLHS0, LLTCLS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "acsolw.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPFILLB',0,ZHOOK_HANDLE)
ASSOCIATE(LMSE=>YDML_PHY_MF%YRARPHY%LMSE, &
 & LSOLV=>YDML_PHY_MF%YRPHY%LSOLV)
!     ------------------------------------------------------------------

SELECT CASE (CDCONF)

CASE ('A','F','B') ! Fill row with fields from dynamics

  DO JF=1,KFIELDS
    IF (KCOD(JF) == TFP_SP%ICOD .AND. .NOT.LFPLOSP) THEN
!     Replace Ps by Ln(Ps) :
      DO JI=KST,KND
        POUT(JI,JF)=LOG(PGIN(JI,JF))
      ENDDO
    ELSE
      DO JI=KST,KND
        POUT(JI,JF)=PGIN(JI,JF)
      ENDDO
    ENDIF
  ENDDO

CASE ('G','P') ! Fill row with fields from physics

!   Search some fields in the working row :
  IATS0=0
  IASST=0
  IAHS0=0
  IAARG=0
  IAD2 =0
  IALSM=0
  IAIVG=0
  IASAB=0
  IAT2M=0
  DO JF=1,KFIELDS
    IC=KCOD(JF)
    IF (IC == GFP_ST%ICOD) THEN
      IATS0=JF
    ELSEIF (IC == GFP_SST%ICOD) THEN
      IASST=JF
    ELSEIF (IC == GFP_PSRHU%ICOD) THEN
      IAHS0=JF
    ELSEIF (IC == GFP_ARG%ICOD) THEN
      IAARG=JF
    ELSEIF (IC == GFP_D2%ICOD) THEN
      IAD2=JF
    ELSEIF (IC == GFP_LSM%ICOD) THEN
      IALSM=JF
    ELSEIF (IC == GFP_IVEG%ICOD) THEN
      IAIVG=JF
    ELSEIF (IC == GFP_SAB%ICOD) THEN
      IASAB=JF 
    ELSEIF (IC == GFP_X2T%ICOD) THEN
      IAT2M=JF 
    ENDIF
  ENDDO
!   Search some fields in auxilary row :
  SELECT CASE (CDCONF)
  CASE ('P')
    IXTS0=MAFPTR(GFP_ST%ICOD)
    IXSST=MAFPTR(GFP_SST%ICOD)
    IXHS0=MAFPTR(GFP_PSRHU%ICOD)
    IXARG=MAFPTR(GFP_ARG%ICOD)
    IXD2 =MAFPTR(GFP_D2%ICOD)
    IXLSM=MAFPTR(GFP_LSM%ICOD)
    IXIVG=MAFPTR(GFP_IVEG%ICOD)
    IXSAB=MAFPTR(GFP_SAB%ICOD)
    IXT2M=MAFPTR(GFP_X2T%ICOD)
  CASE DEFAULT
    IXTS0=0
    IXSST=0
    IXHS0=0
    IXARG=0
    IXD2 =0
    IXLSM=0
    IXIVG=0
    IXSAB=0
    IXT2M=0
  END SELECT
!   Search some fields in climatology row :
  SELECT CASE (NFPCLI)
  CASE (0)
    ICTS0=0
    ICTD0=0
    ICSND=0
    ICSSW=0
    ICDSW=0
    ICARG=0
    ICD2 =0
    ICLSM=0
    ICIVG=0
    ICSAB=0
  CASE DEFAULT ! There can be climatology data :
    ICTS0=MOFPTR(GFP_ST%ICOD)
    ICTD0=MOFPTR(GFP_DST%ICOD)
    ICSND=MOFPTR(GFP_SD%ICOD)
    ICSSW=MOFPTR(GFP_CSSW%ICOD)
    ICDSW=MOFPTR(GFP_CDSW%ICOD)
    ICARG=MOFPTR(GFP_ARG%ICOD)
    ICD2 =MOFPTR(GFP_D2%ICOD)
    ICLSM=MOFPTR(GFP_LSM%ICOD)
    ICIVG=MOFPTR(GFP_IVEG%ICOD)
    ICSAB=MOFPTR(GFP_SAB%ICOD)
  END SELECT

  LLARG=.TRUE.
  IF (ICARG > 0) THEN
    ZARG(KST:KND)=PCLI(KST:KND,ICARG)
  ELSEIF (IXARG > 0) THEN
    ZARG(KST:KND)=PAUX(KST:KND,IXARG)
  ELSEIF (IAARG > 0) THEN
    ZARG(KST:KND)=PGIN(KST:KND,IAARG)
  ELSE
    LLARG=.FALSE.
  ENDIF

  LLTS0=.TRUE.
  IF (IXTS0 > 0) THEN
    ZTS(KST:KND)=PAUX(KST:KND,IXTS0)
  ELSEIF (IATS0 > 0) THEN
    ZTS(KST:KND)=PGIN(KST:KND,IATS0)
  ELSE
    LLTS0=.FALSE.
  ENDIF

  LLTCLS=.TRUE.
  IF (IXT2M > 0) THEN
    ZTCLS(KST:KND)=PAUX(KST:KND,IXT2M)
  ELSEIF (IAT2M > 0) THEN
    ZTCLS(KST:KND)=PGIN(KST:KND,IAT2M)
  ELSE
    LLTCLS=.FALSE.
  ENDIF

  LLHS0=.TRUE.
  IF (IXHS0 > 0) THEN
    ZRHS(KST:KND)=PAUX(KST:KND,IXHS0)
  ELSEIF (IAHS0 > 0) THEN
    ZRHS(KST:KND)=PGIN(KST:KND,IAHS0)
  ELSE
    LLHS0=.FALSE.
  ENDIF

  LLSAB=.TRUE.
  IF (ICSAB > 0) THEN
    ZSAB(KST:KND)=PCLI(KST:KND,ICSAB)
  ELSEIF (IXSAB > 0) THEN
    ZSAB(KST:KND)=PAUX(KST:KND,IXSAB)
  ELSEIF (IASAB > 0) THEN
    ZSAB(KST:KND)=PGIN(KST:KND,IASAB)
  ELSE
    LLSAB=.FALSE.
  ENDIF

  LLD2=.TRUE.
  IF (ICD2 > 0) THEN
    ZD2(KST:KND)=PCLI(KST:KND,ICD2)
  ELSEIF (IXD2 > 0) THEN
    ZD2(KST:KND)=PAUX(KST:KND,IXD2)
  ELSEIF (IAD2 > 0) THEN
    ZD2(KST:KND)=PGIN(KST:KND,IAD2)
  ELSE
    LLD2=.FALSE.
  ENDIF

  LLSM=.TRUE.
  IF (ICLSM > 0) THEN
    ZLSM(KST:KND)=PCLI(KST:KND,ICLSM)
  ELSEIF (IXLSM > 0) THEN
    ZLSM(KST:KND)=PAUX(KST:KND,IXLSM)
  ELSEIF (IALSM > 0) THEN
    ZLSM(KST:KND)=PGIN(KST:KND,IALSM)
  ELSE
    LLSM=.FALSE.
  ENDIF

  LLIVG=.TRUE.
  IF (ICIVG > 0) THEN
    ZIVG(KST:KND)=PCLI(KST:KND,ICIVG)
  ELSEIF (IXIVG > 0) THEN
    ZIVG(KST:KND)=PAUX(KST:KND,IXIVG)
  ELSEIF (IAIVG > 0) THEN
    ZIVG(KST:KND)=PGIN(KST:KND,IAIVG)
  ELSE
    LLIVG=.FALSE.
  ENDIF

  DO JF=1,KFIELDS

    IC=KCOD(JF)
    IF (LDFPOSHOR) THEN
      IANO=GFP_PHYDS(IC)%IANO
    ELSE
!     No interpolation => only buffers transfers
      IANO=0
    ENDIF

    IF (IC == GFP_ST%ICOD .OR. IC == GFP_SST%ICOD) THEN
      IF (IANO == 0 .OR. NFPCLI <= 2) THEN
!         Biperiodicization of Ts
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)
        ENDDO
      ELSE
!         Biperiodicization of Ts-Ts.clim
        IF (ICTS0 > 0) THEN
          DO JI=KST,KND
            POUT(JI,JF)=PGIN(JI,JF)-PCLI(JI,ICTS0)
          ENDDO
        ELSE
          CALL ABOR1('FPFILLB : CLIM. SURFTEMPERATURE MISSING !')
        ENDIF
      ENDIF
    ELSEIF(IC == GFP_DST%ICOD) THEN
      IF (IANO == 0) THEN
!         Biperiodicization of Tp
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)
        ENDDO
      ELSEIF (NFPCLI <= 2) THEN
!         Biperiodicization of Tp-Ts
        IF (LLTS0) THEN
          DO JI=KST,KND
            POUT(JI,JF)=PGIN(JI,JF)-ZTS(JI)
          ENDDO
        ELSE
          CALL ABOR1('FPFILLB : SURFTEMPERATURE MISSING !')
        ENDIF
      ELSE 
!         Biperiodicization of Tp-Tp.clim
        IF (ICTD0 > 0) THEN
          DO JI=KST,KND
            POUT(JI,JF)=PGIN(JI,JF)-PCLI(JI,ICTD0)
          ENDDO
        ELSE
          CALL ABOR1('FPFILLB : CLIM. PROFTEMPERATURE MISSING !')
        ENDIF
      ENDIF
    ELSEIF(IC == GFP_SSW%ICOD) THEN
      IF (IANO == 0) THEN
!         Biperiodicization of Ws
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)
        ENDDO
      ELSE
!         Compute Wsmax
        IF (LSOLV.OR.LMSE) THEN
!           ISBA option
          IF (LLARG .AND. LLD2 .AND. LLSM .AND. LLIVG .AND. LLSAB) THEN
            LLHMT=.FALSE.
            CALL ACSOLW(YDML_PHY_MF%YRPHY1,KST,KND,KFPROMA,ZARG,ZD2,ZLSM,ZIVG,ZSAB,LLHMT,ZWFC,&
             & ZWPMX,ZWSAT,ZWSMX,ZWWILT)
          ELSE
            CALL ABOR1('FPFILLB : MISSING FIELDS TO CALL ACSOLW !')
          ENDIF
        ELSE
          ZWSMX(KST:KND)=WSXI
        ENDIF
        IF (NFPCLI <= 2) THEN
!           Biperiodicization of Ws/Wsmax
          DO JI=KST,KND
            POUT(JI,JF)=PGIN(JI,JF)/ZWSMX(JI)
          ENDDO
        ELSE
!           Biperiodicization of (Ws/Wsmax -Wsclim/Wsclim.max)
          IF (ICSSW > 0) THEN
            DO JI=KST,KND
              POUT(JI,JF)=PGIN(JI,JF)/ZWSMX(JI)-PCLI(JI,ICSSW)
            ENDDO
          ELSE
            CALL ABOR1('FPFILLB : ERROR ICSSW')
          ENDIF
        ENDIF
      ENDIF
    ELSEIF(IC == GFP_FSSW%ICOD) THEN
      IF (IANO == 0) THEN
!         Biperiodicization of Wsf
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)
        ENDDO
      ELSE
!         Biperiodicization of Wsf/Wsmax
        IF (LSOLV.OR.LMSE) THEN
!           ISBA option
          IF (LLARG .AND. LLD2 .AND. LLSM .AND. LLIVG .AND. LLSAB) THEN
            LLHMT=.FALSE.
            CALL ACSOLW(YDML_PHY_MF%YRPHY1,KST,KND,KFPROMA,ZARG,ZD2,ZLSM,ZIVG,ZSAB,LLHMT,ZWFC,&
             & ZWPMX,ZWSAT,ZWSMX,ZWWILT)
          ELSE
            CALL ABOR1('FPFILLB : MISSING FIELDS TO CALL ACSOLW !')
          ENDIF
        ELSE
          ZWSMX(KST:KND)=WSXI
        ENDIF
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)/ZWSMX(JI)
        ENDDO
      ENDIF
    ELSEIF(IC == GFP_DSW%ICOD) THEN
      IF (IANO == 0) THEN
!         Biperiodicization of Wd
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)
        ENDDO
      ELSE
!         Compute Wpmax
        IF (LSOLV.OR.LMSE) THEN
!           ISBA option
          IF (LLARG .AND. LLD2 .AND. LLSM .AND. LLIVG .AND. LLSAB) THEN
            LLHMT=.FALSE.
            CALL ACSOLW(YDML_PHY_MF%YRPHY1,KST,KND,KFPROMA,ZARG,ZD2,ZLSM,ZIVG,ZSAB,LLHMT,ZWFC,&
             & ZWPMX,ZWSAT,ZWSMX,ZWWILT)
          ELSE
            CALL ABOR1('FPFILLB : MISSING FIELDS TO CALL ACSOLW !')
          ENDIF
        ELSE
          ZWPMX(KST:KND)=WDXI
        ENDIF
        IF (NFPCLI <= 2) THEN
!           Biperiodicization of Wp/Wpmax
          DO JI=KST,KND
            POUT(JI,JF)=PGIN(JI,JF)/ZWPMX(JI)
          ENDDO
        ELSE
!           Biperiodicization of (Wp/Wpmax -Wpclim/Wpclim.max)
          IF (ICDSW > 0) THEN
            DO JI=KST,KND
              POUT(JI,JF)=PGIN(JI,JF)/ZWPMX(JI)-PCLI(JI,ICDSW)
            ENDDO
          ELSE
            CALL ABOR1('FPFILLB : ERROR ICDSW')
          ENDIF
        ENDIF
      ENDIF
    ELSEIF(IC == GFP_FDSW%ICOD) THEN
      IF (IANO == 0) THEN
!         Biperiodicization of Wdf
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)
        ENDDO
      ELSE
!         Biperiodicization of Wdf/Wdmax
        IF (LSOLV.OR.LMSE) THEN
!           ISBA option
          IF (LLARG .AND. LLD2 .AND. LLSM .AND. LLIVG .AND. LLSAB) THEN
            LLHMT=.FALSE.
            CALL ACSOLW(YDML_PHY_MF%YRPHY1,KST,KND,KFPROMA,ZARG,ZD2,ZLSM,ZIVG,ZSAB,LLHMT,ZWFC,&
             & ZWPMX,ZWSAT,ZWSMX,ZWWILT)
          ELSE
            CALL ABOR1('FPFILLB : MISSING FIELDS TO CALL ACSOLW !')
          ENDIF
        ELSE
          ZWPMX(KST:KND)=WDXI
        ENDIF
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)/ZWPMX(JI)
        ENDDO
      ENDIF
    ELSEIF(IC == GFP_SD%ICOD) THEN
      IF (IANO == 0 .OR. NFPCLI <= 2) THEN
!         Biperiodicization of absolute snow depth
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)
        ENDDO
      ELSE
!         Biperiodicization of snow depth anomaly
        IF (ICSND > 0) THEN
          DO JI=KST,KND
            POUT(JI,JF)=PGIN(JI,JF)-PCLI(JI,ICSND)
          ENDDO
        ELSE
          CALL ABOR1('FPFILLB : CLIM. SNOW DEPTH MISSING !')
        ENDIF
      ENDIF
    ELSEIF(IC == GFP_X2T%ICOD) THEN
      IF (IANO == 0) THEN
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)
        ENDDO
      ELSE
!         Biperiodicization of T2m-Ts
        IF (LLTS0) THEN
          DO JI=KST,KND
            POUT(JI,JF)=PGIN(JI,JF)-ZTS(JI)
          ENDDO
        ELSE
          CALL ABOR1('FPFILLB : SURFTEMPERATURE MISSING !')
        ENDIF
      ENDIF
    ELSEIF(IC == GFP_XX2T%ICOD .OR. IC == GFP_XN2T%ICOD) THEN
      IF (IANO == 0) THEN
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)
        ENDDO
      ELSE
!       Biperiodicization of Tx-Tcls
        IF (LLTCLS) THEN
          DO JI=KST,KND
            POUT(JI,JF)=PGIN(JI,JF)-ZTCLS(JI)
          ENDDO
        ELSE
          CALL ABOR1('FPFILLB : CLSTEMPERATURE MISSING !')
        ENDIF
      ENDIF
    ELSEIF(IC == GFP_X2RH%ICOD) THEN
      IF (IANO == 0) THEN
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)
        ENDDO
      ELSE
!         Biperiodicization of HU2m-HUs
        IF (LLHS0) THEN
          DO JI=KST,KND
            POUT(JI,JF)=PGIN(JI,JF)-ZRHS(JI)
          ENDDO
        ELSE
          CALL ABOR1('FPFILLB : SURF.REL.HUMIDITY MISSING !')
        ENDIF
      ENDIF
    ELSE
      DO JI=KST,KND
        POUT(JI,JF)=PGIN(JI,JF)
      ENDDO
    ENDIF

  ENDDO

CASE DEFAULT

  CALL ABOR1('FPFILLB : ERROR CDCONF')

END SELECT

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FPFILLB',1,ZHOOK_HANDLE)
END SUBROUTINE FPFILLB
