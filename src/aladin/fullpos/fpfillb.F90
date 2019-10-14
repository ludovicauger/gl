SUBROUTINE FPFILLB(YDRQCLI,YDNAMFPSCI,YDAFN,YDML_PHY_MF,KST,KND,KFPROMA,LDFPOSHOR,PGIN,KCOD,PCLI,PWSXI,PWDXI,CDCONF,KFIELDS,POUT, &
 & KAUX,YDRQAUX,PAUX)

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
!       CDCONF  : Configuration of work :
!                 'B' <=> Dynamics : else : physical fields
!       KFIELDS : number of fields
!       POUT    : Array of fields to biperiodicize
!       PAUX    : Auxilary fields array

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

USE YOMAFN      , ONLY : TAFN
USE YOMFPC      , ONLY : TNAMFPSCI
USE YOMFP4L, ONLY : TRQFP, IFPSEARCH

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE (TRQFP),  INTENT(IN) :: YDRQCLI
TYPE (TNAMFPSCI),  INTENT(IN) :: YDNAMFPSCI
TYPE (TAFN),  INTENT(IN) :: YDAFN
TYPE(MODEL_PHYSICS_MF_TYPE),INTENT(IN):: YDML_PHY_MF
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPROMA
LOGICAL           ,INTENT(IN)    :: LDFPOSHOR
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGIN(KFPROMA,KFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOD(KFIELDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLI(KFPROMA,0:YDRQCLI%NFIELDG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWSXI
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWDXI
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(KFPROMA,KFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KAUX
TYPE (TRQFP), INTENT(IN), OPTIONAL :: YDRQAUX
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL :: PAUX(KFPROMA,KAUX) 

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
ASSOCIATE(NFPCLI=>YDNAMFPSCI%NFPCLI, LFPLOSP=>YDNAMFPSCI%LFPLOSP, TFP=>YDAFN%TFP, GFP=>YDAFN%GFP, &
 & GFP_PHYDS=>YDAFN%GFP_PHYDS, LMSE=>YDML_PHY_MF%YRARPHY%LMSE, LSOLV=>YDML_PHY_MF%YRPHY%LSOLV)
!     ------------------------------------------------------------------

SELECT CASE (CDCONF)

CASE ('B') ! Fill row with fields from dynamics

  DO JF=1,KFIELDS
    IF (KCOD(JF) == TFP%SP%ICOD .AND. .NOT.LFPLOSP) THEN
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

CASE DEFAULT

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
    IF (IC == GFP%ST%ICOD) THEN
      IATS0=JF
    ELSEIF (IC == GFP%SST%ICOD) THEN
      IASST=JF
    ELSEIF (IC == GFP%PSRHU%ICOD) THEN
      IAHS0=JF
    ELSEIF (IC == GFP%ARG%ICOD) THEN
      IAARG=JF
    ELSEIF (IC == GFP%D2%ICOD) THEN
      IAD2=JF
    ELSEIF (IC == GFP%LSM%ICOD) THEN
      IALSM=JF
    ELSEIF (IC == GFP%IVEG%ICOD) THEN
      IAIVG=JF
    ELSEIF (IC == GFP%SAB%ICOD) THEN
      IASAB=JF 
    ELSEIF (IC == GFP%X2T%ICOD) THEN
      IAT2M=JF 
    ENDIF
  ENDDO
!   Search some fields in auxilary row :
  IF (PRESENT(YDRQAUX)) THEN
    IXTS0=IFPSEARCH(YDRQAUX,GFP%ST%ICOD)
    IXSST=IFPSEARCH(YDRQAUX,GFP%SST%ICOD)
    IXHS0=IFPSEARCH(YDRQAUX,GFP%PSRHU%ICOD)
    IXARG=IFPSEARCH(YDRQAUX,GFP%ARG%ICOD)
    IXD2 =IFPSEARCH(YDRQAUX,GFP%D2%ICOD)
    IXLSM=IFPSEARCH(YDRQAUX,GFP%LSM%ICOD)
    IXIVG=IFPSEARCH(YDRQAUX,GFP%IVEG%ICOD)
    IXSAB=IFPSEARCH(YDRQAUX,GFP%SAB%ICOD)
    IXT2M=IFPSEARCH(YDRQAUX,GFP%X2T%ICOD)
  ELSE
    IXTS0=0
    IXSST=0
    IXHS0=0
    IXARG=0
    IXD2 =0
    IXLSM=0
    IXIVG=0
    IXSAB=0
    IXT2M=0
  ENDIF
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
    ICTS0=IFPSEARCH(YDRQCLI,GFP%ST%ICOD)
    ICTD0=IFPSEARCH(YDRQCLI,GFP%DST%ICOD)
    ICSND=IFPSEARCH(YDRQCLI,GFP%SD%ICOD)
    ICSSW=IFPSEARCH(YDRQCLI,GFP%CSSW%ICOD)
    ICDSW=IFPSEARCH(YDRQCLI,GFP%CDSW%ICOD)
    ICARG=IFPSEARCH(YDRQCLI,GFP%ARG%ICOD)
    ICD2 =IFPSEARCH(YDRQCLI,GFP%D2%ICOD)
    ICLSM=IFPSEARCH(YDRQCLI,GFP%LSM%ICOD)
    ICIVG=IFPSEARCH(YDRQCLI,GFP%IVEG%ICOD)
    ICSAB=IFPSEARCH(YDRQCLI,GFP%SAB%ICOD)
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

    IF (IANO == 0) THEN

      ! Straightforward biperiodicization
      POUT(KST:KND,JF)=PGIN(KST:KND,JF)

    ELSEIF (IC == GFP%ST%ICOD .OR. IC == GFP%SST%ICOD) THEN
      IF (NFPCLI <= 2) THEN
        ! Biperiodicization of Ts
        POUT(KST:KND,JF)=PGIN(KST:KND,JF)
      ELSE
        ! Biperiodicization of Ts-Ts.clim
        IF (ICTS0 > 0) THEN
          DO JI=KST,KND
            POUT(JI,JF)=PGIN(JI,JF)-PCLI(JI,ICTS0)
          ENDDO
        ELSE
          CALL ABOR1('FPFILLB : CLIM. SURFTEMPERATURE MISSING !')
        ENDIF
      ENDIF
    ELSEIF(IC == GFP%DST%ICOD) THEN
      IF (NFPCLI <= 2) THEN
        ! Biperiodicization of Tp-Ts
        IF (LLTS0) THEN
          DO JI=KST,KND
            POUT(JI,JF)=PGIN(JI,JF)-ZTS(JI)
          ENDDO
        ELSE
          CALL ABOR1('FPFILLB : SURFTEMPERATURE MISSING !')
        ENDIF
      ELSE 
        ! Biperiodicization of Tp-Tp.clim
        IF (ICTD0 > 0) THEN
          DO JI=KST,KND
            POUT(JI,JF)=PGIN(JI,JF)-PCLI(JI,ICTD0)
          ENDDO
        ELSE
          CALL ABOR1('FPFILLB : CLIM. PROFTEMPERATURE MISSING !')
        ENDIF
      ENDIF
    ELSEIF(IC == GFP%SSW%ICOD) THEN
      ! Compute Wsmax
      IF (LSOLV.OR.LMSE) THEN
        ! ISBA option
        IF (LLARG .AND. LLD2 .AND. LLSM .AND. LLIVG .AND. LLSAB) THEN
          LLHMT=.FALSE.
          CALL ACSOLW(YDML_PHY_MF%YRPHY1,KST,KND,KFPROMA,ZARG,ZD2,ZLSM,ZIVG,ZSAB,LLHMT,ZWFC,&
           & ZWPMX,ZWSAT,ZWSMX,ZWWILT)
        ELSE
          CALL ABOR1('FPFILLB : MISSING FIELDS TO CALL ACSOLW !')
        ENDIF
      ELSE
        ZWSMX(KST:KND)=PWSXI
      ENDIF
      IF (NFPCLI <= 2) THEN
        ! Biperiodicization of Ws/Wsmax
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)/ZWSMX(JI)
        ENDDO
      ELSE
        ! Biperiodicization of (Ws/Wsmax -Wsclim/Wsclim.max)
        IF (ICSSW > 0) THEN
          DO JI=KST,KND
            POUT(JI,JF)=PGIN(JI,JF)/ZWSMX(JI)-PCLI(JI,ICSSW)
          ENDDO
        ELSE
          CALL ABOR1('FPFILLB : ERROR ICSSW')
        ENDIF
      ENDIF
    ELSEIF(IC == GFP%FSSW%ICOD) THEN
      ! Biperiodicization of Wsf/Wsmax
      IF (LSOLV.OR.LMSE) THEN
        ! ISBA option
        IF (LLARG .AND. LLD2 .AND. LLSM .AND. LLIVG .AND. LLSAB) THEN
          LLHMT=.FALSE.
          CALL ACSOLW(YDML_PHY_MF%YRPHY1,KST,KND,KFPROMA,ZARG,ZD2,ZLSM,ZIVG,ZSAB,LLHMT,ZWFC,&
           & ZWPMX,ZWSAT,ZWSMX,ZWWILT)
        ELSE
          CALL ABOR1('FPFILLB : MISSING FIELDS TO CALL ACSOLW !')
        ENDIF
      ELSE
        ZWSMX(KST:KND)=PWSXI
      ENDIF
      DO JI=KST,KND
        POUT(JI,JF)=PGIN(JI,JF)/ZWSMX(JI)
      ENDDO
    ELSEIF(IC == GFP%DSW%ICOD) THEN
      ! Compute Wpmax
      IF (LSOLV.OR.LMSE) THEN
        ! ISBA option
        IF (LLARG .AND. LLD2 .AND. LLSM .AND. LLIVG .AND. LLSAB) THEN
          LLHMT=.FALSE.
          CALL ACSOLW(YDML_PHY_MF%YRPHY1,KST,KND,KFPROMA,ZARG,ZD2,ZLSM,ZIVG,ZSAB,LLHMT,ZWFC,&
           & ZWPMX,ZWSAT,ZWSMX,ZWWILT)
        ELSE
          CALL ABOR1('FPFILLB : MISSING FIELDS TO CALL ACSOLW !')
        ENDIF
      ELSE
        ZWPMX(KST:KND)=PWDXI
      ENDIF
      IF (NFPCLI <= 2) THEN
        ! Biperiodicization of Wp/Wpmax
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)/ZWPMX(JI)
        ENDDO
      ELSE
        ! Biperiodicization of (Wp/Wpmax -Wpclim/Wpclim.max)
        IF (ICDSW > 0) THEN
          DO JI=KST,KND
            POUT(JI,JF)=PGIN(JI,JF)/ZWPMX(JI)-PCLI(JI,ICDSW)
          ENDDO
        ELSE
          CALL ABOR1('FPFILLB : ERROR ICDSW')
        ENDIF
      ENDIF
    ELSEIF(IC == GFP%FDSW%ICOD) THEN
      ! Biperiodicization of Wdf/Wdmax
      IF (LSOLV.OR.LMSE) THEN
        ! ISBA option
        IF (LLARG .AND. LLD2 .AND. LLSM .AND. LLIVG .AND. LLSAB) THEN
          LLHMT=.FALSE.
          CALL ACSOLW(YDML_PHY_MF%YRPHY1,KST,KND,KFPROMA,ZARG,ZD2,ZLSM,ZIVG,ZSAB,LLHMT,ZWFC,&
           & ZWPMX,ZWSAT,ZWSMX,ZWWILT)
        ELSE
          CALL ABOR1('FPFILLB : MISSING FIELDS TO CALL ACSOLW !')
        ENDIF
      ELSE
        ZWPMX(KST:KND)=PWDXI
      ENDIF
      DO JI=KST,KND
        POUT(JI,JF)=PGIN(JI,JF)/ZWPMX(JI)
      ENDDO
    ELSEIF(IC == GFP%SD%ICOD) THEN
      IF (NFPCLI <= 2) THEN
        ! Biperiodicization of absolute snow depth
        POUT(KST:KND,JF)=PGIN(KST:KND,JF)
      ELSE
        ! Biperiodicization of snow depth anomaly
        IF (ICSND > 0) THEN
          DO JI=KST,KND
            POUT(JI,JF)=PGIN(JI,JF)-PCLI(JI,ICSND)
          ENDDO
        ELSE
          CALL ABOR1('FPFILLB : CLIM. SNOW DEPTH MISSING !')
        ENDIF
      ENDIF
    ELSEIF(IC == GFP%X2T%ICOD) THEN
      ! Biperiodicization of T2m-Ts
      IF (LLTS0) THEN
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)-ZTS(JI)
        ENDDO
      ELSE
        CALL ABOR1('FPFILLB : SURFTEMPERATURE MISSING !')
      ENDIF
    ELSEIF(IC == GFP%XX2T%ICOD .OR. IC == GFP%XN2T%ICOD) THEN
      ! Biperiodicization of Tx-Tcls
      IF (LLTCLS) THEN
        DO JI=KST,KND
          POUT(JI,JF)=PGIN(JI,JF)-ZTCLS(JI)
        ENDDO
      ELSE
        CALL ABOR1('FPFILLB : CLSTEMPERATURE MISSING !')
      ENDIF
    ELSEIF(IC == GFP%X2RH%ICOD) THEN
      ! Biperiodicization of HU2m-HUs
      IF (LLHS0) THEN
        POUT(KST:KND,JF)=PGIN(KST:KND,JF)-ZRHS(KST:KND)
      ELSE
        CALL ABOR1('FPFILLB : SURF.REL.HUMIDITY MISSING !')
      ENDIF

    ELSE

      POUT(KST:KND,JF)=PGIN(KST:KND,JF)

    ENDIF

  ENDDO

END SELECT

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FPFILLB',1,ZHOOK_HANDLE)
END SUBROUTINE FPFILLB
