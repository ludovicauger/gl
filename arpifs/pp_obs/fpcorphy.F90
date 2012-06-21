SUBROUTINE FPCORPHY(KST,KEND,KFPROMA,KFIELDS,KFLDROW,PROW,KAUX,&
                    &PAUX,KICLAC,KCLI,PCLI,CDNAME,LDUSE)


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSFSU
USE YOMAFN   , ONLY : CNLSM    ,CNST     ,CNDST    ,CNCVGW   ,&
            &CNSSW    ,CNDSW    ,CNSD     ,CNSR     ,CNCUGW   ,&
            &CNAL     ,CNEMIS   ,CNSDOG   ,CNVEG    ,CNSWL1   ,&
            &CNSWL2   ,CNSWL3   ,CNSWL4   ,CNSRC    ,CNCDUTP  ,&
            &CNCHAR   ,CNCLSP   ,CNCCP    ,CNCLSS   ,CNIC     ,&
            &CNCCSF   ,CNCSSR   ,CNCSMR   ,CNCTSR   ,CNXTCC   ,CNX2T    ,&
            &CNX2RH   ,CNXCCC   ,CNXHCC   ,CNXMCC   ,CNXLCC   ,&
            &CNXX2T   ,CNXN2T   ,CNXLSP   ,CNXCP    ,CNXLSS   ,&
            &CNXCSF   ,CNXSSR   ,CNXTSR   ,CNIVEG   ,CNALSN   ,&
            &CNSNDE   ,CNFDSW   ,CNCUSS   ,CNCVSS   ,TFP_FIS  ,&
            &CNDPAT   ,CND2     ,CNARG    ,CNSAB    ,CNRSMIN  ,&
            &CNLAN    ,CNCDSW   ,CNCSSW   ,CNRDSW   ,CNBSR    ,&
            &CNPSRHU  ,CNPADOU  ,CNPADOV  ,CNX10FF  ,CNPFSU   ,&
            &CNXCAPE  ,CNXGUST  ,CNXCLPH  ,CNHV     ,&
            &CNZ0H    ,CNLAI    ,CNBLH    ,CNSUND   ,CNCI     ,&
            &CNASN    ,CNRSN    ,CNCVL    ,CNCVH    ,CNTVL    ,&
            &CNXX2HU  ,CNXN2HU  ,CNRDST   ,&
            &CNTVH    ,CNFSSW   ,CNACOT   ,CNALS    ,CNALV    ,CNBAAL
USE YOMFPC   , ONLY : WSXO     ,WDXO     ,NFPCLI    ,NFPLAKE
USE YOMCST   , ONLY : RG       ,RTT
USE YOMSTA   , ONLY : RDTDZ1
USE YOMPHY1  , ONLY : ALBMAX   ,ALBMIN   ,RHOMAX   ,RHOMIN   ,GWPIMX    ,&
            &GWLMX
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOETHF   , ONLY : RHOH2O
USE YOESOIL  , ONLY : RDAW     ,RWSAT    ,RWLMAX   ,RALFMINSN,&
            &RALFMAXSN,RHOMINSN ,RHOMAXSN
USE YOEVEG   , ONLY : NVTYPES  ,RVLAI
USE YOERDI   , ONLY : RALBSEAD
USE YOMRFPDS , ONLY : MFPLSMO  ,MFPFISO  ,MFPCSTO  ,MFPCSWO  ,&
            &MFPSDO   ,MFPDSTO  ,MFPDSWO  ,MFPIVEGO ,MFPARGO  ,&
            &MFPSABO  ,MFPD2O   ,MFPVEGO  ,MFPGZ0O  ,MFPBSRO  ,&
            &MFPDEVO  ,MFPLAIO
USE PTRFPB2  , ONLY : MATS0    ,MAHS0    ,MAFIS    ,MAACT    ,MASDO  ,&
            &MAT2M   ,MAQ2M    ,MATSI
USE YOMCLI   , ONLY : SMASK    ,SZZ0N    ,SALBN    ,SALBX    ,&
            &SALBM    ,SEMIN    ,SEMIX    ,SEMIM    ,SDEPN    ,&
            &SDEPX    ,SARGN    ,SARGX    ,SSABN    ,SSABX    ,&
            &SRSMN    ,SRSMX    ,SZZ0M    ,STHER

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
!       FPHOR12 , ACSOLW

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
!        Modified : 99-03-15 by D. Giard (Wdf,Hu,gZ0,Wsf,ACSOLW)
!        R. El Khatib : hierarchic corrections to preserve from strange
!                       data from climatology row
!        1999-04-19, J.M. Piriou: Moon radiation.
!      R. El Khatib 99-11-23 Fix after extrapolation of index of vegetation
!      R. El Khatib 00-01-28 Fix : fields from auxilary row are already corrected
!                            because FPSURF calls FPCORPHY 
!      J. Boutahar: 2000-03-01 new treatment of the Lakes in Fullpos
!      R. El Khatib: 2000-03-28 Remove some hard-coded names
!      Vanda Costa  2000-10-23 add the corrections for inteception content and
!                              resistance to evapotranspiration
!        Modified : 00-10-25 by D. Giard (Als,Alv)
!      R. El Khatib: 00-08-04 Fix : clim snow depth to be corrected with clim surf. temperature
!      R. El Khatib : 00-07-24 Fix on Tx/Tn
!      R. El Khatib : 00-08-09 Search in aux row first.
!      R. El Khatib : 01-05-04 Duration of total precipitations,HUn,HUx
!      R. El Khatib : 01-06-14 LFPLAKE => NFPLAKE
!      R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLDROW


INTEGER_M,  INTENT(IN) :: KST, KEND, KFPROMA, KFIELDS, KAUX, KCLI
INTEGER_M,  INTENT(IN) :: KICLAC(KFPROMA)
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
!     ZRHS  : surface relative moisture
!     ZTS   : surface temperature
!     ZTCLS : cls temperature
!     ZRHCLS: cls relative moisture
!     ZSTDV : standard deviation of orography
!     ZD2   : soil depth
!     ZARG  : Clay
!     ZCLI  : working array
!     ZALT  : altitude correction for temperature
!     ZCSN  : climatology snow depth
!     ZCSSW : climatology relative surface soil water content
!     ZCDSW : climatology relative deep soil water content
!     ZDTSGDZ: (1./g)*(dT/dz)
!     ZLAI  : climatology leaf area index
!     ZVEG  : climatology vegetation
!     ZTSA  : interpolated surface temperature + altitude correction

REAL_B :: ZTT (KFPROMA),ZSCAL(KFPROMA),ZMIN (KFPROMA),ZMAX  (KFPROMA)
REAL_B :: ZSEA(KFPROMA),ZLSM (KFPROMA),ZCLI (KFPROMA),ZALT  (KFPROMA)
REAL_B :: ZRHS(KFPROMA),ZTS  (KFPROMA),ZSTDV(KFPROMA),ZARG  (KFPROMA)
REAL_B :: ZSAB(KFPROMA),ZIVG (KFPROMA),ZD2  (KFPROMA),ZWSMX (KFPROMA)
REAL_B :: ZWFC(KFPROMA),ZWPMX(KFPROMA),ZWSAT(KFPROMA),ZWWILT(KFPROMA)
REAL_B :: ZCSN(KFPROMA),ZCSSW(KFPROMA),ZCDSW(KFPROMA),ZTCLS (KFPROMA)
REAL_B :: ZLAI(KFPROMA),ZVEG (KFPROMA),ZTSA (KFPROMA),ZRHCLS(KFPROMA)
CHARACTER CLLOCK*7

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAACT, IAARG, IAD2, IADSW, IAFIS, IAHS0, IAT2M, IAIVG, IASAB, &
            &IASDO, IASSW, IATS0, ICOR, IAVEG, IALAI, IAQ2M, JF, JI ,IVARSU, &
            &JVAR, IATSI

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLALT, LLARG, LLCDSW, LLCSN, LLCSSW, LLD2, LLHMT, LLIVG, LLRHS, &
          &LLSAB, LLSM, LLSTDV, LLTS, LLWX, LLDONE, LLVEG, LLLAI ,LLTCLS, &
          &LLRHCLS, LLTSA

!     LOCAL REAL SCALARS
REAL_B :: ZD, ZDTSGDZ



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
IAD2 =-999
IAARG=-999
IASAB=-999
IAIVG=-999
IASSW=-999
IADSW=-999
IALAI=-999
IAVEG=-999
IAT2M=-999
IAQ2M=-999
IATSI=-999
DO JF=1,KFIELDS
  IF (CDNAME(JF) == TFP_FIS%CLNAME) THEN
!         Interpolated orography
    IAFIS=JF
  ELSEIF (CDNAME(JF) == CNX2T) THEN
!         Cls temperature
    IAT2M=JF
  ELSEIF (CDNAME(JF) == CNX2RH) THEN
!         Cls relative moisture
    IAQ2M=JF
  ELSEIF (CDNAME(JF) == CNLSM) THEN
!         Land-sea mask
    IAACT=JF
  ELSEIF (CDNAME(JF) == CNSDOG) THEN
!         standardt deviation of orography
    IASDO=JF
  ELSEIF (CDNAME(JF) == CNST) THEN
!         Surface temperature
    IATS0=JF
  ELSEIF (CDNAME(JF) == CNPSRHU) THEN
!         Surface relative moisture
    IAHS0=JF
  ELSEIF (CDNAME(JF) == CND2) THEN
!         Soil depth
    IAD2 =JF
  ELSEIF (CDNAME(JF) == CNARG) THEN
!         Clay
    IAARG=JF
  ELSEIF (CDNAME(JF) == CNSAB) THEN
!         Sand
    IASAB=JF
  ELSEIF (CDNAME(JF) == CNIVEG) THEN
!         Index of vegetation
    IAIVG=JF
  ELSEIF (CDNAME(JF) == CNCSSW) THEN
!         Proportion of surface water content
    IASSW=JF
  ELSEIF (CDNAME(JF) == CNCDSW) THEN
!         Proportion of deep soil water content
    IADSW=JF
  ELSEIF (CDNAME(JF) == CNLAI) THEN
!         Leaf area index
    IALAI=JF
  ELSEIF (CDNAME(JF) == CNVEG) THEN
!        Vegetation 
    IAVEG=JF
  ELSEIF (CDNAME(JF) == CNRDST) THEN
!        Interpolated surface temperature
    IATSI=JF
  ENDIF
ENDDO

!*       2. CORRECT MAIN CLIMATOLOGY CONSTANTS
!           ----------------------------------

!     search in clim row, then in working row and at last in auxilary row.

!     2.1 Land-sea mask

LLSM=.TRUE.
LLDONE=.FALSE.
IF (MFPLSMO > 0) THEN
  ZLSM(KST:KEND)=PCLI(KST:KEND,MFPLSMO)
ELSEIF(LDUSE.AND.MAACT > 0) THEN
  ZLSM(KST:KEND)=PAUX(KST:KEND,MAACT)
  LLDONE=.TRUE.
ELSEIF (IAACT > 0) THEN
  ZLSM(KST:KEND)=PROW(KST:KEND,IAACT)
ELSE
  LLSM=.FALSE.
ENDIF
IF (LLSM.AND..NOT.LLDONE) THEN
  IF (LMPHYS) THEN
    ICOR=5
    ZTT(KST:KEND)=SMASK
    CALL FPHOR12(1,KST,KEND,ZLSM,1,KFPROMA,ICOR,ZSEA,ZCLI,ZMIN,&
     &ZMAX,ZSCAL,ZTT)
  ENDIF
ENDIF
IF (IAACT > 0) THEN
  PROW(KST:KEND,IAACT)=ZLSM(KST:KEND)
ENDIF

!     2.2 Standard deviation of orography

LLSTDV=.TRUE.
LLDONE=.FALSE.
IF (MFPDEVO > 0) THEN
  ZSTDV(KST:KEND)=PCLI(KST:KEND,MFPDEVO)
ELSEIF(LDUSE.AND.MASDO > 0) THEN
  ZSTDV(KST:KEND)=PAUX(KST:KEND,MASDO)
  LLDONE=.TRUE.
ELSEIF (IASDO > 0) THEN
  ZSTDV(KST:KEND)=PROW(KST:KEND,IASDO)
ELSE
  LLSTDV=.FALSE.
ENDIF
IF (LLSTDV.AND..NOT.LLDONE) THEN
  IF (LMPHYS) THEN
    ICOR=4
    ZMIN(KST:KEND)=_ZERO_
    CALL FPHOR12(1,KST,KEND,ZSTDV,1,KFPROMA,ICOR,ZSEA,ZLSM,ZMIN,&
     &ZMAX,ZSCAL,ZTT)
  ENDIF
ENDIF
IF (IASDO > 0) THEN
  PROW(KST:KEND,IASDO)=ZSTDV(KST:KEND)
ENDIF

!     2.3 Soil depth

LLD2=.TRUE.
IF (MFPD2O > 0) THEN
  ZD2(KST:KEND)=PCLI(KST:KEND,MFPD2O)
ELSEIF (IAD2 > 0) THEN
  ZD2(KST:KEND)=PROW(KST:KEND,IAD2)
ELSE
  LLD2=.FALSE.
ENDIF
IF (LLD2) THEN
  ICOR=8
  ZMIN(KST:KEND)=SDEPN
  ZMAX(KST:KEND)=SDEPX
  ZSEA(KST:KEND)=SDEPX
  IF (.NOT.LLSM) THEN
    CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
  ENDIF
  CALL FPHOR12(1,KST,KEND,ZD2,1,KFPROMA,ICOR,ZSEA,ZLSM,ZMIN,ZMAX,ZSCAL,ZTT)
ENDIF
IF (IAD2 > 0) THEN
  PROW(KST:KEND,IAD2)=ZD2(KST:KEND)
ENDIF

!     2.4 Clay

LLARG=.TRUE.
IF (MFPARGO > 0) THEN
  ZARG(KST:KEND)=PCLI(KST:KEND,MFPARGO)
ELSEIF (IAARG > 0) THEN
  ZARG(KST:KEND)=PROW(KST:KEND,IAARG)
ELSE
  LLARG=.FALSE.
ENDIF
IF (LLARG) THEN
  ICOR=8
  ZMIN(KST:KEND)=SARGN
  ZMAX(KST:KEND)=SARGX
  ZSEA(KST:KEND)=SARGN
  IF (.NOT.LLSM) THEN
    CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
  ENDIF
  CALL FPHOR12(1,KST,KEND,ZARG,1,KFPROMA,ICOR,ZSEA,ZLSM,ZMIN,ZMAX,ZSCAL,ZTT)
ENDIF
IF (IAARG > 0) THEN
  PROW(KST:KEND,IAARG)=ZARG(KST:KEND)
ENDIF

!     2.5 Sand

LLSAB=.TRUE.
IF (MFPSABO > 0) THEN
  ZSAB(KST:KEND)=PCLI(KST:KEND,MFPSABO)
ELSEIF (IASAB > 0) THEN
  ZSAB(KST:KEND)=PROW(KST:KEND,IASAB)
ELSE
  LLSAB=.FALSE.
ENDIF
IF (LLSAB) THEN
  ICOR=8
  ZMIN(KST:KEND)=SSABN
  ZMAX(KST:KEND)=SSABX
  ZSEA(KST:KEND)=SSABN
  IF (.NOT.LLSM) THEN
    CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
  ENDIF
  CALL FPHOR12(1,KST,KEND,ZSAB,1,KFPROMA,ICOR,ZSEA,ZLSM,ZMIN,ZMAX,ZSCAL,ZTT)
ENDIF
IF (IASAB > 0) THEN
  PROW(KST:KEND,IASAB)=ZSAB(KST:KEND)
ENDIF

!     2.6 Index of vegetation

LLIVG=.TRUE.
IF (MFPIVEGO > 0) THEN
  ZIVG(KST:KEND)=PCLI(KST:KEND,MFPIVEGO)
ELSEIF (IAIVG > 0) THEN
  ZIVG(KST:KEND)=PROW(KST:KEND,IAIVG)
ELSE
  LLIVG=.FALSE.
ENDIF
IF (LLIVG) THEN
!       Security to pseudo-interpolations/extrapolations :
  DO JI=KST,KEND
    ZIVG(JI)=MAX(1,MIN(5,NINT(ZIVG(JI))))
  ENDDO
ENDIF
IF (IAIVG > 0) THEN
  PROW(KST:KEND,IAIVG)=ZIVG(KST:KEND)
ENDIF

!     2.7 Vegetation 

LLVEG=.TRUE.
IF (MFPVEGO > 0) THEN
  ZVEG(KST:KEND)=PCLI(KST:KEND, MFPVEGO)  
ELSEIF (IAVEG > 0) THEN
  ZVEG(KST:KEND)=PROW(KST:KEND,IAVEG) 
ELSE
  LLVEG=.FALSE.
ENDIF
IF (LLVEG) THEN
  ICOR=8
  ZMIN(KST:KEND)=_ZERO_
  ZMAX(KST:KEND)=_ONE_
  ZSEA(KST:KEND)=_ZERO_
  IF (.NOT. LLSM) THEN
    CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK') 
  ENDIF
  CALL FPHOR12(1,KST,KEND,ZVEG,1,KFPROMA,ICOR,ZSEA,ZLSM,ZMIN,ZMAX,ZSCAL,ZTT)
  IF (IAVEG > 0) THEN
    PROW(KST:KEND, IAVEG)=ZVEG(KST:KEND)
  ENDIF
ENDIF

!     2.8 Leaf area index 

LLLAI=.TRUE.
IF (MFPLAIO > 0) THEN
  ZLAI(KST:KEND)=PCLI(KST:KEND, MFPLAIO)  
ELSEIF (IALAI > 0) THEN
  ZLAI(KST:KEND)=PROW(KST:KEND,IALAI) 
ELSE
  LLLAI=.FALSE.
ENDIF
IF (LLLAI) THEN
  ICOR=7
  ZMIN(KST:KEND)=_ZERO_
  ZSEA(KST:KEND)=_ZERO_
  IF (.NOT. LLSM) THEN
    CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK') 
  ENDIF
  CALL FPHOR12(1,KST,KEND,ZLAI,1,KFPROMA,ICOR,ZSEA,ZLSM,ZMIN,ZMAX,ZSCAL,ZTT)
  IF (IALAI > 0) THEN
    PROW(KST:KEND, IALAI)=ZLAI(KST:KEND)
  ENDIF
ENDIF

!*       3. CORRECT AUXILARY QUANTITIES
!           ---------------------------

!     3.1 Wsmax & Wpmax

LLWX=.TRUE.
IF (NFPCLI <= 2) THEN
!       Wsmax is the max. value from input field (or namelist)
  ZWSMX(KST:KEND)=WSXO
  ZWPMX(KST:KEND)=WDXO
ELSEIF (LLD2.AND.LLSAB.AND.LLARG.AND.LLIVG.AND.LLSM) THEN
!       Wsmax is computed by ACSOLW (ISBA scheme)
!       Computation is possible :
  LLHMT=.FALSE.
  CLLOCK='ACSOLW '
  CALL ACSOLW(KST,KEND,KFPROMA,ZARG,ZD2,ZLSM,ZIVG,ZSAB,LLHMT,&
   &ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK)
ELSE
  LLWX=.FALSE.
ENDIF

!     3.2 Relative surface moisture & cls moisture

LLRHS=.TRUE.
LLDONE=.FALSE.
IF(LDUSE.AND.MAHS0 > 0) THEN
  ZRHS(KST:KEND)=PAUX(KST:KEND,MAHS0)
  LLDONE=.TRUE.
ELSEIF (IAHS0 > 0) THEN
  ZRHS(KST:KEND)=PROW(KST:KEND,IAHS0)
ELSE
  LLRHS=.FALSE.
ENDIF
IF (LLRHS.AND..NOT.LLDONE) THEN
  ZMIN(KST:KEND)=_ZERO_
  ZMAX(KST:KEND)=_ONE_
  ZSCAL(KST:KEND)=_ONE_
  IF (LLSM) THEN
    ICOR=3
    CALL FPHOR12(1,KST,KEND,ZRHS,1,KFPROMA,ICOR,ZSEA,ZLSM,ZMIN,&
     &ZMAX,ZSCAL,ZTT)
  ELSE
    CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
  ENDIF
ENDIF
IF (IAHS0 > 0) THEN
  PROW(KST:KEND,IAHS0)=ZRHS(KST:KEND)
ENDIF

LLRHCLS=.TRUE.
LLDONE=.FALSE.
IF(LDUSE.AND.MAQ2M > 0) THEN
  ZRHCLS(KST:KEND)=PAUX(KST:KEND,MAQ2M)
  LLDONE=.TRUE.
ELSEIF (IAQ2M > 0) THEN
  ZRHCLS(KST:KEND)=PROW(KST:KEND,IAQ2M)
ELSE
  LLRHCLS=.FALSE.
ENDIF
IF (LLRHCLS.AND..NOT.LLDONE) THEN
! Anomaly HU2m-HUs => HU2m
  IF (LLRHS) THEN
    ZRHCLS(KST:KEND)=ZRHCLS(KST:KEND)+ZRHS(KST:KEND)
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=_ONE_
    ELSE
      ICOR=0
    ENDIF
    CALL FPHOR12(1,KST,KEND,ZRHCLS,1,KFPROMA,ICOR,ZSEA,ZLSM,ZMIN,&
     &ZMAX,ZSCAL,ZTT)
  ELSE
    CALL ABOR1('FPCORPHY : CANNOT FIND SURF. REL MOISTURE')
  ENDIF
ENDIF
IF (IAQ2M > 0) THEN
  PROW(KST:KEND,IAQ2M)=ZRHCLS(KST:KEND)
ENDIF

!     3.3 Altitude correction for interpolated fields

LLALT=.TRUE.
IF (MFPFISO > 0) THEN
  ZDTSGDZ=RDTDZ1/RG
  IF (LDUSE.AND.MAFIS > 0) THEN
    DO JI=KST,KEND
      ZALT(JI)=ZDTSGDZ*(PCLI(JI,MFPFISO)-PROW(JI,MAFIS))
    ENDDO
  ELSEIF (IAFIS > 0) THEN
    DO JI=KST,KEND
      ZALT(JI)=ZDTSGDZ*(PCLI(JI,MFPFISO)-PROW(JI,IAFIS))
    ENDDO
  ELSE
    LLALT=.FALSE.
  ENDIF
ELSE
  LLALT=.FALSE.
ENDIF

!     3.4 Interpolated Surface temperature + altitude correction
!         (for local use only)

LLTSA=.TRUE.
IF (LDUSE.AND.MATSI > 0) THEN
  ZTSA(KST:KEND)=PAUX(KST:KEND,MATSI)
ELSEIF (IATSI > 0) THEN
  ZTSA(KST:KEND)=PROW(KST:KEND,IATSI)
ELSE
  LLTSA=.FALSE.
ENDIF
IF (LLTSA) THEN
  IF (NFPCLI == 1) THEN
!   Don't do altitude correction if ECMWF
    IF (LMPHYS) THEN
      IF (LLALT) THEN
        ZTSA(KST:KEND)=ZTSA(KST:KEND)+ZALT(KST:KEND)
      ELSE
        CALL ABOR1('FPCORPHY : CAN T FIND ALTITUDE CORRECTION')
      ENDIF
    ENDIF
  ENDIF
ENDIF

!     3.4 Surface temperature

LLTS=.TRUE.
LLDONE=.FALSE.
IF(LDUSE.AND.MATS0 > 0) THEN
  ZTS(KST:KEND)=PAUX(KST:KEND,MATS0)
  LLDONE=.TRUE.
ELSEIF (IATS0 > 0) THEN
  ZTS(KST:KEND)=PROW(KST:KEND,IATS0)
ELSE
  LLTS=.FALSE.
ENDIF
IF (LLTS.AND..NOT.LLDONE) THEN
  IF (NFPCLI <= 1) THEN
    IF (NFPCLI == 1) THEN
!           Don't do altitude correction if ECMWF
      IF (LMPHYS) THEN
        IF (LLALT) THEN
          ZTS(KST:KEND)=ZTS(KST:KEND)+ZALT(KST:KEND)
        ELSE
          CALL ABOR1('FPCORPHY : CAN T FIND ALTITUDE CORRECTION')
        ENDIF
      ENDIF
    ENDIF
  ELSEIF (NFPCLI >= 2) THEN
!   Anomaly Ts-T*  => Ts
    ZTS(KST:KEND)=ZTS(KST:KEND)+PCLI(KST:KEND,MFPCSTO)
    IF (NFPLAKE == 1) THEN
!     correction for lakes & islands with climatology
      CALL FPLAKE(KST,KEND,KFPROMA,KICLAC,ZIVG,PCLI(1,MFPCSTO),ZTS)
    ELSEIF(NFPLAKE == -1) THEN
!     correction for lakes & islands with interpolated field
      CALL FPLAKE(KST,KEND,KFPROMA,KICLAC,ZIVG,ZTSA,ZTS)
    ENDIF
  ENDIF
  ZMIN(KST:KEND)=_ZERO_
  ICOR=4
  CALL FPHOR12(1,KST,KEND,ZTS,1,KFPROMA,ICOR,ZSEA,ZLSM,ZMIN,ZMAX,ZSCAL,ZTT)
ENDIF
IF (IATS0 > 0) THEN
  PROW(KST:KEND,IATS0)=ZTS(KST:KEND)
ENDIF

!     3.4 Climatology snow depth

IF (MFPSDO > 0) THEN
  LLCSN=.TRUE.
  IF (LLSM) THEN
    IF (LMPHYS) THEN
      ICOR=2
      ZSEA(KST:KEND)=PCLI(KST:KEND,MFPCSTO)
      ZTT(KST:KEND)=RTT
      ZSCAL(KST:KEND)=_ONE_
    ELSE
      ICOR=7
      ZSEA(KST:KEND)=_ZERO_
      ZMIN(KST:KEND)=_ZERO_
    ENDIF
    ZCSN(KST:KEND)=PCLI(KST:KEND,MFPSDO)
  ELSE
    CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
  ENDIF
  CALL FPHOR12(1,KST,KEND,ZCSN,1,KFPROMA,ICOR,ZSEA,ZLSM,ZMIN,ZMAX,ZSCAL,ZTT)
ELSE
  LLCSN=.FALSE.
ENDIF

!     3.5 Proportion of surface water content

LLCSSW=.TRUE.
IF (MFPCSWO > 0) THEN
  ZCSSW(KST:KEND)=PCLI(KST:KEND,MFPCSWO)
ELSEIF (IASSW > 0) THEN
  ZCSSW(KST:KEND)=PROW(KST:KEND,IASSW)
ELSE
  LLCSSW=.FALSE.
ENDIF
IF (LLCSSW) THEN
  IF (LMPHYS) THEN
    IF (LLSM) THEN
      ICOR=8
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=_ONE_
      ZSEA(KST:KEND)=_ONE_
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF
    CALL FPHOR12(1,KST,KEND,ZCSSW,1,KFPROMA,ICOR,ZSEA,ZLSM,&
     &ZMIN,ZMAX,ZSCAL,ZTT)
  ENDIF
ENDIF

!     3.6 Proportion of deep soil water content

LLCDSW=.TRUE.
IF (MFPDSWO > 0) THEN
  ZCDSW(KST:KEND)=PCLI(KST:KEND,MFPDSWO)
ELSEIF (IADSW > 0) THEN
  ZCDSW(KST:KEND)=PROW(KST:KEND,IADSW)
ELSE
  LLCDSW=.FALSE.
ENDIF
IF (LLCDSW) THEN
  IF (LMPHYS) THEN
    IF (LLSM) THEN
      ICOR=8
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=_ONE_
      ZSEA(KST:KEND)=_ONE_
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF
    CALL FPHOR12(1,KST,KEND,ZCDSW,1,KFPROMA,ICOR,ZSEA,ZLSM,&
     &ZMIN,ZMAX,ZSCAL,ZTT)
  ENDIF
ENDIF

!     3.3 Cls temperature

LLTCLS=.TRUE.
LLDONE=.FALSE.
IF (LDUSE.AND.MAT2M > 0) THEN
  ZTCLS(KST:KEND)=PAUX(KST:KEND,MAT2M)
  LLDONE=.TRUE.
ELSEIF (IAT2M > 0) THEN
  ZTCLS(KST:KEND)=PROW(KST:KEND,IAT2M)
ELSE
  LLTCLS=.FALSE.
ENDIF
IF (LLTCLS.AND..NOT.LLDONE) THEN
  IF (LLTS) THEN
!   Anomaly T2m-Ts => T2m
    ZTCLS(KST:KEND)=ZTCLS(KST:KEND)+ZTS(KST:KEND)
    ZMIN(KST:KEND)=_ZERO_
    ICOR=4
    CALL FPHOR12(1,KST,KEND,ZTCLS,1,KFPROMA,ICOR,ZSEA,ZLSM,ZMIN,ZMAX,ZSCAL,ZTT)
  ELSE
    CALL ABOR1('FPCORPHY : CANNOT FIND SURFACE TEMPERATURE')
  ENDIF
ENDIF
IF (IAT2M > 0) THEN
  PROW(KST:KEND,IAT2M)=ZTCLS(KST:KEND)
ENDIF



!*       4. CURRENT CORRECTIONS ON OTHER FIELDS
!           -----------------------------------

DO JF=1,KFIELDS

! Identification of any free surface field :
  IVARSU=0
  DO JVAR=1,JPOSFSU
    IF (CDNAME(JF) == CNPFSU(JVAR)) THEN
      IVARSU=JVAR
      EXIT
    ENDIF
  ENDDO

!       Security presets :
  ZSEA (KST:KEND)=-99999._JPRB
  ZMIN (KST:KEND)=+99999._JPRB
  ZMAX (KST:KEND)=-99999._JPRB
  ZSCAL(KST:KEND)=+10000._JPRB
  ZTT  (KST:KEND)=-99999._JPRB

!     4.1 Deep soil temperature

  IF (CDNAME(JF) == CNDST) THEN
    IF (LLSM.AND.LLTS) THEN
      ZSEA(KST:KEND)=ZTS(KST:KEND)
      ICOR=1
      ZSCAL(KST:KEND)=_ONE_
      IF (NFPCLI <= 1) THEN
!             Anomaly Tp-Ts  => Tp
        PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+ZTS(KST:KEND)
      ELSEIF (NFPCLI >= 2) THEN
!       Anomaly Tp-T*  => Tp
        DO JI=KST,KEND
          PROW(JI,JF)=PROW(JI,JF)+PCLI(JI,MFPDSTO)
        ENDDO
        IF (NFPLAKE /= 0) THEN
!         correction for lakes & islands
          CALL FPLAKE(KST,KEND,KFPROMA,KICLAC,ZIVG,PCLI(1,MFPDSTO),PROW(1,JF))
        ENDIF
      ENDIF
    ELSE
      CALL ABOR1('FPCORPHY : CAN T COMPUTE DEEP SOIL TEMP.')
    ENDIF

!     4.2 Surface water content

  ELSEIF (CDNAME(JF) == CNSSW) THEN
    IF (LLSM.AND.LLWX) THEN
      ZSCAL(KST:KEND)=ZWSMX(KST:KEND)
      IF (NFPCLI >= 2) THEN
!       (Ws/Wsmax - Wsr) => Ws/Wsmax
        IF (LLCSSW) THEN
          PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+ZCSSW(KST:KEND)
          IF (NFPLAKE /= 0) THEN
!           correction for lakes & islands
            CALL FPLAKE(KST,KEND,KFPROMA,KICLAC,ZIVG,PCLI(1,MFPCSWO),&
             &PROW(1,JF))
          ENDIF
        ELSE
          CALL ABOR1('FPCORPHY : CLIM.PROP. OF SURF.WATER CONTENT MISSING')
        ENDIF
      ENDIF
      ZMIN(KST:KEND)=_ZERO_
      IF (LMPHYS) THEN
        ZMAX(KST:KEND)=_ONE_
        ICOR=3
      ELSE
        ICOR=-3
      ENDIF
    ELSE
      CALL ABOR1('FPCORPHY : CAN T COMPUTE WATER CONTENTS')
    ENDIF

!     4.3 Superficial soil ice content

  ELSEIF (CDNAME(JF) == CNFSSW) THEN
    IF (LMPHYS) THEN
      IF (LLSM.AND.LLWX) THEN
        ZSCAL(KST:KEND)=ZWSMX(KST:KEND)
        ZMIN(KST:KEND)=_ZERO_
        ZMAX(KST:KEND)=_ONE_
        ZSEA(KST:KEND)=_ZERO_
        ICOR=10
      ELSE
        CALL ABOR1('FPCORPHY : CAN T COMPUTE WATER CONTENTS')
      ENDIF
    ELSE
      ICOR=0
    ENDIF

!     4.4 Deep soil water content

  ELSEIF (CDNAME(JF) == CNDSW) THEN
    IF (LLSM.AND.LLWX) THEN
      ZSCAL(KST:KEND)=ZWPMX(KST:KEND)
      IF (NFPCLI >= 2) THEN
!       (Wp/Wpmax - Wpr) => Wp/Wpmax
        IF (LLCDSW) THEN
          PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+ZCDSW(KST:KEND)
          IF (NFPLAKE /= 0) THEN
!           correction for lakes & islands
            CALL FPLAKE(KST,KEND,KFPROMA,KICLAC,ZIVG,PCLI(1,MFPDSWO),&
             &PROW(1,JF))
          ENDIF
        ELSE
          CALL ABOR1('FPCORPHY : CLIM.PROP. OF DEEP SOIL.WATER MISSING')
        ENDIF
      ENDIF
      ZMIN(KST:KEND)=_ZERO_
      IF (LMPHYS) THEN
        ZMAX(KST:KEND)=_ONE_
        ICOR=3
      ELSE
        ICOR=-3
      ENDIF
    ELSE
      CALL ABOR1('FPCORPHY : CAN T COMPUTE WATER CONTENTS')
    ENDIF

!     4.5 Deep soil ice content

  ELSEIF (CDNAME(JF) == CNFDSW) THEN
    IF (LMPHYS) THEN
      IF (LLSM.AND.LLWX) THEN
        ZSCAL(KST:KEND)=ZWPMX(KST:KEND)
        ZMIN(KST:KEND)=_ZERO_
        ZMAX(KST:KEND)=MIN(_ONE_,GWPIMX/ZSCAL(KST:KEND))
        ZSEA(KST:KEND)=_ZERO_
        ICOR=10
      ELSE
        CALL ABOR1('FPCORPHY : CAN T COMPUTE WATER CONTENTS')
      ENDIF
    ELSE
      ICOR=0
    ENDIF

!     4.6 ECMWF extra fields : soil reservoir contents

  ELSEIF (CDNAME(JF) == CNSRC) THEN
    IF (LLSM) THEN
      ICOR=8
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=MAXVAL(RVLAI(1:NVTYPES))*RWLMAX*RHOH2O
      ZSEA(KST:KEND)=_ZERO_
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF

!     4.7 ECMWF extra fields : Charnock parameter

  ELSEIF (CDNAME(JF) == CNCHAR) THEN
!         => use option #7 by reversing land and sea roles :
    IF (LLSM) THEN
      ICOR=7
      DO JI=KST,KEND
        ZCLI(JI)=_ONE_-ZLSM(JI)
      ENDDO
      ZSEA(KST:KEND)=0.018_JPRB
      ZMIN(KST:KEND)=0.005_JPRB
      CALL FPHOR12(JF,KST,KEND,PROW,KFLDROW,KFPROMA,ICOR,ZSEA,&
       &ZCLI,ZMIN,ZMAX,ZSCAL,ZTT)
      ICOR=0
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF

!     4.8 ECMWF extra fields SWL1

  ELSEIF (CDNAME(JF) == CNSWL1) THEN
    IF (LLSM) THEN
      ICOR=8
      ZD=RDAW(1)
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=(RWSAT/RDAW(1))*ZD*RHOH2O
      ZSEA(KST:KEND)=_ZERO_
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF

!     4.9 ECMWF extra fields SWL2

  ELSEIF (CDNAME(JF) == CNSWL2) THEN
    IF (LLSM) THEN
      ICOR=8
      ZD=RDAW(2)
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=(RWSAT/RDAW(1))*ZD*RHOH2O
      ZSEA(KST:KEND)=_ZERO_
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF

!     4.10 ECMWF extra fields SWL3

  ELSEIF (CDNAME(JF) == CNSWL3) THEN
    IF (LLSM) THEN
      ICOR=8
      ZD=RDAW(3)
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=(RWSAT/RDAW(1))*ZD*RHOH2O
      ZSEA(KST:KEND)=_ZERO_
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF

!     4.11 ECMWF extra fields SWL4

  ELSEIF (CDNAME(JF) == CNSWL4) THEN
    IF (LLSM) THEN
      ICOR=8
      ZD=RDAW(4)
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=(RWSAT/RDAW(1))*ZD*RHOH2O
      ZSEA(KST:KEND)=_ZERO_
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF

  ELSEIF (CDNAME(JF) == CNASN) THEN
!         Snow albedo
    ZMIN(KST:KEND)=RALFMINSN
    ZMAX(KST:KEND)=RALFMAXSN
    ICOR=8
    ZSEA(KST:KEND)=RALBSEAD
    IF (MFPLSMO > 0) THEN
      ZLSM(KST:KEND)=PCLI(KST:KEND,MFPLSMO)
    ELSEIF(LDUSE.AND.MAACT > 0) THEN
      ZLSM(KST:KEND)=PAUX(KST:KEND,MAACT)
    ELSEIF (IAACT > 0) THEN
      ZLSM(KST:KEND)=PROW(KST:KEND,IAACT)
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF
  ELSEIF (CDNAME(JF) == CNCI) THEN
!         Ice concentration
    ICOR=6
    ZMIN(KST:KEND)=_ZERO_
    ZMAX(KST:KEND)=_ONE_
  ELSEIF (CDNAME(JF) == CNRSN) THEN
!         Snow density
    ICOR=6
    ZMIN(KST:KEND)=RHOMINSN
    ZMAX(KST:KEND)=RHOMAXSN
  ELSEIF (CDNAME(JF) == CNCVH) THEN
!         High vegetation fraction
    ICOR=6
    ZMIN(KST:KEND)=_ZERO_
    ZMAX(KST:KEND)=_ONE_
  ELSEIF (CDNAME(JF) == CNCVL) THEN
!         Low vegetation fraction
    ICOR=6
    ZMIN(KST:KEND)=_ZERO_
    ZMAX(KST:KEND)=_ONE_

!     4.13 Snow cover

  ELSEIF (CDNAME(JF) == CNSD) THEN
    IF (LLSM) THEN
      IF (LMPHYS) THEN
        IF (LLTS) THEN
          ICOR=2
          ZSEA(KST:KEND)=ZTS(KST:KEND)
          ZTT(KST:KEND)=RTT
          ZSCAL(KST:KEND)=_ONE_
        ELSE
          CALL ABOR1('FPCORPHY : CANNOT FIND SURF.TEMPERATURE')
        ENDIF
      ELSE
        ICOR=7
        ZSEA(KST:KEND)=_ZERO_
        ZMIN(KST:KEND)=_ZERO_
      ENDIF
    ELSE
      CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
    ENDIF
    IF (NFPCLI >= 2) THEN
!           Snow cover anomaly => Snow cover
      IF (LLCSN) THEN
        PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+ZCSN(KST:KEND)
      ELSE
        CALL ABOR1('FPCORPHY : CANNOT FIND CLIM. SNOW DEPTH')
      ENDIF
    ENDIF

!     4.14 Albedo

  ELSEIF (CDNAME(JF) == CNAL  .OR. CDNAME(JF) == CNBAAL .OR. &
         &CDNAME(JF) == CNALS .OR. CDNAME(JF) == CNALV  ) THEN
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=SALBN
      ZMAX(KST:KEND)=SALBX
    ELSE
      ICOR=0
    ENDIF

!     4.15 Emissivity

  ELSEIF (CDNAME(JF) == CNEMIS) THEN
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=SEMIN
      ZMAX(KST:KEND)=SEMIX
    ELSE
      ICOR=0
    ENDIF

!     4.16 Maximum proportion of vegetation

  ELSEIF (CDNAME(JF) == 'SURFPROP.VEG.MAX') THEN
    IF (LMPHYS) THEN
      IF (LLSM) THEN
        ICOR=8
        ZMIN(KST:KEND)=_ZERO_
        ZMAX(KST:KEND)=_ONE_
        ZSEA(KST:KEND)=_ZERO_
      ELSE
        CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
      ENDIF
    ELSE
      ICOR=0
    ENDIF

!     4.17 Model Roughness lenth * g

  ELSEIF (CDNAME(JF) == 'INTSURFZ0.FOIS.G' .OR. &
   &CDNAME(JF) == 'INTSURFGZ0.THERM') THEN
    IF (LMPHYS) THEN
      ICOR=4
      ZMIN(KST:KEND)=_ZERO_
    ELSE
      ICOR=0
    ENDIF

!     4.17 Climatology Roughness lenth * g

  ELSEIF (CDNAME(JF) == CNSR.OR.CDNAME(JF) == CNBSR) THEN
    IF (LMPHYS) THEN
      IF (LLSM) THEN
        ICOR=7
        ZMIN(KST:KEND)=SZZ0N*RG
        ZSEA(KST:KEND)=SZZ0M*RG
      ELSE
        CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
      ENDIF
    ELSE
      ICOR=0
    ENDIF

!     4.18 Climatology Thermal roughness lenth * g

  ELSEIF (CDNAME(JF) == CNZ0H) THEN
    IF (LMPHYS) THEN
      IF (LLSM) THEN
        ICOR=7
        ZMIN(KST:KEND)=STHER*SZZ0N*RG
        ZSEA(KST:KEND)=SZZ0M*RG
      ELSE
        CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
      ENDIF
    ELSE
      ICOR=0
    ENDIF

!     4.19 Leaf Area Index ; vegetation roughness lenth * g

  ELSEIF (CDNAME(JF) == CNLAI.OR.CDNAME(JF) == 'SURFZ0VEG.FOIS.G') THEN
    IF (LMPHYS) THEN
      IF (LLSM) THEN
        ICOR=7
        ZMIN(KST:KEND)=_ZERO_
        ZSEA(KST:KEND)=_ZERO_
      ELSE
        CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
      ENDIF
    ELSE
      ICOR=0
    ENDIF

!     4.20 Stomatal Minimum resistance

  ELSEIF (CDNAME(JF) == CNRSMIN) THEN
    IF (LMPHYS) THEN
      IF (LLSM) THEN
        ICOR=8
        ZMIN(KST:KEND)=SRSMN
        ZMAX(KST:KEND)=SRSMX
        ZSEA(KST:KEND)=SRSMX
      ELSE
        CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
      ENDIF
    ELSE
      ICOR=0
    ENDIF

!     4.21 Snow albedo

  ELSEIF (CDNAME(JF) == CNALSN) THEN
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=ALBMIN
      ZMAX(KST:KEND)=ALBMAX
    ELSE
      ICOR=0
    ENDIF

!     4.22 Snow density

  ELSEIF (CDNAME(JF) == CNSNDE) THEN
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=RHOMIN
      ZMAX(KST:KEND)=RHOMAX
    ELSE
      ICOR=0
    ENDIF

!     4.23 Anisotropy coefficient of topography

  ELSEIF (CDNAME(JF) == CNACOT) THEN
    IF (LMPHYS) THEN
      ICOR=4
      ZMIN(KST:KEND)=_ZERO_
    ELSE
      ICOR=0
    ENDIF

!     4.24 Direction of principal axis of topography

  ELSEIF (CDNAME(JF) == CNDPAT) THEN
    DO JI=KST,KEND
      PROW(JI,JF)=ATAN(TAN(PROW(JI,JF)))
    ENDDO
    ICOR=0

!     4.25 Percentage of land ; Percentage of urbanisation

  ELSEIF (CDNAME(JF) == CNLAN.OR.CDNAME(JF) == 'SURFPROP.URBANIS') THEN
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=_ONE_
    ELSE
      ICOR=0
    ENDIF

!     4.26 Maximum soil depth

  ELSEIF (CDNAME(JF) == 'SURFEPAI.SOL.MAX') THEN
    IF (LMPHYS) THEN
      ICOR=8
      ZMIN(KST:KEND)=SDEPN
      ZMAX(KST:KEND)=SDEPX
      ZSEA(KST:KEND)=SDEPX
      IF (.NOT.LLSM) THEN
        CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
      ENDIF
    ELSE
      ICOR=0
    ENDIF

!     4.27 Relaxation deep soil wetness

  ELSEIF (CDNAME(JF) == CNRDSW) THEN
    IF (LMPHYS) THEN
      IF (LLSM) THEN
        ICOR=8
        ZMIN(KST:KEND)=_ZERO_
        ZMAX(KST:KEND)=_ONE_
        ZSEA(KST:KEND)=_ONE_
      ELSE
        CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
      ENDIF
    ELSE
      ICOR=0
    ENDIF

!     4.28 Components of vector anisotropy

  ELSEIF (CDNAME(JF) == CNPADOU.OR.CDNAME(JF) == CNPADOV) THEN
    IF (LLSTDV) THEN
      ICOR=10
      ZMIN(KST:KEND)=-ZSTDV(KST:KEND)**2
      ZMAX(KST:KEND)=+ZSTDV(KST:KEND)**2
      ZSEA(KST:KEND)=_ZERO_
      ZSCAL(KST:KEND)=_ONE_
    ELSE
      CALL ABOR1('FPCORPHY : MISSING STD.DEV OF OROG.')
    ENDIF

!     4.29 Precipitations

  ELSEIF (CDNAME(JF) == CNCLSP.OR.CDNAME(JF) == CNCCP &
   &.OR.CDNAME(JF) == CNCLSS.OR.CDNAME(JF) == CNCCSF &
   &.OR.CDNAME(JF) == CNCDUTP &
   &.OR.CDNAME(JF) == CNXLSP.OR.CDNAME(JF) == CNXCP &
   &.OR.CDNAME(JF) == CNXLSS.OR.CDNAME(JF) == CNXCSF) THEN
    IF (LMPHYS) THEN
      ICOR=4
      ZMIN(KST:KEND)=_ZERO_
    ELSE
      ICOR=0
    ENDIF

!     4.30 Solar or lunar fluxes

  ELSEIF (CDNAME(JF) == CNCSSR.OR.CDNAME(JF) == CNCTSR &
   &.OR.CDNAME(JF) == CNXSSR.OR.CDNAME(JF) == CNXTSR &
   &.OR.CDNAME(JF) == CNCSMR) THEN
    IF (LMPHYS) THEN
      ICOR=4
      ZMIN(KST:KEND)=_ZERO_
    ELSE
      ICOR=0
    ENDIF

!     4.31 Extrema of temperature at 2 meters

  ELSEIF (CDNAME(JF) == CNXX2T.OR.CDNAME(JF) == CNXN2T) THEN
    IF (LLTCLS) THEN
      PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+ZTCLS(KST:KEND)
    ELSE
      CALL ABOR1('FPCORPHY : CAN T FIND CLS TEMPERATURE')
    ENDIF
    ZMIN(KST:KEND)=_ZERO_
    ICOR=4

!     4.32 Extrema of relative moisture at 2 meters

  ELSEIF (CDNAME(JF) == CNXX2HU.OR.CDNAME(JF) == CNXN2HU) THEN
    IF (LLRHCLS) THEN
      PROW(KST:KEND,JF)=PROW(KST:KEND,JF)+ZRHCLS(KST:KEND)
    ELSE
      CALL ABOR1('FPCORPHY : CAN T FIND CLS RELATIVE MOISTURE')
    ENDIF
    ICOR=6
    ZMIN(KST:KEND)=_ZERO_
    ZMAX(KST:KEND)=_ONE_

!     4.34 Cloudiness

  ELSEIF (CDNAME(JF) == CNXTCC.OR.CDNAME(JF) == CNXCCC &
   &.OR.CDNAME(JF) == CNXHCC.OR.CDNAME(JF) == CNXMCC &
   &.OR.CDNAME(JF) == CNXLCC) THEN
    IF (LMPHYS) THEN
      ICOR=6
      ZMIN(KST:KEND)=_ZERO_
      ZMAX(KST:KEND)=_ONE_
    ELSE
      ICOR=0
    ENDIF

!     4.35 PBL wind velocity

  ELSEIF (CDNAME(JF) == CNX10FF .OR. CDNAME(JF) == CNXGUST) THEN
    ICOR=4
    ZMIN(KST:KEND)=_ZERO_

!     4.35 Model CAPE

  ELSEIF (CDNAME(JF) == CNXCAPE) THEN
    ICOR=4
    ZMIN(KST:KEND)=_ZERO_

!     4.35b Height of the PBL

  ELSEIF (CDNAME(JF) == CNXCLPH) THEN
    ICOR=4
    ZMIN(KST:KEND)=_ZERO_

!     4.36 Interception content 

  ELSEIF (CDNAME(JF) == CNIC) THEN
    IF (LMPHYS) THEN
      IF (LLSM) THEN
        IF (LLLAI) THEN
          IF (LLVEG) THEN
            ICOR=8
            ZMIN(KST:KEND)=_ZERO_
            ZMAX(KST:KEND)=GWLMX*ZLAI(KST:KEND)*ZVEG(KST:KEND)
            ZSEA(KST:KEND)=_ZERO_
          ELSE
            CALL ABOR1('FPCORPHY : VEGETATION CLIMATOLOGY IS MISSING')
          ENDIF
        ELSE
          CALL ABOR1('FPCORPHY : LAI CLIMATOLOGY IS MISSING')
        ENDIF
      ELSE
        CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
      ENDIF
    ELSE
      ICOR=0
    ENDIF

!     4.37 Resistance to evapotranspiration

  ELSEIF (CDNAME(JF) == CNHV) THEN
    IF (LMPHYS) THEN
      IF (LLSM) THEN
        ICOR=8
        ZMIN(KST:KEND)=_ZERO_
        ZMAX(KST:KEND)=_ONE_
        ZSEA(KST:KEND)=_ONE_
      ELSE
        CALL ABOR1('FPCORPHY : CANNOT FIND LAND-SEA MASK')
      ENDIF
    ELSE
      ICOR=0
    ENDIF

!     4.38 Free surface fields

  ELSEIF (IVARSU > 0) THEN
!   Compute here !
    ICOR=0

  ELSE

!    Else, nothing.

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
