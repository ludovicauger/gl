SUBROUTINE ENDVPOS(CDCONF)

!**** *ENDVPOS*  - END OF VERTICAL POST-PROCESSING

!     PURPOSE.
!     --------
!        TRANSFER OR COMPUTE POST-PROCESSED FIELDS ON HEIGT LEVELS OR ETA
!        LEVELS FROM THE HORIZONTALLY INTERPOLATED MODEL FIELDS

!**   INTERFACE.
!     ----------
!       *CALL* *ENDVPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!     CDCONF    : configuration of work

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION
!        pre-processed fields are the horizontally interpolated model fields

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
!        Modified by K. YESSAD (MARCH 1997):
!          - parallelisation of FULL-POS.
!        97-06-02 R.El Khatib 3 NH fields
!        R. El Khatib : 98-10-07 Simplified scanning
!        D.Dent       : 99-05-06 Support for log surface pressure
!    R. El Khatib : 00-07-31 Now reads horizontally interpolated model fields
!        R. El Khatib : 01-05-04 HUn, HUx
!        R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    R. El Khatib : 03-08-13 gfl
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      R. Engelen      15-Mar-2005 Greenhouse Gases
!        A. Untch      15-Mar-2005 Aerosols
!        J. Flemming 11-Apr-2005 Aerosol replaced with GEMS GRG
!    Y. Bouteloup      28-Jan-2005 Introduction of precipitation
!    G. Hello          28-Jan-2005 Snow, graupel and rain too
!    K. Yessad (Aug 2009): rewrite vertical interpolator in post-processing.
!    Y. Bouteloup  : 14-07-2009 Add radiative cloud water and ice (YIRAD and YLRAD)
!    R. El Khatib      09-Feb-2010 OMP parallelisation
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG
USE YOMFPDIM , ONLY : NFPDYNB  ,NAFPOS
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA  ,NFPSTART ,NFPEND
USE PTRFPB2  , ONLY : NFPVT0   ,MAFPTR
USE YOMRFPDS , ONLY : NRFPOS   ,MFPGMO   ,MOFPTR
USE YOMAFPB  , ONLY : AFPBUF   ,NSTAAFPB
USE YOMDFPB  , ONLY : HFPBUF   ,NSTAHFPB
USE YOMRFPB  , ONLY : RFPBUF   ,NSTARFPB
USE YOMPFPB  , ONLY : GFPBUF   ,NSTAGFPB
USE YOMFPC   , ONLY : NFPMASK
USE YOMVPOS  , ONLY : NXFPLEV  ,XFPLEV   ,QFPTYPE
USE YOMAFN   , ONLY : TFP_VW   ,TFP_WWS  ,TFP_LNSP ,TFP_FIS  , &
 & TFP_U    ,TFP_V    ,TFP_T    ,TFP_Q    ,TFP_L    ,TFP_I      , &
 & TFP_CLF  ,TFP_O3MX ,TFP_AERO ,TFP_GHG  ,TFP_GRG  ,TFP_EXT    , &
 & TFP_PD   ,TFP_SN   ,TFP_RR   ,TFP_LRAD ,TFP_IRAD , &
 & TFP_GR   ,TFP_HL   ,TFP_TKE  ,GFP_ST   ,GFP_RDST , &
 & GFP_INCTX,GFP_INCTN,GFP_SD   ,GFP_SSW  ,GFP_FSSW ,GFP_HV   , &
 & GFP_IDZ0 ,GFP_X2T  ,GFP_X2RH ,GFP_ITZ0 ,GFP_INCHX,GFP_INCHN, &
 & GFP_GFIS ,GFP_LSM  ,GFP_VEG  ,GFP_IVEG ,GFP_ARG  ,GFP_D2   , &
 & GFP_SAB  ,GFP_LAN  ,GFP_SST
USE TYPE_GFLFLDS, ONLY: TYPE_IGFLFLD

!     ------------------------------------------------------------------
IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
!     ------------------------------------------------------------------

!     ==== CONTROL VARIABLES ===

!     IDFP    : pointer of GDFP (output data)

REAL(KIND=JPRB) :: ZDFP(NFPROMA,NFPDYNB)  ! post-processed fields
REAL(KIND=JPRB) :: ZGT2(NFPROMA,0:NAFPOS) ! pre-processed fields
REAL(KIND=JPRB) :: ZCLI(NFPROMA,0:NRFPOS) ! climatology fields
REAL(KIND=JPRB) :: ZAUX(NFPROMA,0:NFPVT0) ! auxilary physical fields

! NB : (.,0) = adress of non-requested fields

!     ==== WORKING ARRAYS ===

! pre-processed surface pressure
REAL(KIND=JPRB) :: ZPST2(NFPROMA)
! pre-processed half levels true vertical velocity
REAL(KIND=JPRB) :: ZWHT2(NFPROMA,0:NFLEVG)
! Mixed surface temperature : output and interpolated
REAL(KIND=JPRB) :: ZTS(NFPROMA)

TYPE(TYPE_IGFLFLD) :: YLIN_GFL   ! GFL
INTEGER(KIND=JPIM) :: IUT2   ! U
INTEGER(KIND=JPIM) :: IVT2   ! V
INTEGER(KIND=JPIM) :: ITT2   ! T
INTEGER(KIND=JPIM) :: IWVE2  ! True vertical velocity ON UPPER HALF LEVELS
INTEGER(KIND=JPIM) :: IPDE2  ! NH Pressure departure
INTEGER(KIND=JPIM) :: ILNPT2 ! Ln(Ps)
INTEGER(KIND=JPIM) :: IFIST2 ! Surface geopotential (interpolated)
INTEGER(KIND=JPIM) :: IWWST2 ! True vertical velocity ON SURFACE

INTEGER(KIND=JPIM) :: IST, IEND, JBLOC, JLEV, JI

INTEGER(KIND=JPIM) :: IATS0, IATSI, IATXI, IATNI, IASD0, IASW0, IASF0, IAHV0
INTEGER(KIND=JPIM) :: IASR0, IAT2M, IAQ2M, IATR0, IAHXI, IAHNI, IASST
INTEGER(KIND=JPIM) :: ICFIS ,ICLSM ,ICVEG ,ICIVG ,ICARG ,ICD2 ,ICSAB, IALAN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "endpos.intfb.h"
#include "sc2rdgfp.intfb.h"
#include "sc2wrgfp.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ENDVPOS',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1. INITIALIZE LOCAL POINTERS FOR INPUT FIELDS
!           ------------------------------------------

! GFL:
YLIN_GFL%IQ=QFPTYPE%IGPX(TFP_Q%ICOD)
YLIN_GFL%IL=QFPTYPE%IGPX(TFP_L%ICOD)
YLIN_GFL%ILRAD=QFPTYPE%IGPX(TFP_LRAD%ICOD)
YLIN_GFL%II=QFPTYPE%IGPX(TFP_I%ICOD)
YLIN_GFL%IIRAD=QFPTYPE%IGPX(TFP_IRAD%ICOD)
YLIN_GFL%IA=QFPTYPE%IGPX(TFP_CLF%ICOD)
YLIN_GFL%IO3=QFPTYPE%IGPX(TFP_O3MX%ICOD)
YLIN_GFL%IS=QFPTYPE%IGPX(TFP_SN%ICOD)
YLIN_GFL%IRR=QFPTYPE%IGPX(TFP_RR%ICOD)
YLIN_GFL%IG=QFPTYPE%IGPX(TFP_GR%ICOD)
YLIN_GFL%IH=QFPTYPE%IGPX(TFP_HL%ICOD)
YLIN_GFL%ITKE=QFPTYPE%IGPX(TFP_TKE%ICOD)
YLIN_GFL%IGHG=QFPTYPE%IGPX(TFP_GHG(1)%ICOD)
YLIN_GFL%IAERO=QFPTYPE%IGPX(TFP_AERO(1)%ICOD)
YLIN_GFL%IGRG=QFPTYPE%IGPX(TFP_GRG(1)%ICOD)
YLIN_GFL%IEXT=QFPTYPE%IGPX(TFP_EXT(1)%ICOD)

! GMV and GMVS:
IUT2  =QFPTYPE%IGPX(TFP_U%ICOD)
IVT2  =QFPTYPE%IGPX(TFP_V%ICOD)
ITT2  =QFPTYPE%IGPX(TFP_T%ICOD)
IPDE2 =QFPTYPE%IGPX(TFP_PD%ICOD)
IWVE2 =QFPTYPE%IGPX(TFP_VW%ICOD)
ILNPT2=QFPTYPE%IGPX(TFP_LNSP%ICOD)

! Other quantities:
IATS0=MAFPTR(GFP_ST%ICOD)
IATSI=MAFPTR(GFP_RDST%ICOD)
IATXI=MAFPTR(GFP_INCTX%ICOD)
IATNI=MAFPTR(GFP_INCTN%ICOD)
IASD0=MAFPTR(GFP_SD%ICOD)
IASW0=MAFPTR(GFP_SSW%ICOD)
IASF0=MAFPTR(GFP_FSSW%ICOD)
IAHV0=MAFPTR(GFP_HV%ICOD)
IASR0=MAFPTR(GFP_IDZ0%ICOD)
IAT2M=MAFPTR(GFP_X2T%ICOD)
IAQ2M=MAFPTR(GFP_X2RH%ICOD)
IATR0=MAFPTR(GFP_ITZ0%ICOD)
IAHXI=MAFPTR(GFP_INCHX%ICOD)
IAHNI=MAFPTR(GFP_INCHN%ICOD)
IASST=MAFPTR(GFP_SST%ICOD)
IALAN=MAFPTR(GFP_LAN%ICOD)

ICFIS=MOFPTR(GFP_GFIS%ICOD)
ICLSM=MOFPTR(GFP_LSM%ICOD)
ICVEG=MOFPTR(GFP_VEG%ICOD)
ICIVG=MOFPTR(GFP_IVEG%ICOD)
ICARG=MOFPTR(GFP_ARG%ICOD)
ICD2 =MOFPTR(GFP_D2%ICOD)
ICSAB=MOFPTR(GFP_SAB%ICOD)

IFIST2=QFPTYPE%IGPX(TFP_FIS%ICOD)
IWWST2=QFPTYPE%IGPX(TFP_WWS%ICOD)

!*       2. LOOP ON SUBROWS OF EACH PP. PACKET
!           ----------------------------------

!$OMP PARALLEL PRIVATE(JBLOC,IST,IEND,ZGT2,ZCLI,ZAUX,JI,ZPST2,JLEV,ZWHT2,ZTS,ZDFP)
!$OMP DO SCHEDULE(DYNAMIC,1)
DO JBLOC=1,NFPBLOCS

  IST =NFPSTART(JBLOC)
  IEND=NFPEND(JBLOC)

  !      2.1 READ INPUT DATA

  !      2.1.1 Horizontally interpolated model fields

  CALL SC2RDGFP(NFPROMA,NAFPOS,AFPBUF,NSTAAFPB(JBLOC),IST,IEND,ZGT2(1,1))

  !      2.1.2 Climatology & geometry

  IF (NRFPOS > 0) THEN
    CALL SC2RDGFP(NFPROMA,NRFPOS,RFPBUF,NSTARFPB(JBLOC),IST,IEND,ZCLI(1,1))
  ENDIF

  !      2.1.3 Auxilary physical fields

  IF (NFPVT0 > 0) THEN
    CALL SC2RDGFP(NFPROMA,NFPVT0,GFPBUF,NSTAGFPB(JBLOC),IST,IEND,&
     & ZAUX(1,1))  
  ENDIF

  !      2.2 COMPUTE OUTPUT FIELDS

  IF (ILNPT2 > 0) THEN
    DO JI=IST,IEND
      ZPST2(JI)=EXP(ZGT2(JI,ILNPT2))
    ENDDO
  ENDIF
  IF (IWVE2 > 0) THEN
    DO JLEV=0,NFLEVG-1
      DO JI=IST,IEND
        ZWHT2(JI,JLEV)=ZGT2(JI,IWVE2+JLEV)
      ENDDO
    ENDDO
  ENDIF
  IF (IWWST2 > 0) THEN
    DO JI=IST,IEND
      ZWHT2(JI,NFLEVG)=ZGT2(JI,IWWST2)
    ENDDO
  ENDIF
  IF (NFPMASK <= 1) THEN
    DO JI=IST,IEND
      ZTS(JI)=ZAUX(JI,IATS0)
    ENDDO
  ELSE
    !   ZAUX(.,IATSI) is already a combination of interpolated Ts and SST
    DO JI=IST,IEND
      ZTS(JI)=ZAUX(JI,IALAN)*ZAUX(JI,IATS0) &
       & +(1._JPRB-ZAUX(JI,IALAN))*ZAUX(JI,IASST)
    ENDDO
  ENDIF  
  ZDFP(:,:) = 0.0_JPRB
  CALL ENDPOS(NFPROMA,IST,IEND,NFPDYNB,NAFPOS,NXFPLEV,CDCONF,XFPLEV,YLIN_GFL, &
   & ZGT2,ZGT2(1,IUT2),ZGT2(1,IVT2),ZGT2(1,ITT2),ZGT2(1,IPDE2),ZWHT2,&
   & ZGT2(1,IFIST2),ZPST2,ZTS, &
   & ZAUX(1,IATSI),ZAUX(1,IASD0),ZAUX(1,IATXI),ZAUX(1,IATNI), &
   & ZAUX(1,IASW0),ZAUX(1,IASF0),ZAUX(1,IAHV0),ZAUX(1,IASR0),ZAUX(1,IAT2M), &
   & ZAUX(1,IAQ2M),ZAUX(1,IATR0),ZAUX(1,IAHXI),ZAUX(1,IAHNI), &
   & ZCLI(1,ICFIS),ZCLI(1,ICLSM),ZCLI(1,ICVEG),ZCLI(1,ICIVG),ZCLI(1,ICARG), &
   & ZCLI(1,ICD2) ,ZCLI(1,ICSAB),ZCLI(1,MFPGMO), &
   & ZDFP)  

  !      2.3 WRITE OUT OUTPUT FIELDS IN ARRAY/WORKFILE

  CALL SC2WRGFP(NFPROMA,NFPDYNB,HFPBUF,NSTAHFPB(JBLOC),IST,IEND,ZDFP)

ENDDO
!$OMP END DO
!$OMP END PARALLEL

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ENDVPOS',1,ZHOOK_HANDLE)
END SUBROUTINE ENDVPOS
