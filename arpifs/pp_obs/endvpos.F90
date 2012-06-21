SUBROUTINE ENDVPOS(CDCONF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMFPDIM , ONLY : NFPDYNB  ,NAFPOS
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA  ,NFPSTART ,NFPEND
USE PTRFPB2  , ONLY : NFPVT0   ,MAFPTR
USE YOMRFPDS , ONLY : NRFPOS   ,MFPGMO   ,MOFPTR
USE YOMAFPB  , ONLY : AFPBUF   ,NSTAAFPB
USE YOMDFPB  , ONLY : HFPBUF   ,NSTAHFPB
USE YOMRFPB  , ONLY : RFPBUF   ,NSTARFPB
USE YOMPFPB  , ONLY : GFPBUF   ,NSTAGFPB
USE YOMVPOS  , ONLY : NXFPLEV  ,XFPLEV   ,QFPTYPE
USE YOMAFN   , ONLY : TFP_SP   ,TFP_VW   ,TFP_WWS  ,TFP_LNSP ,TFP_FIS  , &
          & TFP_U    ,TFP_V    ,TFP_T    ,TFP_Q    ,TFP_W    ,TFP_S    , &
          & TFP_CLF  ,TFP_O3MX ,TFP_GFL  ,TFP_PD   ,GFP_ST   ,GFP_RDST , &
          & GFP_INCTX,GFP_INCTN,GFP_SD   ,GFP_SSW  ,GFP_FSSW ,GFP_HV   , &
          & GFP_IDZ0 ,GFP_X2T  ,GFP_X2RH ,GFP_ITZ0 ,GFP_INCHX,GFP_INCHN, &
          & GFP_GFIS ,GFP_LSM  ,GFP_VEG  ,GFP_IVEG ,GFP_ARG  ,GFP_D2   , &
          & GFP_SAB

#ifdef DOC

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
!        N.B. : pre-processed fields are the horizontally interpolated model fields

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
!        R. El Khatib : 00-07-31 Now reads horizontally interpolated model fields
!        R. El Khatib : 01-05-04 HUn, HUx
!        R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    R. El Khatib : 03-08-13 gfl
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


CHARACTER*1, INTENT(IN) :: CDCONF

!     ==== CONTROL VARIABLES ===

!     IDFP    : pointer of GDFP (output data)

REAL_B :: ZDFP(NFPROMA,NFPDYNB)  ! post-processed fields
REAL_B :: ZGT2(NFPROMA,0:NAFPOS) ! pre-processed fields
REAL_B :: ZCLI(NFPROMA,0:NRFPOS) ! climatology fields
REAL_B :: ZAUX(NFPROMA,0:NFPVT0) ! auxilary physical fields

! NB : (.,0) = adress of non-requested fields

!     ==== WORKING ARRAYS ===

REAL_B :: ZPST2(NFPROMA)                ! pre-processed surface pressure
REAL_B :: ZWHT2(NFPROMA,0:NFLEVG)       ! pre-processed half levels true vertical velocity

!     LOCAL &INTEGER SCALARS

INTEGER_M :: IUT2   ! U
INTEGER_M :: IVT2   ! V
INTEGER_M :: ITT2   ! T
INTEGER_M :: IQT2   ! Q
INTEGER_M :: IWT2   ! Liquid water
INTEGER_M :: IST2   ! Ice
INTEGER_M :: IAT2   ! Cloud fraction
INTEGER_M :: IO3T2  ! Ozone mixing ratio
INTEGER_M :: IWVE2  ! True vertical velocity ON UPPER HALF LEVELS
INTEGER_M :: IPDE2  ! NH Pressure departure
INTEGER_M :: ISVT2  ! Passive scalars => pointer on the first one
INTEGER_M :: ILNPT2 ! Ln(Ps)
INTEGER_M :: IFIST2 ! Surface geopotential (interpolated)
INTEGER_M :: IWWST2 ! True vertical velocity ON SURFACE

INTEGER_M :: IST, IEND, JBLOC, JLEV

INTEGER_M :: IATS0, IATSI, IATXI, IATNI, IASD0, IASW0, IASF0, IAHV0, IASR0, &
           & IAT2M, IAQ2M, IATR0, IAHXI, IAHNI
INTEGER_M :: ICFIS ,ICLSM ,ICVEG ,ICIVG ,ICARG ,ICD2 ,ICSAB

INTERFACE
#include "sc2rdgfp.h"
#include "sc2wrgfp.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       0. INITIALIZE LOCAL POINTERS FOR INPUT FIELDS
!           ------------------------------------------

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

ICFIS=MOFPTR(GFP_GFIS%ICOD)
ICLSM=MOFPTR(GFP_LSM%ICOD)
ICVEG=MOFPTR(GFP_VEG%ICOD)
ICIVG=MOFPTR(GFP_IVEG%ICOD)
ICARG=MOFPTR(GFP_ARG%ICOD)
ICD2 =MOFPTR(GFP_D2%ICOD)
ICSAB=MOFPTR(GFP_SAB%ICOD)

ILNPT2=QFPTYPE%IGPX(TFP_LNSP%ICOD)
IFIST2=QFPTYPE%IGPX(TFP_FIS%ICOD)
IWWST2=QFPTYPE%IGPX(TFP_WWS%ICOD)
IUT2  =QFPTYPE%IGPX(TFP_U%ICOD)
IVT2  =QFPTYPE%IGPX(TFP_V%ICOD)
ITT2  =QFPTYPE%IGPX(TFP_T%ICOD)
IQT2  =QFPTYPE%IGPX(TFP_Q%ICOD)
IWT2  =QFPTYPE%IGPX(TFP_W%ICOD)
IST2  =QFPTYPE%IGPX(TFP_S%ICOD)
IAT2  =QFPTYPE%IGPX(TFP_CLF%ICOD)
IO3T2 =QFPTYPE%IGPX(TFP_O3MX%ICOD)
ISVT2 =QFPTYPE%IGPX(TFP_GFL(1)%ICOD)
IPDE2 =QFPTYPE%IGPX(TFP_PD%ICOD)
IWVE2 =QFPTYPE%IGPX(TFP_VW%ICOD)


!*       1. LOOP ON SUBROWS OF EACH PP. PACKET
!           ----------------------------------

DO JBLOC=1,NFPBLOCS

  IST =NFPSTART(JBLOC)
  IEND=NFPEND(JBLOC)

!        1.1 READ INPUT DATA

!        1.1.1 Horizontally interpolated model fields

  CALL SC2RDGFP(NFPROMA,NAFPOS,AFPBUF,NSTAAFPB(JBLOC),IST,IEND,ZGT2(1,1))

!        1.1.2 Climatology & geometry

  IF (NRFPOS > 0) THEN
    CALL SC2RDGFP(NFPROMA,NRFPOS,RFPBUF,NSTARFPB(JBLOC),IST,IEND,ZCLI(1,1))
  ENDIF

!        1.1.3 Auxilary physical fields

  IF (NFPVT0 > 0) THEN
    CALL SC2RDGFP(NFPROMA,NFPVT0,GFPBUF,NSTAGFPB(JBLOC),IST,IEND,&
     &ZAUX(1,1))
  ENDIF


!        1.3 COMPUTE OUTPUT FIELDS

  IF (ILNPT2 > 0) THEN
    ZPST2(IST:IEND)=EXP(ZGT2(IST:IEND,ILNPT2))
  ENDIF
  IF (IWVE2 > 0) THEN
    DO JLEV=0,NFLEVG-1
      ZWHT2(IST:IEND,JLEV)=ZGT2(IST:IEND,IWVE2+JLEV)
    ENDDO
  ENDIF
  IF (IWWST2 > 0) THEN
    ZWHT2(IST:IEND,NFLEVG)=ZGT2(IST:IEND,IWWST2)
  ENDIF
  ZDFP(:,:) = _ZERO_
  CALL ENDPOS(NFPROMA,IST,IEND,NFPDYNB,CDCONF,NXFPLEV,XFPLEV, &
   & ZGT2(1,IUT2) ,ZGT2(1,IVT2)  ,ZGT2(1,ITT2) ,ZGT2(1,IQT2) ,ZGT2(1,IWT2) , &
   & ZGT2(1,IST2) ,ZGT2(1,ISVT2) ,ZGT2(1,IAT2) ,ZGT2(1,IO3T2),ZGT2(1,IPDE2), &
   & ZWHT2        ,ZGT2(1,IFIST2),ZPST2, &
   & ZAUX(1,IATS0),ZAUX(1,IATSI),ZAUX(1,IASD0),ZAUX(1,IATXI),ZAUX(1,IATNI), &
   & ZAUX(1,IASW0),ZAUX(1,IASF0),ZAUX(1,IAHV0),ZAUX(1,IASR0),ZAUX(1,IAT2M), &
   & ZAUX(1,IAQ2M),ZAUX(1,IATR0),ZAUX(1,IAHXI),ZAUX(1,IAHNI), &
   & ZCLI(1,ICFIS),ZCLI(1,ICLSM),ZCLI(1,ICVEG),ZCLI(1,ICIVG),ZCLI(1,ICARG), &
   & ZCLI(1,ICD2) ,ZCLI(1,ICSAB),ZCLI(1,MFPGMO), &
   & ZDFP)

!        1.4 WRITE OUT OUTPUT FIELDS IN ARRAY/WORKFILE

  CALL SC2WRGFP(NFPROMA,NFPDYNB,HFPBUF,NSTAHFPB(JBLOC),IST,IEND,ZDFP)


ENDDO

RETURN
END SUBROUTINE ENDVPOS
