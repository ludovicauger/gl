SUBROUTINE ENDVPOS(CDCONF,KPCT)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMFPDIM , ONLY : NFPDYNB  ,NAFPOS
USE YOMFPSC2 , ONLY : NFPBSR   ,NFPROMAL
USE YOMFPSC2B, ONLY : NFPINT   ,NFPSTAP
USE PTRFPB2  , ONLY : NFPVT0   ,MATS0    ,MATSI    ,MATXI    ,MATNI    ,&
           &MASD0    ,MASW0    ,MASF0    ,MAHV0    ,MASR0    ,MAT2M    ,&
           &MAQ2M    ,MATR0    ,MAHXI    ,MAHNI
USE YOMRFPDS , ONLY : NRFPOS   ,MFPFISO  ,MFPLSMO  ,MFPGZ0O  ,&
            &MFPVEGO ,MFPIVEGO ,MFPARGO  ,MFPD2O   ,MFPSABO  ,MFPGMO
USE YOMAFPB  , ONLY : AFPBUF   ,NSTAAFPB
USE YOMDFPB  , ONLY : GDFPBUF  ,NSTADFPB
USE YOMRFPB  , ONLY : RFPBUF   ,NSTARFPB
USE YOMFPEZO , ONLY : NSTAFPAUX,GFPAUXBUF
USE YOMVPOS  , ONLY : NXFPLEV  ,XFPLEV   ,QFPTYPE
USE YOMAFN   , ONLY : TFP_SP   ,TFP_VW   ,TFP_WWS  ,TFP_LNSP ,TFP_FIS  ,&
           &TFP_U    ,TFP_V    ,TFP_T    ,TFP_Q    ,TFP_W    ,TFP_S    ,&
           &TFP_CLF  ,TFP_O3MX ,TFP_SCVA ,TFP_PD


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
!     KPCT      : packet number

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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M,   INTENT(IN) :: KPCT
CHARACTER*1, INTENT(IN) :: CDCONF

!     ==== CONTROL VARIABLES ===

!     IFPCT   : pointer of the subrow
!     IDFP    : pointer of GDFP (output data)

REAL_B :: ZDFP(NFPROMAL,NFPDYNB) ! post-processed fields
REAL_B :: ZGT2(NFPROMAL,0:NAFPOS)  ! pre-processed fields k
REAL_B :: ZCLI(NFPROMAL,0:NRFPOS)  ! climatology fields
REAL_B :: ZAUX(NFPROMAL,0:NFPVT0)  ! auxilary physical fields

! NB : (.,0) = adress of non-requested fields

!     ==== WORKING ARRAYS ===

REAL_B :: ZPST2(NFPROMAL)                ! pre-processed surface pressure
REAL_B :: ZWHT2(NFPROMAL,0:NFLEVG)       ! pre-processed half levels true vertical velocity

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

INTEGER_M :: IST, IEND, IFPCT, JBSR, JLEV

INTERFACE
#include "sc2rdgfp.h"
#include "sc2wrgfp.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       0. INITIALIZE LOCAL POINTERS FOR INPUT FIELDS
!           ------------------------------------------

ILNPT2=QFPTYPE%IGPX(TFP_LNSP%ICOD)
IFIST2=QFPTYPE%IGPX(TFP_FIS%ICOD)
IWWST2=QFPTYPE%IGPX(TFP_WWS%ICOD)
IUT2=QFPTYPE%IGPX(TFP_U%ICOD)
IVT2=QFPTYPE%IGPX(TFP_V%ICOD)
ITT2=QFPTYPE%IGPX(TFP_T%ICOD)
IQT2=QFPTYPE%IGPX(TFP_Q%ICOD)
IWT2=QFPTYPE%IGPX(TFP_W%ICOD)
IST2=QFPTYPE%IGPX(TFP_S%ICOD)
IAT2=QFPTYPE%IGPX(TFP_CLF%ICOD)
IO3T2=QFPTYPE%IGPX(TFP_O3MX%ICOD)
ISVT2=QFPTYPE%IGPX(TFP_SCVA(1)%ICOD)
IPDE2=QFPTYPE%IGPX(TFP_PD%ICOD)
IWVE2=QFPTYPE%IGPX(TFP_VW%ICOD)


!*       1. LOOP ON SUBROWS OF EACH PP. PACKET
!           ----------------------------------

DO JBSR=1,NFPBSR(KPCT)

  IFPCT=NFPSTAP(KPCT)+JBSR
  IST =NFPINT(IFPCT,1)
  IEND=NFPINT(IFPCT,2)

!        1.1 READ INPUT DATA

!        1.1.1 Horizontally interpolated model fields

  CALL SC2RDGFP(NFPROMAL,NAFPOS,AFPBUF,NSTAAFPB(IFPCT),IST,IEND,ZGT2(1,1))

!        1.1.2 Climatology & geometry

  IF (NRFPOS > 0) THEN
    CALL SC2RDGFP(NFPROMAL,NRFPOS,RFPBUF,NSTARFPB(IFPCT),IST,IEND,ZCLI(1,1))
  ENDIF

!        1.1.3 Auxilary physical fields

  IF (NFPVT0 > 0) THEN
    CALL SC2RDGFP(NFPROMAL,NFPVT0,GFPAUXBUF,NSTAFPAUX(IFPCT),IST,IEND,&
     &ZAUX(1,1))
  ENDIF


!        1.3 COMPUTE OUTPUT FIELDS

  IF (ILNPT2 > 0) THEN
    ZPST2(IST:IEND)=EXP(ZGT2(IST:IEND,ILNPT2))
  ELSE
    CALL ABOR1('ENDVPOS : INTERPOLATED SURFACE PRESSURE MISSING !')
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
  CALL ENDPOS(NFPROMAL,IST,IEND,NFPDYNB,CDCONF,NXFPLEV,XFPLEV,&
   &ZGT2(1,IUT2) ,ZGT2(1,IVT2)  ,ZGT2(1,ITT2) ,ZGT2(1,IQT2) ,ZGT2(1,IWT2) ,&
   &ZGT2(1,IST2) ,ZGT2(1,ISVT2) ,ZGT2(1,IAT2) ,ZGT2(1,IO3T2),ZGT2(1,IPDE2),&
   &ZWHT2        ,ZGT2(1,IFIST2),ZPST2,&
   &ZAUX(1,MATS0),ZAUX(1,MATSI),ZAUX(1,MASD0),ZAUX(1,MATXI),ZAUX(1,MATNI),&
   &ZAUX(1,MASW0),ZAUX(1,MASF0),ZAUX(1,MAHV0),ZAUX(1,MASR0),ZAUX(1,MAT2M),&
   &ZAUX(1,MAQ2M),ZAUX(1,MATR0),ZAUX(1,MAHXI),ZAUX(1,MAHNI),&
   &ZCLI(1,MFPFISO),ZCLI(1,MFPLSMO),ZCLI(1,MFPVEGO),ZCLI(1,MFPIVEGO),&
   &ZCLI(1,MFPARGO),ZCLI(1,MFPD2O) ,ZCLI(1,MFPSABO),ZCLI(1,MFPGMO),&
   &ZDFP)

!        1.4 WRITE OUT OUTPUT FIELDS IN ARRAY/WORKFILE

  CALL SC2WRGFP(NFPROMAL,NFPDYNB,GDFPBUF,NSTADFPB(IFPCT),IST,IEND,ZDFP)


ENDDO

RETURN
END SUBROUTINE ENDVPOS
