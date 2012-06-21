SUBROUTINE ENDVPOS(CDCONF,KPCT)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NFPXLEV  ,NFPDYNB
USE YOMFPSC2 , ONLY : NFPBSR   ,NFPROMAL
USE YOMFPSC2B, ONLY : NFPINT   ,NFPSTAP
USE YOMFPIOS , ONLY : NPCKFFPD ,NEXPBFPD ,NPCKFFPA ,NEXPBFPA ,NPCKFFPR ,&
           &NEXPBFPR
USE YOMAFPDS , ONLY : NAFPOS   ,MFPFIS2  ,MFPUT2   ,MFPVT2   ,MFPTT2   ,&
           &MFPQT2   ,MFPWT2   ,MFPST2   ,MFPSVT2  ,MFPSPT2  ,MFPAPT2  ,&
           &MFPO3T2  ,MFPPDE2  ,MFPWVE2  ,MFPLPT2  ,MFPWWS2
USE PTRFPB2  , ONLY : NFPVT0   ,MATS0    ,MATSI    ,MATXI    ,MATNI    ,&
           &MASD0    ,MASW0    ,MASF0    ,MAHV0    ,MASR0    ,MAT2M    ,&
           &MAQ2M    ,MATR0    ,MAHXI    ,MAHNI
USE YOMRFPDS , ONLY : NRFPOS   ,MFPFISO  ,MFPLSMO  ,MFPGZ0O  ,&
            &MFPVEGO ,MFPIVEGO ,MFPARGO  ,MFPD2O   ,MFPSABO  ,MFPGMO
USE YOMAFPB  , ONLY : NLENAFPBL,AFPBUF   ,NSTAAFPB
USE YOMDFPB  , ONLY : NLENDFPBL,GDFPBUF  ,NSTADFPB
USE YOMRFPB  , ONLY : NLENRFPBL,RFPBUF   ,NSTARFPB
USE YOMFPEZO , ONLY : NSTAFPAUX,NLENAUXFPBL,GFPAUXBUF
USE YOMFPIOE , ONLY : NPCKFFP2 ,NEXPBFP2
USE YOMVPOS  , ONLY : NXFPLEV ,XFPLEV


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

!     LOCAL INTEGER SCALARS
INTEGER_M :: IST, IEND, IFPCT, JBSR, JLEV

INTERFACE
#include "sc2rdgfp.h"
#include "sc2wrgfp.h"
END INTERFACE

!     ------------------------------------------------------------------


!*       1. LOOP ON SUBROWS OF EACH PP. PACKET
!           ----------------------------------

DO JBSR=1,NFPBSR(KPCT)

  IFPCT=NFPSTAP(KPCT)+JBSR
  IST =NFPINT(IFPCT,1)
  IEND=NFPINT(IFPCT,2)

!        1.1 READ INPUT DATA

!        1.1.1 Horizontally interpolated model fields

  CALL SC2RDGFP(NFPROMAL,IFPCT,NAFPOS,1,AFPBUF,NLENAFPBL,&
   &NSTAAFPB(IFPCT),1,IST,IEND,NPCKFFPA,NEXPBFPA,ZGT2(1,1))

!        1.1.2 Climatology & geometry

  IF (NRFPOS > 0) THEN
    CALL SC2RDGFP(NFPROMAL,IFPCT,NRFPOS,1,RFPBUF,NLENRFPBL,&
     &NSTARFPB(IFPCT),1,IST,IEND,NPCKFFPR,NEXPBFPR,ZCLI(1,1))
  ENDIF

!        1.1.3 Auxilary physical fields

  IF (NFPVT0 > 0) THEN
    CALL SC2RDGFP(NFPROMAL,IFPCT,NFPVT0,1,GFPAUXBUF,NLENAUXFPBL,&
     &NSTAFPAUX(IFPCT),1,IST,IEND,NPCKFFP2,NEXPBFP2,ZAUX(1,1))
  ENDIF


!        1.3 COMPUTE OUTPUT FIELDS

  IF (MFPSPT2 > 0 .AND. MFPLPT2 <= 0) THEN
    ZPST2(IST:IEND)=ZGT2(IST:IEND,MFPSPT2)
  ELSEIF (MFPLPT2 > 0 .AND. MFPSPT2 <= 0) THEN
    ZPST2(IST:IEND)=EXP(ZGT2(IST:IEND,MFPLPT2))
  ELSE
    CALL ABOR1('ENDVPOS : INTERPOLATED SURFACE PRESSURE MISSING !')
  ENDIF
  IF (MFPWVE2 > 0) THEN
    DO JLEV=0,NFLEVG-1
      ZWHT2(IST:IEND,JLEV)=ZGT2(IST:IEND,MFPWVE2+JLEV)
    ENDDO
  ENDIF
  IF (MFPWWS2 > 0) THEN
    ZWHT2(IST:IEND,NFLEVG)=ZGT2(IST:IEND,MFPWWS2)
  ENDIF
  ZDFP(:,:) = _ZERO_
  CALL ENDPOS(NFPROMAL,IST,IEND,NFPDYNB,CDCONF,NXFPLEV,XFPLEV,&
   &ZGT2(1,MFPUT2) ,ZGT2(1,MFPVT2) ,ZGT2(1,MFPTT2) ,ZGT2(1,MFPQT2) ,&
   &ZGT2(1,MFPWT2) ,ZGT2(1,MFPST2) ,ZGT2(1,MFPSVT2),ZGT2(1,MFPAPT2),&
   &ZGT2(1,MFPO3T2),ZGT2(1,MFPPDE2),ZWHT2          ,ZGT2(1,MFPFIS2),&
   &ZPST2,&
   &ZAUX(1,MATS0),ZAUX(1,MATSI),ZAUX(1,MASD0),ZAUX(1,MATXI),ZAUX(1,MATNI),&
   &ZAUX(1,MASW0),ZAUX(1,MASF0),ZAUX(1,MAHV0),ZAUX(1,MASR0),ZAUX(1,MAT2M),&
   &ZAUX(1,MAQ2M),ZAUX(1,MATR0),ZAUX(1,MAHXI),ZAUX(1,MAHNI),&
   &ZCLI(1,MFPFISO),ZCLI(1,MFPLSMO),ZCLI(1,MFPVEGO),ZCLI(1,MFPIVEGO),&
   &ZCLI(1,MFPARGO),ZCLI(1,MFPD2O) ,ZCLI(1,MFPSABO),ZCLI(1,MFPGMO),&
   &ZDFP)

!        1.4 WRITE OUT OUTPUT FIELDS IN ARRAY/WORKFILE

  CALL SC2WRGFP(NFPROMAL,IFPCT,NFPDYNB,1,GDFPBUF,NLENDFPBL,&
   &NSTADFPB(IFPCT),1,IST,IEND,NPCKFFPD,NEXPBFPD,ZDFP)


ENDDO

RETURN
END SUBROUTINE ENDVPOS
