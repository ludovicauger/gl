SUBROUTINE ESPOS(KM)


#include "tsmbkind.h"

USE YOMAFN   , ONLY : TFP_Z    ,TFP_T    ,TFP_HU   ,TFP_MSL
USE YOMDIM   , ONLY : NMSMAX   ,NSMAX
USE YOMFPSP  , ONLY : SPAFP    ,SPBFP    ,SPDFP
USE YOMFPC   , ONLY : NFPDOM
USE YOMFP4   , ONLY : NSPAFP   ,NSPDFP   ,NGT0FPB  ,NGT03FP
USE PTRFP4   , ONLY : NFLDAFP
USE YOMFPF   , ONLY : RFPBEL   ,RFPBEG   ,RFPBET   ,RFPBEP   ,&
            &RFPBEH   ,RFPBED   ,LFPBEL   ,LFPBEG   ,LFPBET   ,&
            &LFPBEP   ,LFPBEH   ,LFPBED
USE YEMLAP   , ONLY : NCPL4M   ,NESM0

#ifdef DOC

!**** *ESPOS*  - SPECTRAL POST-PROCESSING - FULL POS

!     PURPOSE.
!     --------
!        To modify the post-processed fields in the spectral space :
!        -Overtruncation of each field if required
!        -Horizontal filter for each derivative

!**   INTERFACE.
!     ----------
!       *CALL* *ESPOS*

!        EXPLICIT ARGUMENTS  :   KM (input)
!        --------------------

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ARPEGE/ALADIN documentation

!     AUTHOR.
!     -------
!        g radnoti

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-02-13
!        Checked  : 95-06-11  F90-LD
!        Modified : 96-02-16 Andras Horanyi, reordering of spectral arrays
!      R. El Khatib 99-12-06 Protections for 2D model
!      R. El Khatib : 00-08-18 derived type
!      R. El Khatib : 01-05-04 Enable post-processing of filtered spectra
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KM



!     LOCAL INTEGER SCALARS
INTEGER_M :: IADR, IEWRT, IN, JDOM, JF, JFLD, JM, JMPLUS

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLBEL

!     LOCAL REAL SCALARS
REAL_B :: ZARG, ZB, ZARGM


!     ------------------------------------------------------------------

!*       1.    PREPARATIONS
!              ------------


IEWRT=NCPL4M(KM)
IF (NMSMAX.NE.0) THEN
  ZARGM=REAL(KM,JPRB)**2/REAL(NMSMAX,JPRB)**2
ELSE
  ZARGM=_ZERO_
ENDIF


!*       3.    BELL-SHAPED FILTER
!              ------------------


DO JFLD=1,NSPAFP
  IF (JFLD <= NSPAFP-(NGT0FPB-NGT03FP)) THEN
    IF(NFLDAFP(JFLD) == TFP_Z%ICOD) THEN
      LLBEL=LFPBEG
      IF (LFPBEG) ZB=-_HALF_*RFPBEG
    ELSEIF (NFLDAFP(JFLD) == TFP_T%ICOD) THEN
      LLBEL=LFPBET
      IF (LFPBET) ZB=-_HALF_*RFPBET
    ELSEIF (NFLDAFP(JFLD) == TFP_HU%ICOD) THEN
      LLBEL=LFPBEH
      IF (LFPBEH) ZB=-_HALF_*RFPBEH
    ELSE
      LLBEL=LFPBEL
      IF (LFPBEL) ZB=-_HALF_*RFPBEL
    ENDIF
  ELSE
    IF (NFLDAFP(JFLD) == TFP_MSL%ICOD) THEN
      LLBEL=LFPBEP
      IF (LFPBEP) ZB=-_HALF_*RFPBEP
    ELSE
      LLBEL=LFPBEL
      IF (LFPBEL) ZB=-_HALF_*RFPBEL
    ENDIF
  ENDIF
  IF (LLBEL) THEN
    DO JMPLUS=0,NCPL4M(KM)-1
      IADR=NESM0(KM)+JMPLUS
      IN=JMPLUS/4
      ZARG=ZARGM + REAL(IN,JPRB)**2/REAL(NSMAX,JPRB)**2
      SPAFP(JFLD,IADR)=SPAFP(JFLD,IADR)*EXP(ZB*ZARG)
    ENDDO
  ENDIF
ENDDO

IF (LFPBED) THEN
  ZB=-_HALF_*RFPBED
  DO JFLD=1,NSPDFP
    DO JMPLUS=0,NCPL4M(KM)-1
      IADR=NESM0(KM)+JMPLUS
      IN=JMPLUS/4
      ZARG=ZARGM + REAL(IN,JPRB)**2/REAL(NSMAX,JPRB)**2
      SPDFP(JFLD,IADR)=SPDFP(JFLD,IADR)*EXP(ZB*ZARG)
    ENDDO
  ENDDO
ENDIF
IF (NSPDFP > 0) THEN
  DO JDOM=1,NFPDOM
    DO JF=1,NSPDFP
      DO JM=1,IEWRT
        IADR=NESM0(KM)+JM-1
        SPBFP((JF-1)*NFPDOM+JDOM,IADR)=SPDFP(JF,IADR)
      ENDDO
    ENDDO
  ENDDO
ENDIF


RETURN
END SUBROUTINE ESPOS
