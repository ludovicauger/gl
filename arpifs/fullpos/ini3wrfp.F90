SUBROUTINE INI3WRFP(KFPCT0,CDFPFN,CDLEC,KUNIT,KBARP,LDOPEN,KDATEF)

!**** *INI3WRFP*  - PREPARE TO OPEN A SET OF FILES ARPEGE/ALADIN FOR
!                   POST-PROCESSING PURPOSE

!     PURPOSE.
!     --------
!           To compute the variables needed before opening files for 
!           post-processing purpose

!**   INTERFACE.
!     ----------
!       *CALL* *INI3WRFP(CDFPFN,CDLEC,KUNIT,KBARP,KFPCT0)*

!        EXPLICIT ARGUMENTS
!        --------------------
!            CDFPFN : complete filename
!            CDLEC  : file framework
!            KUNIT  : logical unit number of output files
!            KBARP  : expected number of fields to be written out
!            KFPCT0 : kind of file to set up
!                     -9  => output climatology
!                     absent or other values : regular pp file
!            LDOPEN : .TRUE. if the file is not already opened

!        IMPLICIT ARGUMENTS
!        --------------------
!         See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*
!        ORIGINAL : 98-12-31  from wrhfpsm/dm

!     MODIFICATIONS.
!     --------------
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!    R. El Khatib : 04-08-10 Use an explicit granularity factor
!    P. Marguinaud: 27-05-10 One output file per NSTROUT proc (NDISTIO(1)==1)
!    P. Marguinaud: 26-04-12 Handle minutes in file name
!    R. El Khatib : 10-Aug-2012 Replace cfpfmt
!    P. Marguinaud: 11-Sep-2012 Fix uninitalized variable
!    P. Marguinaud: 10-Oct-2013 Make all arguments optional
!    K. Yessad (July 2014): Move some variables.
!    R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!    P. Marguinaud: 10-Oct-2014 Use GET_CLINC
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMLUN   , ONLY : NPPPSH   ,NULFP01  ,NULFP02  ,&
 & NULFP03 ,NULFP04  ,NULFP05  ,NULFP06  ,NULFP07  ,&
 & NULFP08 ,NULFP09  ,NULFP10  ,NULFP11  ,NULFP12  ,&
 & NULFP13 ,NULFP14  ,NULFP15  
USE PARFPOS  , ONLY : JPOSDOM
USE YOMFPC   , ONLY : NFPDOM   ,CFPDOM, L_READ_MODEL_DATE
USE YOMCT0   , ONLY : N3DINI
USE YOMRIP   , ONLY : YRRIP
USE YOMFPOP  , ONLY : CFPFN    ,CFPCA
USE YOM4FPOS , ONLY : NFPOSPHY
USE YOMFP4L  , ONLY : NDYNFPL  ,NFPSPBG
USE YOMFPF   , ONLY : NFPGLFI
USE YOMXFU   , ONLY : YRXFU, JPFUXT

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),  INTENT(IN),  OPTIONAL  :: KFPCT0 
CHARACTER(LEN=*)  ,  INTENT(OUT), OPTIONAL  :: CDFPFN(NFPDOM) 
CHARACTER(LEN=*)  ,  INTENT(OUT), OPTIONAL  :: CDLEC(NFPDOM) 
INTEGER(KIND=JPIM),  INTENT(OUT), OPTIONAL  :: KUNIT(NFPDOM) 
INTEGER(KIND=JPIM),  INTENT(OUT), OPTIONAL  :: KBARP 
LOGICAL,             INTENT(IN),  OPTIONAL  :: LDOPEN
INTEGER(KIND=JPIM),  INTENT(OUT), OPTIONAL  :: KDATEF (:)

!     ------------------------------------------------------------------


!     CLINC  : output filename increment

INTEGER(KIND=JPIM) :: IULFP(JPOSDOM)

INTEGER(KIND=JPIM) :: ILEN, JD, IREP, IDTIME, IFPCT0
CHARACTER(LEN=16)  :: CLINC
LOGICAL :: LLOPEN

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suppdate.intfb.h"
#include "get_clinc.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INI3WRFP',0,ZHOOK_HANDLE)
ASSOCIATE(TSTEP=>YRRIP%TSTEP, &
 & LXFU=>YRXFU%LXFU, N1RAZ=>YRXFU%N1RAZ, NFRRAZ=>YRXFU%NFRRAZ)
!     ------------------------------------------------------------------

!*    0. Preparations

IFPCT0=1
IF (PRESENT (KFPCT0)) IFPCT0=KFPCT0

IULFP(01)=NULFP01
IULFP(02)=NULFP02
IULFP(03)=NULFP03
IULFP(04)=NULFP04
IULFP(05)=NULFP05
IULFP(06)=NULFP06
IULFP(07)=NULFP07
IULFP(08)=NULFP08
IULFP(09)=NULFP09
IULFP(10)=NULFP10
IULFP(11)=NULFP11
IULFP(12)=NULFP12
IULFP(13)=NULFP13
IULFP(14)=NULFP14
IULFP(15)=NULFP15

CALL GET_CLINC (CLINC, KST=3)


!*    1. Set file unit numbers & names

IF (IFPCT0 /= -9) THEN
  DO JD=1,NFPDOM
    ILEN=INDEX(CFPFN(JD),' ')-1
    IF (PRESENT (KUNIT)) KUNIT (JD)=IULFP(JD)
    IF (PRESENT (CDLEC)) CDLEC (JD)=CFPCA(JD)
    IF (PRESENT (CDFPFN)) THEN
      CDFPFN(JD)=CFPFN(JD)(1:ILEN)//'+'//TRIM (CLINC)
    ENDIF
  ENDDO
ELSE
  DO JD=1,NFPDOM
    ILEN=INDEX(CFPDOM(JD)//' ',' ')-1
    IF (PRESENT (CDFPFN)) CDFPFN(JD)='const.clim.'//CFPDOM(JD)(1:ILEN)
    IF (PRESENT (KUNIT)) KUNIT (JD)=IULFP(JD)
    IF (PRESENT (CDLEC)) CDLEC (JD)='CLIM.'//CFPDOM(JD)
  ENDDO
ENDIF

!*    2. Granularity factor

IF (PRESENT(LDOPEN)) THEN
  LLOPEN=LDOPEN
ELSE
  LLOPEN=.TRUE.
ENDIF
! If the file is already opened, we assume the granularity has been set
IF (LLOPEN) THEN
  DO JD=1,NFPDOM
    IF (PRESENT (KUNIT)) CALL LFIAFM(IREP,KUNIT(JD),NFPGLFI)
  ENDDO
ENDIF

!*    3. Miscellaneous

IF (PRESENT (KBARP)) THEN
  KBARP = NFPSPBG+NDYNFPL+NFPOSPHY
ENDIF

IF (PRESENT (KDATEF)) THEN

  IF (L_READ_MODEL_DATE) THEN
    IDTIME=0
  ELSE
    IDTIME=1-N3DINI
  ENDIF
  
  IF (LXFU) THEN
    CALL SUPPDATE(IDTIME,KEVENTTS=YRXFU%NRAZTS,KDIME=JPFUXT,&
                & KFREVENT=NFRRAZ,K1EVENT=N1RAZ,KPPDATE=KDATEF)
  ELSE
    CALL SUPPDATE(KDTIME=IDTIME,KDIME=1,KPPDATE=KDATEF)
  ENDIF

ENDIF

!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('INI3WRFP',1,ZHOOK_HANDLE)
END SUBROUTINE INI3WRFP

