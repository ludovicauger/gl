SUBROUTINE INI3WRFP(CDFPFN,CDLEC,KUNIT,KBARP,KFPCT0,LDOPEN)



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
!            KFPCT0 : Kind of call to CNT0 => kind of file to set up
!                     0 or 1  => Output post-processing file
!                     -1      => Intermediate post-processing file "PX"
!                     -9  => output climatology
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

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-12-31  from wrhfpsm/dm
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!    R. El Khatib : 04-08-10 Use an explicit granularity factor
!    P. Marguinaud: 27-05-10 One output file per NSTROUT proc (NDISTIO(1)==1)
!    P. Marguinaud: 26-04-12 Handle minutes in file name
!    R. El Khatib : 10-Aug-2012 Replace cfpfmt
!    P. Marguinaud: 11-Sep-2012 Fix uninitalized variable
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMLUN   , ONLY : NPPPSH   ,NULFP01  ,NULFP02  ,&
 & NULFP03 ,NULFP04  ,NULFP05  ,NULFP06  ,NULFP07  ,&
 & NULFP08 ,NULFP09  ,NULFP10  ,NULFP11  ,NULFP12  ,&
 & NULFP13 ,NULFP14  ,NULFP15  
USE PARFPOS  , ONLY : JPOSDOM
USE YOMFPC   , ONLY : NFPDOM   ,CFPDOM
USE YOMCT0   , ONLY : NFPOS    ,LFPART2
USE YOMDYN   , ONLY : TSTEP
USE YOMCT3   , ONLY : NSTEP
USE YOMOPH   , ONLY : CFNPL    ,LINC     ,NTIMEFMT
USE YOMFPOP  , ONLY : CFPFN    ,CFPCA
USE YOM4FPOS , ONLY : NFPOSPHY
USE YOMFP4L  , ONLY : NDYNFPL  ,NFPSPBG
USE YOMFPF   , ONLY : NFPGLFI
USE YOMMP0   , ONLY : MYPROC, NDISTIO

IMPLICIT NONE

CHARACTER(LEN=*)  ,INTENT(OUT)   :: CDFPFN(NFPDOM) 
CHARACTER(LEN=*)  ,INTENT(OUT)   :: CDLEC(NFPDOM) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KUNIT(NFPDOM) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KBARP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPCT0 
LOGICAL, INTENT(IN), OPTIONAL    :: LDOPEN
CHARACTER :: CLINC*4
CHARACTER :: CLINC_MM*3

!     CLINC  : output filename increment

INTEGER(KIND=JPIM) :: IULFP(JPOSDOM)

INTEGER(KIND=JPIM) :: IINC, IINC_MM, ILEN, JD, IREP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=8) :: CLPROC
LOGICAL :: LLOPEN

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!*    0. Preparations

IF (LHOOK) CALL DR_HOOK('INI3WRFP',0,ZHOOK_HANDLE)
IF (ABS(KFPCT0) /= 2) THEN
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
ELSE
  IULFP(01)=NULFP15
  IULFP(02)=NULFP14
  IULFP(03)=NULFP13
  IULFP(04)=NULFP12
  IULFP(05)=NULFP11
  IULFP(06)=NULFP10
  IULFP(07)=NULFP09
  IF (NFPDOM > 7) THEN
!   Needs more free unit number ... but it should never happen !
    CALL ABOR1('INI3WRFP : INTERNAL ERROR ON IULFP')
  ENDIF
ENDIF
IF (LINC) THEN
  IINC=NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
  IINC_MM=NINT((REAL(NSTEP,JPRB)*TSTEP-IINC*3600._JPRB)/60._JPRB)
ELSE
  IINC=NSTEP
  IINC_MM=0
ENDIF
WRITE(CLINC,'(I4.4)') IINC
WRITE(CLINC_MM,'(".",I2.2)') IINC_MM

!*    1. Set file unit numbers & names

IF (KFPCT0 == -1) THEN
  KUNIT (1)=NPPPSH
  CDFPFN(1)=CFNPL
  CDLEC (1)=CFPCA(1)
ELSEIF (KFPCT0 == 0.OR.KFPCT0 == 1) THEN
  DO JD=1,NFPDOM
    ILEN=INDEX(CFPFN(JD),' ')-1
    CDFPFN(JD)=CFPFN(JD)(1:ILEN)//'+'//CLINC
    KUNIT (JD)=IULFP(JD)
    CDLEC (JD)=CFPCA(JD)
    IF (NTIMEFMT == 1) THEN
      CDFPFN(JD) = TRIM (CDFPFN(JD))//CLINC_MM
    ENDIF
  ENDDO
ELSEIF (KFPCT0 == -9) THEN
  DO JD=1,NFPDOM
    ILEN=INDEX(CFPDOM(JD)//' ',' ')-1
    CDFPFN(JD)='const.clim.'//CFPDOM(JD)(1:ILEN)
    KUNIT (JD)=IULFP(JD)
    CDLEC (JD)='CLIM.'//CFPDOM(JD)
  ENDDO
ELSE
  CALL ABOR1('INI3WRFP : INTERNAL ERROR ON KFPCT0')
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
    CALL LFIAFM(IREP,KUNIT(JD),NFPGLFI)
  ENDDO
ENDIF

!*    3. Miscellaneous

IF (NFPOS==2 .OR. LFPART2) THEN
  KBARP = NFPSPBG+NDYNFPL+NFPOSPHY
ELSE
  KBARP = NDYNFPL+NFPOSPHY
ENDIF

IF ((NDISTIO(1) /= 0) .AND. (ABS(KFPCT0) <= 1)) THEN
  WRITE(CLPROC, '("_",I5.5)') MYPROC
  DO JD = 1, NFPDOM
    CDFPFN(JD) = TRIM(CDFPFN(JD)) // CLPROC
  ENDDO
ENDIF


!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('INI3WRFP',1,ZHOOK_HANDLE)
END SUBROUTINE INI3WRFP


