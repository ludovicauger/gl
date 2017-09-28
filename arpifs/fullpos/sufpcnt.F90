SUBROUTINE SUFPCNT(KFPCONF,KSFXPRE_CNT,YDFPCNT)

!**** *SUFPCNT*  - INITIALIZE FULL POST PROCESSING (control options)

!     PURPOSE.
!     --------
!        2.1   Check for PP namelists file

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPCNT

!        EXPLICIT ARGUMENTS     
!        --------------------
!           KFPCONF : configuration of the post-processing :
!                     0 : vertical interpolation only (<CFPFMT='MODEL'>)
!                     1 : gridpoint post-processing, possibly with spectral filters (<NFPOS=1>)
!                     2 : gridpoint/spectral post-processing (spectral outputs possible) (<NFPOS=2>)
!           KSFXPRE_CNT : number of surfex PREP fields to remember :-(

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 06-Jun-2017 from sufpc

!     MODIFICATIONS.
!     --------------

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT  ,NPPPSH  ,NPDIRL
USE YOMCT0   , ONLY : CNPPATH ,LECMWF  ,CFDIRLST
USE YOMMP0   , ONLY : NPROC, MYPROC
USE YOMFPCNT , ONLY : TFPCNT
USE MPL_MODULE, ONLY : MPL_ALLGATHERV

!     ------------------------------------------------------------------

IMPLICIT NONE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM), INTENT(IN) :: KFPCONF
INTEGER(KIND=JPIM), INTENT(IN) :: KSFXPRE_CNT
TYPE(TFPCNT), INTENT(OUT) :: YDFPCNT

INTEGER(KIND=JPIM) :: IEXIST,IIEXIST(NPROC)
CHARACTER(LEN=6) ::  CLDIRLST

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPCNT',0,ZHOOK_HANDLE)
ASSOCIATE(LFPCNT=>YDFPCNT%LFPCNT, LFPNAMELIST=>YDFPCNT%LFPNAMELIST, NSFXPRE_CNT=>YDFPCNT%NSFXPRE_CNT, &
 & NFPCONF=>YDFPCNT%NFPCONF, NFPFILMAX=>YDFPCNT%NFPFILMAX)

! NOTICE : the content of cldirlst could be replaced by an array in memory 

IF (CNPPATH == ' ' .AND. CFDIRLST == ' ') THEN
  CLDIRLST=' '
ELSEIF(CNPPATH == ' ' .AND. CFDIRLST /= ' ') THEN
  CLDIRLST=CFDIRLST
ELSEIF(CNPPATH /= ' ' .AND. CFDIRLST == ' ') THEN
  CLDIRLST=TRIM(CNPPATH)//'dirlst'
ELSE
  CLDIRLST=TRIM(CNPPATH)//TRIM(CFDIRLST)
ENDIF

IF (CLDIRLST == ' ') THEN
  LFPCNT=.FALSE.
ELSEIF (NPROC ==1) THEN
  INQUIRE(FILE=CLDIRLST,EXIST=LFPCNT)
ELSE
! Wait until all task gives the same answer
  DO
    IEXIST = 0
    INQUIRE(FILE=CLDIRLST,EXIST=LFPCNT)
    IF (LFPCNT) IEXIST=1
    CALL MPL_ALLGATHERV(IEXIST,IIEXIST,CDSTRING='SUFPCNT:')
    IF ( ALL(IIEXIST==1) .OR. ALL(IIEXIST==0) ) THEN
       EXIT
    ENDIF
  ENDDO
ENDIF

IF (LFPCNT) THEN
  OPEN(NPDIRL,FILE=CLDIRLST)
ELSEIF(CNPPATH /= ' ') THEN
  ! Make it from what is in the directory CNPPATH 
  IF (MYPROC==1) THEN
    CALL SYSTEM('/bin/ls '//TRIM(CNPPATH)//'/* > '//CLDIRLST)
  ENDIF
  IF (NPROC > 1) THEN
    ! Wait until all task gives the same answer
    CHECK_EXIST : DO
      IEXIST = 0
      INQUIRE(FILE=CLDIRLST,EXIST=LFPCNT)
      IF (LFPCNT) IEXIST=1
      CALL MPL_ALLGATHERV(IEXIST,IIEXIST,CDSTRING='SUFPCNT:')
      IF ( ALL(IIEXIST==1) .OR. ALL(IIEXIST==0) ) THEN
         EXIT CHECK_EXIST
      ENDIF
    ENDDO CHECK_EXIST
  ENDIF
  INQUIRE(FILE=CLDIRLST,EXIST=LFPCNT)
  IF (LFPCNT) THEN
    OPEN(NPDIRL,FILE=CLDIRLST)
  ELSE
    CALL ABOR1(' ERROR : SUFPCNT CANNOT MAKE CLDIRLST')
  ENDIF
ENDIF

IF (LFPCNT.AND.LECMWF) THEN
  INQUIRE(FILE='ppnamelist',EXIST=LFPNAMELIST)
  IF (LFPNAMELIST) THEN
    OPEN(UNIT=NPPPSH,FILE='ppnamelist')
  ENDIF
ELSE
  LFPNAMELIST=.FALSE.
ENDIF

WRITE(UNIT=NULOUT,FMT='('' LFPCNT = '',L2,'' LFPNAMELIST = '',L2)') LFPCNT, LFPNAMELIST

NFPCONF=KFPCONF

IF (KFPCONF==0) THEN
! No "stretched" filters
  NFPFILMAX=2
ELSE
  NFPFILMAX=3
ENDIF

NSFXPRE_CNT=KSFXPRE_CNT
WRITE(UNIT=NULOUT,FMT='('' NFPCONF = '', I2,'' NSFXPRE_CNT = '',I4)') NFPCONF, NSFXPRE_CNT

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUFPCNT',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPCNT
