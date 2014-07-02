SUBROUTINE RDGSACOV(PCOV,KDIM,NSMAX,KPAR,CFILE,KRET)
!
!         read a set of nonsep matrices for the requested parameter
!         from a GSA file
!                                               F. Bouttier Oct 96
!      input : cfile = GSAfilename
!               kpar = GSA parameter selector (IPAR coding)
!      output : pcov = covariance matrices
!               kret = ok if 0, not found if 1
!
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
IMPLICIT NONE
!
INTEGER(KIND=JPIM), PARAMETER :: JPLUN=67
INTEGER(KIND=JPIM) :: KDIM,NSMAX,KPAR,KRET
REAL(KIND=JPRB) :: PCOV(KDIM,KDIM,0:NSMAX)
CHARACTER(LEN=*) :: CFILE
CHARACTER(LEN=8) :: CLID
CHARACTER(LEN=70) :: CLCOM
LOGICAL :: LLVERB,LLFOUND
INTEGER(KIND=JPIM) :: ICHECK,ICOR1,ICOR2,IDATE,IDIM1,IDIM2,ILENDEF
INTEGER(KIND=JPIM) :: INBMAT,INBSET,IORIG,IPAR1,IPAR2,ISETDIST
INTEGER(KIND=JPIM) :: ITIME,ITYPMAT,IWEIGHT
INTEGER(KIND=JPIM) :: JJ,JK,JN,JSET
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!         1. Open and read GSA header
!
IF (LHOOK) CALL DR_HOOK('RDGSACOV',0,ZHOOK_HANDLE)
LLVERB=.TRUE.
OPEN(JPLUN,FILE=CFILE,FORM='UNFORMATTED',STATUS='OLD',            &
  & ACCESS='SEQUENTIAL') 
PRINT*,'   searching parameter ',kpar,' in GSA file ',cfile,'...'
READ(JPLUN) CLID
PRINT*,'   clid =  ',clid
READ(JPLUN) CLCOM
PRINT*,'   clcom =  ',clcom
READ(JPLUN) IORIG,IDATE,ITIME,INBSET
if (llverb) PRINT*,'    ID=',clid
if (llverb) PRINT*,'    comment=',clcom
if (llverb) PRINT*,'    ',iorig,idate,itime,inbset
!
!         2. Look for the right set
!
LLFOUND=.FALSE.
DO JSET=1,INBSET
  READ(JPLUN) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  if (llverb) PRINT*,'    scanning set no.',jset
  if (llverb) PRINT*,'   ',inbmat,iweight,itypmat,isetdist,ilendef
  READ(JPLUN) IDIM1,IDIM2,IPAR1,IPAR2,ICOR1,ICOR2
  if (llverb) PRINT*,'   ',idim1,idim2,ipar1,ipar2,icor1,icor2
  IF ((IPAR1==KPAR).AND.(IPAR2==KPAR)) LLFOUND=.TRUE.
!         skip coordinate records
  READ(JPLUN)
  READ(JPLUN)
  IF (LLFOUND) THEN
    PRINT*,'   ...found in set no.',jset,'. Reading the data.'
!              If you wanna cheat, just comment this out.
    IF (INBMAT/=NSMAX+1) CALL ABOR1('ERROR - BAD MATRIX NUMBER')
    IF (ITYPMAT/=1) CALL ABOR1('ERROR - NOT VERT COV MATRICES')
    IF (ISETDIST/=2) CALL ABOR1('ERROR - NOT DISTRIB BY WAVE N')
    IF (ILENDEF/=1) CALL ABOR1('ERROR - BAD DEF LIST LENGTH')
    IF (IDIM1/=KDIM) CALL ABOR1('ERROR - BAD 1ST DIMENSION')
    IF (IDIM2/=KDIM) CALL ABOR1('ERROR - BAD 2ND DIMENSION')
    IF (ICOR1/=ICOR2) CALL ABOR1('ERROR - COORDS DIFFER')
    DO JN=0,NSMAX
      READ(JPLUN)
      READ(JPLUN) ((PCOV(JJ,JK,JN),JK=1,KDIM),JJ=1,KDIM),ICHECK
      IF (ICHECK/=3141592) CALL ABOR1('ERROR - WRONG CHECK WORD')
    ENDDO
    EXIT
  ELSE
!              skip the set
    DO JN=1,INBMAT
      IF(ILENDEF>0) READ(JPLUN)
      READ(JPLUN)
    ENDDO
  ENDIF
ENDDO
CLOSE(JPLUN)
IF (LLFOUND) THEN
  KRET=0
ELSE
  PRINT*,' Warning - could not find matrix set.'
  PCOV(:,:,:)=0.0_JPRB
  KRET=1
ENDIF
IF (LHOOK) CALL DR_HOOK('RDGSACOV',1,ZHOOK_HANDLE)
END SUBROUTINE RDGSACOV
