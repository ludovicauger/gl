SUBROUTINE LFISPLIT

! PURPOSE.
! --------
!  Split a LFI file into several ones, according to a selection rule
!  to be defined by the user in a namelist file.
!  Remark : if only 1 file should be created, then this procedure is a filter.

! INTERFACE.
! ----------
!  Usage : $(lfitools) split input-file namelist-file

! Namelist file should contains a namelist NAMSPLIT with the following variables :
!   IFILES    : number of files to make
!   CLNAME(:) : array of output filenames
!   CLHEADER(:) : array of common fields in each output file
!   CLBODY(:,i) : array of specific fields for output file #i
!   INIMES      : verbosity level : 0, 1 or 2 (default is ?)

! METHOD.
! -------
!  Use lfi* subroutines

! AUTHOR.
! -------
!  RYAD EL KHATIB *METEO-FRANCE*
!  ORIGINAL : 29-Mar-2012

!  MODIFICATIONS.
!  ------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPIB

IMPLICIT NONE

INTEGER(KIND=JPIM), PARAMETER :: ILUNIN=1 ! Input file unit number
INTEGER(KIND=JPIM), PARAMETER :: ILUNAM=4 ! namelist file unit number
INTEGER(KIND=JPIM), PARAMETER :: IULOUT=6 ! output unit number (listing)
INTEGER(KIND=JPIM), PARAMETER :: JPMAXFILES=3 ! Max number of files in output
INTEGER(KIND=JPIM), PARAMETER :: JPMAXFIELDS=256 ! Max number of specific/common fields in output files

INTEGER(KIND=JPIM) :: IARGUMENTS=0 ! Number of arguments in command line
INTEGER(KIND=JPIM) :: IREP=0       ! LFI error code
INTEGER(KIND=JPIM) :: INIMES=1     ! Verbosity
INTEGER(KIND=JPIM) :: INBARI=0
INTEGER(KIND=JPIM) :: INBARP=0
INTEGER(KIND=JPIM) :: JI,JK, ILONG, IPOSEX
INTEGER(KIND=JPIM) :: ILUNOUT(JPMAXFILES) ! output files unit numbers
INTEGER(KIND=JPIM) :: IBODY(JPMAXFILES) ! number of of specific fields in each output file
INTEGER(KIND=JPIM) :: IHEADER ! number of of common fields in output files
INTEGER(KIND=JPIM) :: IFILES=0     ! Number of files to create
INTEGER(KIND=JPIM) :: IARGC
CHARACTER(LEN=256) :: CLMAIN=' '   ! program name
CHARACTER(LEN=256) :: CLTOOL=' '   ! tool name
CHARACTER(LEN=256) :: CLFILE=' '   ! input filename
CHARACTER(LEN=256) :: CLNAME(JPMAXFILES)=' ' ! output filenames
CHARACTER(LEN=256) :: CLNAML=' '   ! namelist filename
CHARACTER(LEN=3)   :: CLSTIN='OLD'
CHARACTER(LEN=7)   :: CLSTOUT='UNKNOWN'
CHARACTER(LEN=4)   :: CLOSTA='KEEP'
CHARACTER(LEN=16)  :: CLHEADER(JPMAXFIELDS)=' '          ! common fields in each output file
CHARACTER(LEN=16)  :: CLBODY(JPMAXFIELDS,JPMAXFILES)=' ' ! specific fields for each output file
LOGICAL :: LLNOMM=.TRUE.
LOGICAL :: LLERFA=.TRUE.
LOGICAL :: LLIMST=.FALSE.
LOGICAL :: LLALL=.FALSE.
INTEGER(KIND=JPIB), ALLOCATABLE :: ITAB(:)

NAMELIST/NAMSPLIT/IFILES,CLNAME,CLHEADER,CLBODY,INIMES

#include "abor1.intfb.h"

IARGUMENTS = IARGC()

IF (IARGUMENTS /= 3) THEN

  CALL GETARG(0,CLMAIN)
  CALL GETARG(1,CLTOOL)
  PRINT *, 'Usage: '//TRIM(CLMAIN)//' '//TRIM(CLTOOL)//' input-file namelist-file'

ELSE

! Get namelist file
  CALL GETARG(3,CLNAML)
  OPEN(UNIT=ILUNAM,FILE=TRIM(CLNAML),STATUS='OLD')
  DO JI=1,JPMAXFILES
    ILUNOUT(JI)=6+JI
    WRITE(CLNAME(JI),'(''fort.'',I1)') ILUNOUT(JI)
  ENDDO
  REWIND(ILUNAM)
  READ(ILUNAM,NAMSPLIT)
  WRITE(IULOUT,'(''NUMBER OF FILES TO MAKE : '',I1,'' VERBOSITY = '',I1)') IFILES,INIMES
  IF (INIMES > 1) THEN
    WRITE(IULOUT,'(''EXPECTED FIELDS IN EACH OUTPUT FILE : '')')
  ENDIF
  DO JK=1,JPMAXFIELDS
    IF (CLHEADER(JK)==' ') THEN
      IHEADER=JK-1
      EXIT
    ENDIF
  ENDDO
  DO JI=1,IFILES
    IF (INIMES > 1) THEN
      WRITE(IULOUT,'(''  IN FILE '',A,'' : '')') TRIM(CLNAME(JI))
      DO JK=1,IHEADER
        WRITE(IULOUT,'(10X,A16)') CLHEADER(JK)
      ENDDO
    ENDIF
    DO JK=1,JPMAXFIELDS
      IF (CLBODY(JK,JI)/=' ') THEN
        IF (INIMES > 1) THEN
          WRITE(IULOUT,'(10X,A16)') CLBODY(JK,JI)
        ENDIF
      ELSE
        IBODY(JI)=JK-1
        EXIT
      ENDIF
    ENDDO
  ENDDO
  CLOSE(ILUNAM)

! Get input file
  CALL GETARG(2,CLFILE)
  CALL LFINMG (INIMES,IULOUT)
  CALL LFIOUV(IREP,ILUNIN,LLNOMM,TRIM(CLFILE),CLSTIN,LLERFA,LLIMST,INIMES,INBARP,INBARI)
  CALL TESTIREP('CANNOT OPEN INPUT FILE '//TRIM(CLFILE))

! Proceed :

! Open files
  DO JI=1,IFILES
    INBARP=IHEADER+IBODY(JI)
    CALL LFIOUV(IREP,ILUNOUT(JI),LLNOMM,TRIM(CLNAME(JI)),CLSTOUT,LLERFA,LLIMST,INIMES,INBARP,INBARI)
    CALL TESTIREP('CANNOT OPEN INPUT FILE '//TRIM(CLNAME(JI)))
  ENDDO

! Copy header records
  DO JI=1,IHEADER
    CALL LFINFO(IREP,ILUNIN,CLHEADER(JI),ILONG,IPOSEX)
    IF (IREP == 0 .AND. ILONG == 0) THEN
      WRITE(IULOUT,'(''WARNING : Header record named '',A16, &
       & '' was not found in input file'')') CLHEADER(JI)
    ELSEIF (IREP == 0) THEN
      ALLOCATE(ITAB(ILONG))
      CALL LFILEC(IREP,ILUNIN,CLHEADER(JI),ITAB,ILONG)
      DO JK=1,IFILES
        CALL LFIECR(IREP,ILUNOUT(JK),CLHEADER(JI),ITAB,ILONG)
        CALL TESTIREP('CANNOT WRITE '//CLHEADER(JI)//' ON FILE '//TRIM(CLNAME(JK)))
      ENDDO
      DEALLOCATE(ITAB)
    ELSE
      CALL TESTIREP('CANNOT GET INFO FROM '//CLHEADER(JI)//' ON FILE '//TRIM(CLNAME(JK)))
    ENDIF
  ENDDO

! Copy specific fields
  DO JK=1,IFILES
    DO JI=1,IBODY(JK)
      CALL LFINFO(IREP,ILUNIN,CLBODY(JI,JK),ILONG,IPOSEX)
      IF (IREP == 0 .AND. ILONG == 0) THEN
        WRITE(IULOUT,'(''WARNING : Body record named '',A16,'' for file '',A, &
         & '' was not found in input file'')') CLBODY(JI,JK),TRIM(CLNAME(JK))
      ELSEIF (IREP == 0) THEN
        ALLOCATE(ITAB(ILONG))
        CALL LFILEC(IREP,ILUNIN,CLBODY(JI,JK),ITAB,ILONG)
        CALL LFIECR(IREP,ILUNOUT(JK),CLBODY(JI,JK),ITAB,ILONG)
        CALL TESTIREP('CANNOT WRITE '//CLBODY(JI,JK)//' ON FILE '//TRIM(CLNAME(JK)))
        DEALLOCATE(ITAB)
      ELSE
        CALL TESTIREP('CANNOT GET INFO FROM '//CLBODY(JI,JK)//' ON FILE '//TRIM(CLNAME(JK)))
      ENDIF
    ENDDO
  ENDDO

! Close files
  CALL LFIFER(IREP,ILUNIN,CLOSTA)
  CALL TESTIREP('CANNOT CLOSE INPUT FILE '//TRIM(CLFILE))
  DO JI=1,IFILES
    CALL LFILAF(IREP,ILUNOUT(JI),LLALL)
    CALL TESTIREP('CANNOT CATALOG OUTPUT FILE '//TRIM(CLNAME(JI)))
    CALL LFIFER(IREP,ILUNOUT(JI),CLOSTA)
    CALL TESTIREP('CANNOT CLOSE OUTPUT FILE '//TRIM(CLNAME(JI)))
  ENDDO

ENDIF

STOP

CONTAINS

SUBROUTINE TESTIREP(CDERROR)

CHARACTER(LEN=*) :: CDERROR

IF (IREP /= 0) THEN
  CALL ABOR1('LFISPLIT : '//TRIM(CDERROR))
ENDIF

END SUBROUTINE TESTIREP

END SUBROUTINE LFISPLIT
