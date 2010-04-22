SUBROUTINE RGB_INIT(KRET)

USE RGB_MODULE

IMPLICIT NONE

#include "rgb_namel.h"

!**** *RGB_INIT*  - INITIALIZE CONFIG VARIABLES OF READ_GRIB_BDAP SOFTWARE
!

!        EXPLICIT ARGUMENTS
!        --------------------
 
INTEGER KRET           ! output: return code (negative in case of error)
!                                if IRET=-1, error when reading namelist
!                                if IRET=-2, incoherency


!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE

!     EXTERNALS.
!     ----------

!     AUTHOR.
!     -------
!        Denis Paradis Meteo France, DSI/DEV

!     MODIFICATIONS.
!     --------------
!        ORIGINAL      :2003-02-04
!                      :2004-02-13  gaussian, spectral and spaceview grids
!                                   introduction (NGRIDDES 2nd dim -> 13)
!
!     ------------------------------------------------------------------

!     LOCAL INTEGER SCALARS
INTEGER I, IERR, INBFICH, ILOOP, ILMAX1, ILMAX2

!     LOCAL LOGICAL
LOGICAL :: LLTEST
LOGICAL :: LLFIRST = .FALSE.

!     LOCAL CHARACTER
CHARACTER(LEN=JPMAXLFINA)  :: CLNFICH(JPMAXNFICH)

!     ------------------------------------------------------------------
#ifdef DEBUG
WRITE(*,*) '--------------'
WRITE(*,*) 'RGB_INIT: CALL'
WRITE(*,*) '--------------'
#endif

KRET = 0

IF (LLFIRST) RETURN   ! Initialization is already done

LLFIRST=.TRUE.

!     ------------------------------------------------------------------

OPEN (UNIT=14,FILE='namelist_rgb',STATUS='OLD',FORM='FORMATTED',IOSTAT=IERR)
IF ( IERR.NE.0) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , namelist_rgb file can not been opened'
  WRITE(*,*) '          -------  (OPEN error code=',IERR,' ).'
  KRET = -1
  RETURN
ENDIF

!     -------------------------
!     Initialization by default
!     -------------------------

NBFICH   = -1
NBGRID   = -1
NBMODE   = -1
NBPARA   = -1
NBLEVE   = -1

NGRIDDES = -1
NMODEDES = -1
NPARADES = -1

!     ------------------------------------------------
! 1/  Reading of the variables in the namelist NAMFILE
!     ------------------------------------------------

REWIND (UNIT=14)
READ (UNIT=14,NML=NAMFILE,IOSTAT=IERR)

IF ( IERR.NE.0) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , namelist_rgb file can not been correctly read'
  WRITE(*,*) '          -------  (READ error code=',IERR,' for NAMFILE).'
  KRET = -1
  RETURN
ENDIF

IF ( NBFICH.GT.JPMAXNFICH ) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , the number of GRIB files to read (',NBFICH,')'
  WRITE(*,*) '          -------  is greater than ',JPMAXNFICH
  WRITE(*,*) '          You should modify JPMAXNFICH in the module RGB_MODULE'
  WRITE(*,*) '          or modify the namelist namelist_rgb'
  KRET = -2
  RETURN
ELSEIF ( NBFICH.LT.1 ) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , the number of GRIB files to read (',NBFICH,')'
  WRITE(*,*) '          -------  is smaller than 1'
  WRITE(*,*) '          You should modify the namelist namelist_rgb'
  KRET = -2
  RETURN
ENDIF

INBFICH = 0
DO I=1,NBFICH
  INQUIRE(FILE=CCNFICH(I),EXIST=LLTEST)
  IF (LLTEST) THEN
    INBFICH = INBFICH + 1
    CLNFICH(INBFICH) = CCNFICH(I)
  ELSE
    WRITE(*,*) '          -------'
    WRITE(*,*) 'RGB_INIT: CAUTION, the file ',CCNFICH(I)
    WRITE(*,*) '          -------   DO NOT EXIST'
    WRITE(*,*) '   Verify your list of files CCNFICH in namelist_rgb'
  ENDIF 
ENDDO
NBFICH = INBFICH
CCNFICH(1:NBFICH) = CLNFICH(1:NBFICH)
CCNFICH(NBFICH+1:JPMAXNFICH) = ''

!     ------------------------------------------------
! 2/  Reading of the variables in the namelist NAMGRID
!     ------------------------------------------------

REWIND (UNIT=14)
READ (UNIT=14,NML=NAMGRID,IOSTAT=IERR)

IF ( IERR.NE.0) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , namelist_rgb file can not been correctly read'
  WRITE(*,*) '          -------  (READ error code=',IERR,' for NAMGRID).'
  KRET = -1
  RETURN
ENDIF

IF ( NBGRID.GT.JPMAXNGRID ) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , the number of symbolic grids (',NBGRID,')'
  WRITE(*,*) '          -------  is greater than ',JPMAXNGRID
  WRITE(*,*) '          You should modify JPMAXNGRID in the module RGB_MODULE'
  WRITE(*,*) '          or modify the namelist namelist_rgb'
  KRET = -2
  RETURN
ELSEIF ( NBGRID.LT.1 ) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , the number of symbolic grids (',NBGRID,')'
  WRITE(*,*) '          -------  is smaller than 1'
  WRITE(*,*) '          You should modify the namelist namelist_rgb'
  KRET = -2
  RETURN
ENDIF
!
! Grid definition control
!
DO I=1,NBGRID
  SELECT CASE (NGRIDDES(I,1))
!
! LAT-LON grid case
  CASE (0, 10, 20, 30)
!ILMAX1 = northest calculated latitude
    ILMAX1=NGRIDDES(I,4) + NGRIDDES(I,8)*(NGRIDDES(I,2)-1)
!ILMAX2 = eastest calculated longitude
    ILMAX2=NGRIDDES(I,6) + NGRIDDES(I,9)*(NGRIDDES(I,3)-1)
    IF (ILMAX1.NE.NGRIDDES(I,5) .OR. ILMAX2.NE.NGRIDDES(I,7)) THEN
      WRITE(*,*) '          -------'
      WRITE(*,*) 'RGB_INIT:  ERROR , the grid definition of ',CCNGRID(I)
      WRITE(*,*) '          -------  is not coherent :'
      WRITE(*,*) 'NGRIDDES = ',(NGRIDDES(I,ILOOP),ILOOP=1,9)
      WRITE(*,*) '          You should modify namelist_rgb'
      KRET = -2
      RETURN
    ENDIF
    IF (NGRIDDES(I,1).EQ.0) THEN
      NGRIDDES(I,10:13)=0
    ENDIF
!
! GAUSSIAN grid case
  CASE (4, 14, 24, 34)
    IF ( (NGRIDDES(I,9).NE.0 .AND. NGRIDDES(I,9).NE.1) .OR.   &
       & (NGRIDDES(I,9).EQ.0 .AND. NGRIDDES(I,3).EQ.1) .OR.   &
       & (NGRIDDES(I,9).EQ.1 .AND. NGRIDDES(I,3).NE.1) ) THEN
      WRITE(*,*) '          -------'
      WRITE(*,*) 'RGB_INIT:  ERROR , the grid definition of ',CCNGRID(I)
      WRITE(*,*) '          -------  is not coherent (reduced,regular?):'
      WRITE(*,*) 'NGRIDDES = ',(NGRIDDES(I,ILOOP),ILOOP=1,9)
      WRITE(*,*) '          You should modify namelist_rgb'
      KRET = -2
      RETURN
    ENDIF
    IF (NGRIDDES(I,1).EQ.4) THEN
      NGRIDDES(I,10:13)=0
    ENDIF
!
! SPECTRAL coefficients
  CASE (50, 60, 70, 80)
!
! Unused elements
    NGRIDDES(I,5:9)=0
    IF ( NGRIDDES(I,3).NE.1 .OR.    &
       & NGRIDDES(I,2).NE.(NGRIDDES(I,4)+1)*(NGRIDDES(I,4)+2) ) THEN
      WRITE(*,*) '          -------'
      WRITE(*,*) 'RGB_INIT:  ERROR , the grid definition of ',CCNGRID(I)
      WRITE(*,*) '          -------  is not coherent :'
      WRITE(*,*) '          NGRIDDES = ',(NGRIDDES(I,ILOOP),ILOOP=1,4)
      WRITE(*,*) '          You should modify namelist_rgb'
      KRET = -2
      RETURN
    ENDIF
    IF (NGRIDDES(I,1).EQ.50) THEN
      NGRIDDES(I,10:13)=0
    ENDIF
!
! SPACEVIEW perspective
  CASE (90)
    NGRIDDES(I,10:13)=0
!
! OTHER
  CASE DEFAULT
    WRITE(*,*) '          -------'
    WRITE(*,*) 'RGB_INIT:  ERROR , the grid definition of ',CCNGRID(I)
    WRITE(*,*) '          -------  is not recognized.'
    WRITE(*,*) '          This data representation type is unknown:'
    WRITE(*,*) '          NGRIDDES(I,1) = ',NGRIDDES(I,1),' for grid num I=',I
    WRITE(*,*) '          You should modify namelist_rgb or update rgb_init.F90'
    KRET = -2
    RETURN
  END SELECT
   
ENDDO

!     ------------------------------------------------
! 3/  Reading of the variables in the namelist NAMMODE
!     ------------------------------------------------

REWIND (UNIT=14)
READ (UNIT=14,NML=NAMMODE,IOSTAT=IERR)

IF ( IERR.NE.0) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , namelist_rgb file can not been correctly read'
  WRITE(*,*) '          -------  (READ error code=',IERR,' for NAMMODE).'
  KRET = -1
  RETURN
ENDIF

IF ( NBMODE.GT.JPMAXNMODE ) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , the number of symbolic models (',NBMODE,')'
  WRITE(*,*) '          -------  is greater than ',JPMAXNMODE
  WRITE(*,*) '          You should modify JPMAXNMODE in the module RGB_MODULE'
  WRITE(*,*) '          or modify the namelist namelist_rgb'
  KRET = -2
  RETURN
ELSEIF ( NBMODE.LT.1 ) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , the number of symbolic models (',NBMODE,')'
  WRITE(*,*) '          -------  is smaller than 1'
  WRITE(*,*) '          You should modify the namelist namelist_rgb'
  KRET = -2
  RETURN
ENDIF
!
! Model definition control
!
DO I=1,NBMODE
  DO ILOOP=1,6
   IF (NMODEDES(I,ILOOP).LT.0 .OR. NMODEDES(I,ILOOP).GT.255) THEN
      IF (ILOOP.GE.5 .AND. NMODEDES(I,ILOOP).EQ.-1) THEN
! the second interval is not mandatory (-1 indicates a missing value)
        CONTINUE
      ELSE
        WRITE(*,*) '          -------'
        WRITE(*,*) 'RGB_INIT:  ERROR , the model definition of ',CCNMODE(I)
        WRITE(*,*) '          -------  for NMODEDES indexes : ',I,' and ',ILOOP
        WRITE(*,*) '          is out of interval 0-255 : ',NMODEDES(I,ILOOP)
        WRITE(*,*) '          You should modify namelist_rgb'
        KRET = -2
        RETURN
      ENDIF
    ENDIF
  ENDDO
  DO ILOOP=3,5,2
    IF (NMODEDES(I,ILOOP+1).LT.NMODEDES(I,ILOOP)) THEN
      WRITE(*,*) '          -------'
      WRITE(*,*) 'RGB_INIT:  ERROR , the interval definition of ',CCNMODE(I)
      WRITE(*,*) '          -------  is not coherent! Min = ',NMODEDES(I,ILOOP)
      WRITE(*,*) '                                and Max = ',NMODEDES(I,ILOOP+1)
      WRITE(*,*) '          You should modify namelist_rgb'
      KRET = -2
      RETURN
    ENDIF
  ENDDO
ENDDO


!     ------------------------------------------------
! 4/  Reading of the variables in the namelist NAMPARA
!     ------------------------------------------------

REWIND (UNIT=14)
READ (UNIT=14,NML=NAMPARA,IOSTAT=IERR)

IF ( IERR.NE.0) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , namelist_rgb file can not been correctly read'
  WRITE(*,*) '          -------  (READ error code=',IERR,' for NAMPARA).'
  KRET = -1
  RETURN
ENDIF

IF ( NBPARA.GT.JPMAXNPARA ) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , the number of parameters (',NBPARA,')'
  WRITE(*,*) '          -------  is greater than ',JPMAXNPARA
  WRITE(*,*) '          You should modify JPMAXNPARA in the module RGB_MODULE'
  WRITE(*,*) '          or modify the namelist namelist_rgb'
  KRET = -2
  RETURN
ELSEIF ( NBPARA.LT.1 ) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , the number of parameters (',NBPARA,')'
  WRITE(*,*) '          -------  is smaller than 1'
  WRITE(*,*) '          You should modify the namelist namelist_rgb'
  KRET = -2
  RETURN
ENDIF

!     ------------------------------------------------
! 5/  Reading of the variables in the namelist NAMLEVE
!     ------------------------------------------------

REWIND (UNIT=14)
READ (UNIT=14,NML=NAMLEVE,IOSTAT=IERR)

IF ( IERR.NE.0) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , namelist_rgb file can not been correctly read'
  WRITE(*,*) '          -------  (READ error code=',IERR,' for NAMLEVE).'
  KRET = -1
  RETURN
ENDIF

IF ( NBLEVE.GT.JPMAXNLEVE ) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , the number of level types (',NBLEVE,')'
  WRITE(*,*) '          -------  is greater than ',JPMAXNLEVE
  WRITE(*,*) '          You should modify JPMAXNLEVE in the module RGB_MODULE'
  WRITE(*,*) '          or modify the namelist namelist_rgb'
  KRET = -2
  RETURN
ELSEIF ( NBLEVE.LT.1 ) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_INIT:  ERROR , the number of level types (',NBLEVE,')'
  WRITE(*,*) '          -------  is smaller than 1'
  WRITE(*,*) '          You should modify the namelist namelist_rgb'
  KRET = -2
  RETURN
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE RGB_INIT
