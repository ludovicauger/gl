SUBROUTINE READ_CRISCHANS(KERR)

!**** SUBROUTINE READ_CRISCHANS 

!        Tony Mc ECMWF     10/10/11

!     PURPOSE
!     -------
!        Reads in required CRIS channel numbers

!**   INTERFACE
!     ---------
!        READ_CRISCHANS is called from SUVARBC or DEFRUN

!     METHOD
!     ------
!        Reads the namelist file used by BUFR2ODB_CRIS to determine
!        the CRIS channels to be used

!     EXTERNALS
!     ---------

!     MODIFICATIONS
!     -------------
!     12/12/06   Original version   A. Collard
!     T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     19/11/14  C. Lupu  Updates to sensors and platform lists from rttov_consts
!-----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LECMWF
USE YOMSATS  , ONLY : M__MaxCRISChans, M__NumCRISChans, &
 & CRISCHAN, MSENSOR_CHANCOUNT
USE RTTOV_CONST  , ONLY : INST_ID_CRIS
USE YOMMP0   , ONLY : MYPROC, NPROC
USE YOMLUN   , ONLY : NULOUT ,NULUSR3
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(OUT)    :: KERR

INTEGER(KIND=JPIM) :: ICHAN
INTEGER(KIND=JPIM) :: INIU1, IOMASTER, ITAG, IOS
INTEGER(KIND=JPIM) :: I__Number_of_channels, I__Channels(M__MaxCRISChans)
INTEGER(KIND=JPIM) :: I__Chans_Pack(0:M__MaxCRISChans)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

NAMELIST /CHANNELS2LOAD/ I__number_of_channels, I__channels

IF (LHOOK) CALL DR_HOOK('READ_CRISCHANS',0,ZHOOK_HANDLE)

  KERR = 0

  ! First read in CRIS channels in ODB
  IOMASTER=1
  IF(MYPROC == IOMASTER .OR. .NOT.LECMWF) THEN
     ! Default values
     I__number_of_channels = 0
     DO IChan = 1, M__MaxCRISChans
        I__channels(IChan) = IChan
     ENDDO
     I__Chans_Pack(0) = I__number_of_channels
     I__Chans_Pack(1:M__MaxCRISChans) = I__channels
     ! Open file
     INIU1=NULUSR3
     WRITE(NULOUT,*)'READING CRISchans namelist file:'
     OPEN(INIU1,STATUS='OLD',FORM='FORMATTED',FILE='crischannels',IOSTAT=IOS)
     IF (IOS == 0) THEN
        read(INIU1,NML=CHANNELS2LOAD,IOSTAT=IOS)
        IF (IOS == 0) THEN
           WRITE(NULOUT,*)'CRISchannels READ OK'
           I__Chans_Pack(0) = I__number_of_channels
           I__Chans_Pack(1:M__MaxCRISChans) = I__channels
        ELSE
           WRITE(NULOUT,*)'ERROR reading CRISchans namelist file'
           KERR = 1
        ENDIF
        CLOSE(INIU1)
     ENDIF
  ENDIF
  IF(NPROC > 1 .AND. LECMWF) THEN
     ITAG=5555
     CALL MPL_BROADCAST(I__Chans_Pack,KROOT=IOMASTER,KTAG=ITAG,&
          & CDSTRING='READ_CRISCHANS:')
  ENDIF
  I__number_of_channels = I__Chans_Pack(0)
  I__channels = I__Chans_Pack(1:M__MaxCRISChans)
  ALLOCATE(CRISCHAN(I__number_of_channels))
  M__NumCRISChans = I__number_of_channels
  CRISCHAN(:) = I__channels(1:I__number_of_channels)
  MSENSOR_CHANCOUNT(INST_ID_CRIS) = M__NumCRISChans

IF (LHOOK) CALL DR_HOOK('READ_CRISCHANS',1,ZHOOK_HANDLE)
END SUBROUTINE READ_CRISCHANS
