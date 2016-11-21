SUBROUTINE READ_IASICHANS(KERR)

!**** SUBROUTINE READ_IASICHANS 

!        A. Collard   ECMWF     12/12/06

!     PURPOSE
!     -------
!        Reads in required IASI channel numbers

!**   INTERFACE
!     ---------
!        READ_IASICHANS is called from SUVARBC or DEFRUN

!     METHOD
!     ------
!        Reads the namelist file used by BUFR2ODB_IASI to determine
!        the IASI channels to be used

!     EXTERNALS
!     ---------

!     MODIFICATIONS
!     -------------
!     12/12/06   Original version   A. Collard
!     T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     19/11/14   C. Lupu Updates to sensors and platform lists from rttov_consts
!     03/2013  Reads all-sky channel mask (S. Migliorini)
!-------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LECMWF
USE YOMSATS  , ONLY : M__MAXIASICHANS, M__NUMIASICHANS, &
 & IASICHAN, LIASICHAN, MSENSOR_CHANCOUNT
USE RTTOV_CONST  , ONLY : INST_ID_IASI
USE YOMMP0   , ONLY : MYPROC, NPROC
USE YOMLUN   , ONLY : NULOUT ,NULUSR3, NULUSR4
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(OUT)    :: KERR

INTEGER(KIND=JPIM) :: ICHAN
INTEGER(KIND=JPIM) :: INIU1, IOMASTER, ITAG, IOS
INTEGER(KIND=JPIM) :: I__NUMBER_OF_CHANNELS, I__CHANNELS(M__MAXIASICHANS)
INTEGER(KIND=JPIM) :: I__CHANS_PACK(0:M__MAXIASICHANS)

LOGICAL            :: LL__CHANNELS(M__MAXIASICHANS)
INTEGER(KIND=JPIM) :: I__CHANS_PACK_MASK(M__MAXIASICHANS)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

NAMELIST /CHANNELS2LOAD/ I__NUMBER_OF_CHANNELS, I__CHANNELS

IF (LHOOK) CALL DR_HOOK('READ_IASICHANS',0,ZHOOK_HANDLE)

  KERR = 0

  ! First read in IASI channels in ODB
  IOMASTER=1
  IF(MYPROC == IOMASTER .OR. .NOT.LECMWF) THEN
     ! Default values
     I__NUMBER_OF_CHANNELS = 0
     DO ICHAN = 1, M__MAXIASICHANS
        I__CHANNELS(ICHAN) = ICHAN
     ENDDO
     I__CHANS_PACK(0) = I__NUMBER_OF_CHANNELS
     I__CHANS_PACK(1:M__MAXIASICHANS) = I__CHANNELS
     ! Open file
     INIU1=NULUSR3
     WRITE(NULOUT,*)'READING iasichans namelist file:'
     OPEN(INIU1,STATUS='OLD',FORM='FORMATTED',FILE='iasichannels',IOSTAT=IOS)
     IF (IOS == 0) THEN
        READ(INIU1,NML=CHANNELS2LOAD,IOSTAT=IOS)
        IF (IOS == 0) THEN
           WRITE(NULOUT,*)'iasichannels READ OK'
           I__CHANS_PACK(0) = I__NUMBER_OF_CHANNELS
           I__CHANS_PACK(1:M__MAXIASICHANS) = I__CHANNELS
        ELSE
           WRITE(NULOUT,*)'ERROR reading iasichans namelist file'
           KERR = 1
        ENDIF
        CLOSE(INIU1)
     ENDIF
     ! Open channel mask file 
     IF(LECMWF) THEN
       INIU1=NULUSR4
       WRITE(NULOUT,*)'READING iasichans_allskymask namelist file:'
       OPEN(INIU1,STATUS='OLD',FORM='FORMATTED',FILE='iasichannels_allskymask',IOSTAT=IOS)
       IF (IOS == 0) THEN
          READ(INIU1,NML=CHANNELS2LOAD,IOSTAT=IOS)
          IF (IOS == 0) THEN
             WRITE(NULOUT,*)'iasichannels all-sky mask READ OK'
             IF (I__NUMBER_OF_CHANNELS /= I__CHANS_PACK(0)) THEN
                WRITE(NULOUT,*)'ERROR number of channels in all-sky mask namelist file differs from that in iasichans namelist file'
                KERR = 1
             ENDIF 
             I__CHANS_PACK_MASK(1:M__MAXIASICHANS) = I__CHANNELS
          ELSE
           ! file needed at the moment. Alternatively, when this file is not found, L__Chans_Pack could be set 
           ! according to all-sky flag for all channels (SM)
             WRITE(NULOUT,*)'ERROR reading iasichans all-sky mask namelist file'
             KERR = 1
          ENDIF
          CLOSE(INIU1)
       ELSE
          WRITE(NULOUT,*)'ERROR opening iasichans all-sky mask namelist file'
          KERR = 1
       ENDIF
    ENDIF
  ENDIF
  IF(NPROC > 1 .AND. LECMWF) THEN
     ITAG=5555
     CALL MPL_BROADCAST(I__CHANS_PACK,KROOT=IOMASTER,KTAG=ITAG,&
          & CDSTRING='READ_IASICHANS:')
     ITAG=5560
     CALL MPL_BROADCAST(I__CHANS_PACK_MASK,KROOT=IOMASTER,KTAG=ITAG,&
          & CDSTRING='READ_IASICHANS:')
  ENDIF
  I__NUMBER_OF_CHANNELS = I__CHANS_PACK(0)
  I__CHANNELS = I__CHANS_PACK(1:M__MAXIASICHANS)
  LL__CHANNELS(1:M__MAXIASICHANS) = .FALSE.
  WHERE (I__CHANS_PACK_MASK == 1) LL__CHANNELS = .TRUE.
  ALLOCATE(IASICHAN(I__NUMBER_OF_CHANNELS))
  ALLOCATE(LIASICHAN(I__NUMBER_OF_CHANNELS))
  M__NUMIASICHANS = I__NUMBER_OF_CHANNELS
  IASICHAN(:) = I__CHANNELS(1:I__NUMBER_OF_CHANNELS)
  LIASICHAN(:) = LL__CHANNELS(1:I__NUMBER_OF_CHANNELS)
  WRITE(NULOUT,*) 'READ_IASICHANS: ', Count(LIASICHAN), ' all-sky channels out of ', I__number_of_channels, &
    & ' in all-sky mask namelist file'
  MSENSOR_CHANCOUNT(INST_ID_IASI) = M__NUMIASICHANS

IF (LHOOK) CALL DR_HOOK('READ_IASICHANS',1,ZHOOK_HANDLE)
END SUBROUTINE READ_IASICHANS
