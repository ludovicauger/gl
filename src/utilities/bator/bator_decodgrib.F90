!=============================================================
!  liste des modules
!         bator_lgrib_sev
!=============================================================

!=============================================================
!  T. Montmerle   CNRM/GMAP/OBS     07/2004
!
!  MSG/Seviri data Grib to bator converter
!=============================================================

!#########################
SUBROUTINE BATOR_LGRIB_SEV
!#########################

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

implicit none

INTEGER, PARAMETER :: NFIC = 17           ! Number of SEVIRI fields to extract
INTEGER, PARAMETER :: NCAN = 8            ! Number of Seviri Channels 

! For grib decoding (using rgb lib)
CHARACTER(LEN=12)   :: CDGRIL             ! Grid defined in &NAMGRID of nam_rgb_sev
CHARACTER(LEN=12)   :: CDMODL             ! Model defined in &NAMMMODE
CHARACTER(LEN=12)   :: CDPARM(NFIC)       ! Parameters which grib codes are stored in &NAMPARA
CHARACTER(LEN=12)   :: CDTNIV(NFIC)       ! Levels defined in &NAMLEV

INTEGER (KIND=JPIM) :: KREPON
INTEGER (KIND=JPIM) :: KOPZON             ! Grid option (full/sub-area)
INTEGER (KIND=JPIM) :: KCORSG(6)          ! Array that contain the sub-area parameters
INTEGER (KIND=JPIM) :: KNIVAU(NFIC)       ! Requested vertical level 
INTEGER (KIND=JPIM) :: KCODCH             ! 0 if the field has been extracted -1 if not
INTEGER (KIND=JPIM) :: KTADDE(4)          ! input: first ref date (AAAA,MM,JJ,HH)
INTEGER (KIND=JPIM) :: KTADFI(4)          ! input: last  ref date (AAAA,MM,JJ,HH)
INTEGER (KIND=JPIM) :: KTADPA(2)          ! input: step between 2 dates (JJ,HH)

REAL (KIND=JPRB)    :: PECHEA             ! Time of the output (O for obs)
REAL (KIND=JPRB),ALLOCATABLE    :: PTAB(:,:,:) ! Decoded files
REAL (KIND=JPRB),ALLOCATABLE    :: PSEV(:,:,:) ! Decoded files
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER ILISTE
INTEGER II, IDILON, IDILAT, ILON_SUB, ILAT_SUB
INTEGER IP,IL,IFLG, ICAN, JW, IRET, JOBS
INTEGER IYYYY, IMM, IDD

IF (LHOOK) CALL DR_HOOK('BATOR_LGRIB_SEV',0,ZHOOK_HANDLE)

!-----------------------------------------------------------
IYYYY = INT(NDATE/10000)
IMM = INT((NDATE - IYYYY*10000)/100.)
IDD = INT( NDATE - IYYYY*10000 - IMM*100.)

IFLG=0
IFLG=IOR(IFLG,ISHFT(3,0))
IFLG=IOR(IFLG,ISHFT(3,2))
IFLG=IOR(IFLG,ISHFT(1,15))

CDGRIL = 'SPACEMS08'   ! MSG grid (defined in &NAMGRID)

! Grid size
CALL RGB_INIT(IRET)
IF (IRET.LT.0) WRITE(NULOUT,*) 'RGB_INIT CALLED BY BATOR_LGRIB_SEV: PROBLEM WITH INITIALISATION PHASE !!!'
CALL RGB_GETPARAM(CDGRIL,2,IDILON,IRET)
IF (IRET.LT.0) WRITE(NULOUT,*) 'RGB_GETPARAM CALLED BY BATOR_LGRIB_SEV: PROBLEM WITH INITIALISATION PHASE !!!'
CALL RGB_GETPARAM(CDGRIL,3,IDILAT,IRET)
IF (IRET.LT.0) WRITE(NULOUT,*) 'RGB_GETPARAM CALLED BY BATOR_LGRIB_SEV: PROBLEM WITH INITIALISATION PHASE !!!'
ILON_SUB = INT(IDILON/NFREQ_SEV)
ILAT_SUB = INT(IDILAT/NFREQ_SEV)
WRITE(NULOUT,*) 
WRITE(NULOUT,*) " Number of SEVIRI pixels to process: ",ILON_SUB," x ",ILAT_SUB

!--------------
!* Allocations
!--------------
allocate ( PSEV(ILON_SUB,ILAT_SUB,NFIC) ) 
allocate ( ZENT(ILON_SUB*ILAT_SUB,12) ) 
allocate ( ZENTSUP(ILON_SUB*ILAT_SUB,12) )
allocate ( ZWAGON(ILON_SUB*ILAT_SUB*NCAN,5) )
allocate ( CLSID(ILON_SUB*ILAT_SUB) ) 

!------------------
!* Initialisations
!------------------

! Bator
!------
ZENT(:,:)=RABSO ; ZENTSUP(:,:)=RABSO ; ZWAGON(:,:)=RABSO

! Grib Decoding of SEVIRI data
!------------------------------
CDMODL = 'AMS08'       ! Model : MSG (defined in &NAMMODE)
KOPZON = 0
KCORSG(1) = 171
KCORSG(2) = 51
KCORSG(3) = 41
KCORSG(4) = 221
KCORSG(5) = 1
KCORSG(6) = 1

KTADDE(1) = IYYYY
KTADDE(2) = IMM
KTADDE(3) = IDD
KTADDE(4) = NRESO
KTADFI(1) = IYYYY
KTADFI(2) = IMM
KTADFI(3) = IDD
KTADFI(4) = NRESO
KTADPA(1) = 00
KTADPA(2) = 1500
ILISTE = 1

PECHEA = 0.

! SEVIRI fields to extract
! Tb:
CDPARM(1:8)   = 'BT'
CDTNIV(1:8)   = 'ISOBARE'
KNIVAU(1)  =  39   ! i.e 3.9 microns channels
KNIVAU(2)  =  62
KNIVAU(3)  =  73
KNIVAU(4)  =  87
KNIVAU(5)  =  97
KNIVAU(6)  = 108
KNIVAU(7)  = 120
KNIVAU(8)  = 134

! others:
CDTNIV(9:NFIC) = 'SOMNUA'
KNIVAU(9:NFIC) = 0
CDPARM(9)  = 'DATE'    ! Date 
CDPARM(10) = 'P2ST'    ! Cloud type
CDPARM(11) = 'P3SP'    ! Cloud Top pressure
CDPARM(12) = 'P2SQ'    ! Cloud type QF
CDPARM(13) = 'P3SQ'    ! Cloud top pressure QF
CDPARM(14) = 'LAT'     ! Latitude
CDPARM(15) = 'LON'     ! Longitude
CDPARM(16) = 'AZISAT'  ! Azimuth 
CDPARM(17) = 'ZENSAT'  ! Zenithal angle

!-------------------------------
!* Extraction of the grib files
!-------------------------------

DO II=1,NFIC

  KREPON=0
  KCODCH=-1

  IF (ALLOCATED(PTAB)) DEALLOCATE(PTAB)
  ALLOCATE(PTAB(IDILON, IDILAT, ILISTE))

  CALL WDHDAT(KREPON, CDGRIL, KOPZON, KCORSG, CDMODL, KTADDE, KTADFI, &
            & KTADPA, PECHEA, CDPARM(II), CDTNIV(II), KNIVAU(II),   &
            & PTAB, IDILON, IDILAT, ILISTE, KCODCH)

  WRITE(NULOUT,*)'-----------------------------------------------'
  WRITE(NULOUT,*)
  WRITE(NULOUT,*)'Return Code KREPON = ',KREPON
  WRITE(NULOUT,*)
  WRITE(NULOUT,*)'For the request # ',II
  WRITE(NULOUT,*)'  grid     : ',CDGRIL,' KOPZON     : ',KOPZON
  WRITE(NULOUT,*)'  KCORSG:',KCORSG(1:6)
  WRITE(NULOUT,*)'  model     : ',CDMODL,' Forecast term   : ',PECHEA
  WRITE(NULOUT,*)'  parameter  : ',CDPARM(II),' Level type : ',CDTNIV(II),' Level     : ',KNIVAU(II)
  WRITE(NULOUT,*)
  WRITE(NULOUT,*)'WDHDAT has found ',KREPON,' dates between ',KTADDE(:),' and ',KTADFI(:)
  WRITE(NULOUT,*)'every = ',KTADPA(:),' min '
  WRITE(NULOUT,*)
  WRITE(NULOUT,*)'Date and values at the points = (1,1), (1,5), (5,1) and (',IDILON,',',IDILAT,')'
  WRITE(NULOUT,*) PTAB(1,1,1),PTAB(1,5,1), PTAB(5,1,1), PTAB(IDILON,IDILAT,1)
  WRITE(NULOUT,*)

  IF (KCODCH.LT.0 ) THEN
     WRITE(NULOUT,*)'!!!!! BATOR_LGRIB_SEV ERROR: GRIB FILE #',II,' (I.E PARAM:',CDPARM(II),') MISSING !!!!!'
     STOP 1
  ENDIF

  DO IP=NFREQ_SEV,IDILON,NFREQ_SEV
     DO IL=NFREQ_SEV,IDILAT,NFREQ_SEV
        PSEV(INT(IP/NFREQ_SEV),INT(IL/NFREQ_SEV),II) = PTAB(IP,IL,1)
     ENDDO
  ENDDO

ENDDO

WRITE(NULOUT,*)
WRITE(NULOUT,*)'*******************************************************************'
WRITE(NULOUT,*)'EXAMPLE FOR THE (10,10) GRIDPOINT:'
WRITE(NULOUT,*)'DATE:',PSEV(10,10,9),' LAT:',PSEV(10,10,14),' LON:',PSEV(10,10,15),' AZIM:', &
 & PSEV(10,10,16),' ZENAN:',PSEV(10,10,17)
WRITE(NULOUT,*)' ===>> TBs:',&
 & PSEV(10,10,1),PSEV(10,10,2),PSEV(10,10,3),PSEV(10,10,4),PSEV(10,10,5), &
 & PSEV(10,10,6),PSEV(10,10,7),PSEV(10,10,8)
WRITE(NULOUT,*)' ===>> CLOUD TYPE:',PSEV(10,10,10),' QUALITY FLAG:',PSEV(10,10,12)
WRITE(NULOUT,*)' ===>> CLOUD TOP PRESSURE:',PSEV(10,10,11),' QUALITY FLAG:',PSEV(10,10,13)
WRITE(NULOUT,*)'*******************************************************************'
WRITE(NULOUT,*)

!-----------------------------
!* Writing in Bator's arrays
!-----------------------------

JW = 1
JOBS = 0

SUBSET : DO IP=1,ILON_SUB
           DO IL=1,ILAT_SUB

!* Reject Bad data
!-----------------
      IF ((PSEV(IP,IL,1).LT.100.).OR.(PSEV(IP,IL,1).GT.500.).OR. &
        & (PSEV(IP,IL,2).LT.100.).OR.(PSEV(IP,IL,2).GT.500.).OR. &
        & (PSEV(IP,IL,3).LT.100.).OR.(PSEV(IP,IL,3).GT.500.).OR. &
        & (PSEV(IP,IL,4).LT.100.).OR.(PSEV(IP,IL,4).GT.500.).OR. &
        & (PSEV(IP,IL,5).LT.100.).OR.(PSEV(IP,IL,5).GT.500.).OR. &
        & (PSEV(IP,IL,6).LT.100.).OR.(PSEV(IP,IL,6).GT.500.).OR. &
        & (PSEV(IP,IL,7).LT.100.).OR.(PSEV(IP,IL,7).GT.500.).OR. &
        & (PSEV(IP,IL,8).LT.100.).OR.(PSEV(IP,IL,8).GT.500.)) CYCLE SUBSET

      JOBS = JOBS +1

!* Sat Id
!---------
      CLSID(JOBS) = "     071"            ! Meteosat-8 (MSG)

!* En-tete
!----------
      ZENT(JOBS,NCIOTP) = 7               ! Observation type (SATEM)
      ZENT(JOBS,NCIRFL) = 11111 
      ZENT(JOBS,NCIOCH) = 211210
      ZENT(JOBS,NCIALT) = 36000000        ! Altitude of the measurements
      ZENT(JOBS,NCIDAT) = NDATE           ! YYYYYMMDD
      ZENT(JOBS,NCIETM) = NRESO*10000     ! HHmm
      ZENT(JOBS,NCILAT) = PSEV(IP,IL,14)  ! Latitude
      ZENT(JOBS,NCILON) = PSEV(IP,IL,15)  ! Longitude
      ZENT(JOBS,NCINLV) = NCAN            ! Channels number

!* En-tete supplementaire (former 200 lines)
!--------------------------------------------
      ZENTSUP(JOBS,1) = 29                ! SEVIRI sensor number (MDBSSIA)  
      ZENTSUP(JOBS,2) = IL                ! Scan line (MDBSCLA)
      ZENTSUP(JOBS,3) = IP                ! Field of view (MDBFOVA)
      ZENTSUP(JOBS,4) = PSEV(IP,IL,10)    ! Cloud type (MDBCLDNE_1)
      ZENTSUP(JOBS,5) = 36000000          ! Altitude (MDBSTHA)
      ZENTSUP(JOBS,6) = PSEV(IP,IL,17)    ! Zenithal angle (MDBSAZA)
      ZENTSUP(JOBS,7) = PSEV(IP,IL,16)    ! Azimuthal angle (MDBSABA)
      ZENTSUP(JOBS,8) = PSEV(IP,IL,12)    ! Cloud type QF (MDBCLDNE_2)
      ZENTSUP(JOBS,9) = PSEV(IP,IL,17)    ! Solar zenith (MDBSOZA)
      ZENTSUP(JOBS,10)= PSEV(IP,IL,16)    ! Solar azimuth (MDBSOBA)
      ZENTSUP(JOBS,11)= PSEV(IP,IL,11)    ! Cloud Top Pressure (MDBCLDTOP_1)
      ZENTSUP(JOBS,12)= PSEV(IP,IL,13)    ! Cloud Top Pressure QF (MDBCLDTOP_2)

!* Loco
!-------
      DO ICAN=1,NCAN
         ZWAGON(JW,1) = 119
         ZWAGON(JW,2) = ICAN
         ZWAGON(JW,3) = -2147483647
         ZWAGON(JW,4) = PSEV(IP,IL,ICAN)
         ZWAGON(JW,5) = IFLG
         JW=JW+1
      ENDDO

   ENDDO
ENDDO SUBSET
INBOBS=JOBS
write(NULOUT,*)  'INBOBS selection :',INBOBS

IF (LHOOK) CALL DR_HOOK('BATOR_LGRIB_SEV',1,ZHOOK_HANDLE)
END SUBROUTINE BATOR_LGRIB_SEV
