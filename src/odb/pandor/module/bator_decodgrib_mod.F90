MODULE BATOR_DECODGRIB_MOD

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
USE BATOR_DATETIME_MOD, ONLY : TDAte, ReturnDateArray

CONTAINS

!========================================================================
! liste des modules
!     bator_decodgrib_sev    Read SEVIRI GRIB file via GRIBEX  A. Trojakova
!     bator_lgrib_sev        MSG/Seviri data Grib to bator converter
!     bator_lgrib_sevb        ""    ""     A. Trojakova
!========================================================================

SUBROUTINE BATOR_DECODGRIB_SEV(NOMFIC,PLON,PLAT,PSEV)

IMPLICIT NONE
!
!     Purpose.
!     --------
!
!     Read SEVIRI GRIB file via GRIBEX
!
!     Externals.
!     ----------
!
!     GRIBEX
!     PBOPEN
!     PBGRIB
!     PBCLOSE
!
!     Reference.
!     ----------
!
!     WMO Manual on Codes for GRIB definition.
!     WMO Publication No. 9, Volume B, for grid catalogue numbers.
!
!     See accessing GRIB and BUFR data for a description of the subroutines
!     PBOPEN, PBGRIB and PBCLOSE.
!
!     Author.
!     ---------
!
!     A. Trojakova  2006/10/03  following grdemo.F
!     F. Guillaume  2010/06/18  call to ABOR1 instead using STOP
!     -----------------------------------------------------------------
!
!     Arrays are dimensioned to accommodate GRIB with 1150 lon and 700 lat.
!
INTEGER, PARAMETER :: JPACK=1200000
INTEGER, PARAMETER :: JPBYTES=4
!                        `---> The number of bytes in an INTEGER
!
!     Integer arguments for GRIBEX call
!
INTEGER (KIND=JPIM) :: KSEC0(2)
INTEGER (KIND=JPIM) :: KSEC1(1024)
INTEGER (KIND=JPIM) :: KSEC2(1024)
INTEGER (KIND=JPIM) :: KSEC3(2)
INTEGER (KIND=JPIM) :: KSEC4(512)
!
!     Floating point arguments for GRIBEX call
!
REAL (KIND=JPRB) :: PSEC2(512)
REAL (KIND=JPRB) :: PSEC3(2)
REAL (KIND=JPRB) :: PSEC4(JPACK*5)
!
!     Array for the GRIB product
!
INTEGER (KIND=JPIM) :: KGRIB(JPACK)
!
INTEGER (KIND=JPIM) :: FILE, JCOUNT, KLENG, LENOUT
INTEGER (KIND=JPIM) :: KLENP, KRET, KWORD
INTEGER (KIND=JPIM) :: I,J,II,KPARAM

! 17 products should be read from one GRIB file
INTEGER, PARAMETER :: NPARAM=17

INTEGER (KIND=JPIM) :: PLON,PLAT
REAL (KIND=JPRB) :: PSEV(PLON,PLAT,NPARAM)

! name of input GRIB file
CHARACTER(len=13),  INTENT(IN)    :: NOMFIC
!
!     Open the data file
!
CALL PBOPEN( FILE,trim(NOMFIC), 'r', KRET)
IF( KRET.NE.0 ) THEN
   WRITE (*, *) 'DECODEGRIB: Return code from PBOPEN = ',KRET
   CALL PBCLOSE(FILE, KRET)
   CALL ABOR1('Fault in PBOPEN')
ENDIF
!
!     Loop through GRIB products in the file.
!
JCOUNT = 0
!
   50 CONTINUE
!
!       Increment count of products.
!
   JCOUNT = JCOUNT + 1
!
!       Read the GRIB-coded field into KGRIB.
!
   KLENG = JPACK*JPBYTES
   CALL PBGRIB( FILE, KGRIB, KLENG, LENOUT, KRET )
   IF( KRET.LT.0 ) THEN
     IF( KRET.EQ.-1 ) THEN
        WRITE (*,*) 'DECODEGRIB: End of file.'
        WRITE (*,*) 'DECODEGRIB: Number of products in grib file =',(JCOUNT-1)
        CALL PBCLOSE(FILE, KRET)
        RETURN 
     ELSE
        WRITE (*, *) 'DECODEGRIB: Return code from PBGRIB = ',KRET
        WRITE (*, *) 'DECODEGRIB: after ', JCOUNT,' products.'
        CALL PBCLOSE(FILE, KRET)
        CALL ABOR1('Fault in PBGRIB')
     ENDIF
   ENDIF
   WRITE (*,*) 'DECODEGRIB: Return length from PBGRIB = ',LENOUT
!
!       Decode (unpack) entire GRIB message.
!
   KLENG = (LENOUT+JPBYTES-1)/JPBYTES
   KLENP = JPACK*5
   KRET = 1
   CALL GRIBEX(KSEC0,KSEC1,KSEC2,PSEC2,KSEC3,PSEC3,KSEC4, &
       &                   PSEC4,KLENP,KGRIB,KLENG,KWORD,'D',KRET)
!
!       Check return code.
!
   WRITE (*,*) 'DECODEGRIB: GRIBEX return code = ',KRET
   IF( KRET.GT.0 ) CALL ABOR1('DECODEGRIB: Error in GRIBEX ')
   WRITE(*,*) "KSEC1(6)=",KSEC1(6),"KSEC1(8)=",KSEC1(8)
   ! KSEC1(6) and KSEC1(8) defines product of GRIB file
   ! and their values are harcoded in to_grib.F90
   IF ((KSEC1(6).EQ.1).AND.(KSEC1(8).EQ.39)) THEN
     KPARAM=1
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.62)) THEN
     KPARAM=2
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.73)) THEN
     KPARAM=3
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.87)) THEN
     KPARAM=4
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.97)) THEN
     KPARAM=5
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.108)) THEN
     KPARAM=6
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.120)) THEN
     KPARAM=7
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.134)) THEN
     KPARAM=8
   ELSEIF (KSEC1(6).EQ.2 ) THEN
     KPARAM=9
   ELSEIF (KSEC1(6).EQ.3 ) THEN
     KPARAM=10
   ELSEIF (KSEC1(6).EQ.4 ) THEN
     KPARAM=11
   ELSEIF (KSEC1(6).EQ.5 ) THEN
     KPARAM=12
   ELSEIF (KSEC1(6).EQ.6 ) THEN
     KPARAM=13
   ELSEIF (KSEC1(6).EQ.7 ) THEN
     KPARAM=14
   ELSEIF (KSEC1(6).EQ.8 ) THEN
     KPARAM=15
   ELSEIF (KSEC1(6).EQ.9 ) THEN
     KPARAM=16
   ELSEIF (KSEC1(6).EQ.10 ) THEN
     KPARAM=17
   ELSE
    CALL ABOR1('Wrong data')
   ENDIF
   ! create predefined PSEV array for bator_decodgrib_sev
   II=1
   DO J=1,PLAT
     DO I=1,PLON
       PSEV(I,J,KPARAM)=PSEC4(II)
       II=II+1
     ENDDO
   ENDDO
!
!       Go round again for the next GRIB message.
!
GOTO 50
!
END SUBROUTINE BATOR_DECODGRIB_SEV


!=============================================================
!  T. Montmerle   CNRM/GMAP/OBS     07/2004
!      mise en forme    D. Puech  01/2006
!      call ABOR1 instead using STOP
!
!  MSG/Seviri data Grib to bator converter
!=============================================================

SUBROUTINE bator_lgrib_sev(kobs,kw,AnalysisDate)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

implicit none

INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
TYPE(TDate),INTENT(IN)            :: AnalysisDate
INTEGER(KIND=jpim),dimension(6)   :: t_date
INTEGER, PARAMETER :: nbfic = 17          ! Number of SEVIRI fields to extract

! For grib decoding (using rgb lib)
CHARACTER(LEN=12) :: cgrid              ! Grid defined in &NAMGRID of nam_rgb_sev
CHARACTER(LEN=12) :: cmodl              ! Model defined in &NAMMMODE
CHARACTER(LEN=12) :: ctparam(nbfic)     ! Parameters which grib codes are stored in &NAMPARA
CHARACTER(LEN=12) :: ctniv(nbfic)       ! Levels defined in &NAMLEV
CHARACTER(LEN=12) :: CCNMODE(50)        ! symbolic model names
CHARACTER(LEN=2)  :: csatid
CHARACTER(LEN=256):: cl_error

INTEGER(KIND=JPIM) :: NMODEDES(50,6)     ! Description of each model
INTEGER(KIND=JPIM) :: iopzon             ! Grid option (full/sub-area)
INTEGER(KIND=JPIM) :: itcorsg(6)         ! Array that contain the sub-area parameters
INTEGER(KIND=JPIM) :: itnivau(nbfic)     ! Requested vertical level
INTEGER(KIND=JPIM) :: itdatdeb(4)        ! input: first ref date (AAAA,MM,JJ,HH)
INTEGER(KIND=JPIM) :: itdatfin(4)        ! input: last  ref date (AAAA,MM,JJ,HH)
INTEGER(KIND=JPIM) :: itdtime(2)         ! input: step between 2 dates (JJ,HH)

REAL(KIND=JPRB),ALLOCATABLE :: ptab(:,:,:)   ! Decoded files
REAL(KIND=JPRB),ALLOCATABLE :: values(:,:,:) ! Decoded files
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) NBMODE,iloop,isat,iretalloc
INTEGER(KIND=JPIM) ierr,jfic, nbfovtot, nbscantot, nsatid, nbfov, nbscan
INTEGER(KIND=JPIM) jfov,jscan,iflg, jc, inbdat, iret, nbchannels

NAMELIST / NAMMODE / NBMODE,CCNMODE,NMODEDES
!-----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BATOR_LGRIB_SEV',0,ZHOOK_HANDLE)
WRITE(BATOUT,*) "====>> BATOR_DECODGRIB"

nbchannels=8
iflg=32783  ! rdbflag@body  num 1 2 3 4 9
BATNAM=14

!-----------------------------------------------------------

cgrid = 'SPACEMS08'   ! MSG grid (defined in &NAMGRID)

! Grid size
call rgb_init(iret)
if (iret < 0) then
  write(cl_error,'("ERR : lecgrib_sev/rgb_init  iret =",I3)') iret
  CALL Abor1(cl_error)
endif
call rgb_getparam(cgrid,2,nbfovtot,iret)
if (iret < 0) then
  write(cl_error,'("ERR : lecgrib_sev/rgb_getparam-2  iret =",I3)') iret
  CALL Abor1(cl_error)
endif
call rgb_getparam(cgrid,3,nbscantot,iret)
if (iret < 0) then
  write(cl_error,'("ERR : lecgrib_sev/rgb_getparam-3  iret =",I3)') iret
  CALL Abor1(cl_error)
endif

nbfov = int(nbfovtot/NFREQ_SEV)
nbscan = int(nbscantot/NFREQ_SEV)
allocate (values(nbfov,nbscan,nbfic),STAT=iretalloc)
IF (iretalloc /= 0) CALL Abor1('** ERROR : bator_lgrib_sev() cannot allocate memory for values(:,:,:)')
write(BATOUT,101) nbfov,nbscan,NFREQ_SEV

!* Initialisations
!------------------
t_date(:) = ReturnDateArray(AnalysisDate)
itdatdeb(1:4) = t_date(1:4)
itdatfin(:) = itdatdeb(:)
itdtime(1) = 0; itdtime(2) = 1500

! Grib Decoding of SEVIRI data
cmodl = 'AMS08'       ! Model : MSG (defined in &NAMMODE)
iopzon = 0
itcorsg(1) = 171; itcorsg(2) = 51; itcorsg(3) = 41
itcorsg(4) = 221; itcorsg(5) = 1;  itcorsg(6) = 1
! SEVIRI fields to extract   Tb:
ctparam(1:8)   = 'BT'
ctniv(1:8)   = 'ISOBARE'
itnivau(1)  =  39   ! i.e 3.9 microns channels
itnivau(2)  =  62; itnivau(3)  =  73; itnivau(4)  =  87
itnivau(5)  =  97; itnivau(6)  = 108; itnivau(7)  = 120
itnivau(8)  = 134
! others:
ctniv(9:nbfic) = 'SOMNUA'
itnivau(9:nbfic) = 0
ctparam(9)  = 'DATE'    ! Date
ctparam(10) = 'P2ST'    ! Cloud type
ctparam(11) = 'P3SP'    ! Cloud Top pressure
ctparam(12) = 'P2SQ'    ! Cloud type QF
ctparam(13) = 'P3SQ'    ! Cloud top pressure QF
ctparam(14) = 'LAT'     ! Latitude
ctparam(15) = 'LON'     ! Longitude
ctparam(16) = 'AZISAT'  ! Azimuth
ctparam(17) = 'ZENSAT'  ! Zenithal angle

write(BATOUT,201)
write(BATOUT,202) iret
write(BATOUT,203) cgrid,iopzon
write(BATOUT,204) itcorsg(1:6)
write(BATOUT,205) cmodl,0
write(BATOUT,206) itdatdeb(:)

!* Reading of the sat number in RGB namelist
!-------------------------------------------
OPEN (UNIT=BATNAM,FILE='namelist_rgb',STATUS='OLD',FORM='FORMATTED',IOSTAT=ierr)
IF ( ierr.NE.0) THEN
  WRITE(BATOUT,*) 'BATOR_DECODGRIB:  ERROR , namelist_rgb file can not been opened'
  IF (LHOOK) CALL DR_HOOK('BATOR_LGRIB_SEV',1,ZHOOK_HANDLE)
  RETURN
ENDIF
NMODEDES = -1
READ (UNIT=BATNAM,NML=NAMMODE,IOSTAT=IERR)
DO iloop=1,NBMODE
  IF (trim(CCNMODE(iloop))=='AMS08') isat=iloop
ENDDO
nsatid=NMODEDES(isat,3)
WRITE(BATOUT,*) "  *** NSATID:",nsatid
WRITE(csatid,'(i2)') nsatid
CLOSE(BATNAM)

! lecture des donnees sur grib
!-------------------------------------------------------------------------
!allocate(ptab(nbfovtot, nbscantot, 1))

do jfic=1,nbfic

  inbdat=0; iret=-1

  if (allocated(ptab)) deallocate(ptab)
  allocate(ptab(nbfovtot, nbscantot, 1),STAT=iretalloc)
  IF (iretalloc /= 0) CALL Abor1('** ERROR : bator_lgrib_sev() cannot allocate memory for ptab(:,:,:)')
  write(BATOUT,301) jfic,ctparam(jfic),ctniv(jfic),itnivau(jfic)
  call wdhdat(inbdat, cgrid, iopzon, itcorsg, cmodl, itdatdeb, itdatfin, &
  & itdtime, 0.0, ctparam(jfic), ctniv(jfic), itnivau(jfic),   &
            & ptab, nbfovtot, nbscantot, 1, iret)

  if (iret < 0) then
    write(cl_error,'("ERR : lecgrib_sev : grib file missing  numfic =",I2)') jfic
    CALL Abor1(cl_error)
  endif

  do jfov=NFREQ_SEV,nbfovtot,NFREQ_SEV
    do jscan=NFREQ_SEV,nbscantot,NFREQ_SEV
      values(INT(jfov/NFREQ_SEV),INT(jscan/NFREQ_SEV),jfic) = ptab(jfov,jscan,1)
    enddo
  enddo

enddo

write(BATOUT,*); write(NULOUT,401); write(NULOUT,402)
write(BATOUT,403) values(10,10,14),values(10,10,15)
write(BATOUT,404) values(10,10,16),values(10,10,17)
write(BATOUT,405) values(10,10,1),values(10,10,2),values(10,10,3),values(10,10,4), &
  &               values(10,10,5),values(10,10,6),values(10,10,7),values(10,10,8)
write(BATOUT,406) int(values(10,10,10)),int(values(10,10,12))
write(BATOUT,407) int(values(10,10,11)),int(values(10,10,13))
write(BATOUT,401); write(NULOUT,*)

! ecriture pour bator
!-------------------------------------------------------------------------
do jfov=1,nbfov
subset : do jscan=1,nbscan

! verification de tb
  do jc=1,8
    if ((values(jfov,jscan,jc) < 100.).or.(values(jfov,jscan,jc) > 500.)) &
      & cycle subset
  enddo

  kobs = kobs +1

  CLSID(kobs)(1:6) = "     0"               ! 71:MSG1 - 72:MSG2
  CLSID(kobs)(7:8) = trim(adjustl(csatid))  ! 71:MSG1 - 72:MSG2

  ZENT(kobs,NCIOTP) = 7               ! Observation type (SATEM)
  ZENT(kobs,NCIRFL) = 11111
  ZENT(kobs,NCIOCH) = 211210
  ZENT(kobs,NCIALT) = 36000000        ! Altitude of the measurements
  ZENT(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)  ! YYYYMMDD
  ZENT(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)  ! HHmm
  ZENT(kobs,NCILAT) = values(jfov,jscan,14)  ! Latitude
  ZENT(kobs,NCILON) = values(jfov,jscan,15)  ! Longitude
  ZENT(kobs,NCINLV) = nbchannels      ! Channels number
  ZENTSUP(kobs,1) = 29                ! SEVIRI sensor number (MDBSSIA)
  ZENTSUP(kobs,2) = jscan                ! Scan line (MDB_SCANLINE_AT_RADIANCE)
  ZENTSUP(kobs,3) = jfov                ! Field of view (MDB_SCANPOS_AT_RADIANCE)
  ZENTSUP(kobs,4) = values(jfov,jscan,10)    ! Cloud type (MDBCLDNE_1)
!*AF  ZENTSUP(kobs,5) = 36000000          ! Altitude (MDBSTHA)
  ZENTSUP(kobs,6) = values(jfov,jscan,17)    ! Zenithal angle (MDBSAZA)
  ZENTSUP(kobs,7) = values(jfov,jscan,16)    ! Azimuthal angle (MDBSABA)
  ZENTSUP(kobs,8) = values(jfov,jscan,12)    ! Cloud type QF (MDBCLDNE_2)
  ZENTSUP(kobs,9) = values(jfov,jscan,17)    ! Solar zenith (MDBSOZA)
  ZENTSUP(kobs,10)= values(jfov,jscan,16)    ! Solar azimuth (MDBSOBA)
  ZENTSUP(kobs,11)= values(jfov,jscan,11)    ! Cloud Top Pressure (MDBCLDTOP_1)
  ZENTSUP(kobs,12)= values(jfov,jscan,13)    ! Cloud Top Pressure QF (MDBCLDTOP_2)
  wagons : do jc=1,nbchannels
    kw=kw+1
    ZWAGON(kw,1) = 119
    ZWAGON(kw,2) = jc
    ZWAGON(kw,4) = values(jfov,jscan,jc)
    ZWAGON(kw,5) = iflg
  enddo wagons

enddo subset
enddo

IF (LHOOK) CALL DR_HOOK('BATOR_LGRIB_SEV',1,ZHOOK_HANDLE)
RETURN

! - formats
!---------------------------------------
101 format(/,'Number of SEVIRI pixels to process: ',i4,' x ',i4,'  (NFREQ_SEV=',i2,')')
201 format(/,'-----------------------------------------------')
202 format(' WDHDAT : Return Code iret = ',i4)
203 format(' GRID   : ',a10,'        KOPZON : ',i4)
204 format(' KCORSG :',6i5)
205 format(' MODEL  : ',a10,' Forecast term   : ',i2)
206 format(' DATE   : ',i4,'/',i2.2,'/',i2,' = ',i2.2)
301 format(/,'================ request ',i2,/,' parameter :',a8,' Level type : ',a8,' Level : ',i3)
401 format('*******************************************************************')
402 format('example for the (10,10) gridpoint')
403 format(' lat :',F10.2,7x,' lon :',F10.2)
404 format(' azimuth :',F10.2,7x,' zenith :',F10.2)
405 format(' tb : ',4F10.2,/,6x,4F10.2)
406 format(' cloud type  :',i6,'    quality flag :',i6)
407 format(' cloud press :',i6,'    quality flag :',i6)

END SUBROUTINE bator_lgrib_sev

!=============================================================
!  T. Montmerle   CNRM/GMAP/OBS     07/2004
!      mise en forme    D. Puech  01/2006
!  04/2006 : Trojakova A. : adding decoding via GRIBEX 
!  18/06/2010 F. Guillaume : call ABOR1 instead using STOP
!
!  MSG/Seviri data Grib to bator converter
!=============================================================

SUBROUTINE bator_lgrib_sevb(kobs,kw,AnalysisDate) 

implicit none

INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
TYPE(TDate),INTENT(IN)            :: AnalysisDate
INTEGER(KIND=jpim),dimension(6)   :: t_date
INTEGER, PARAMETER :: nbfic = 17          ! Number of SEVIRI fields to extract

CHARACTER(LEN=13) :: nomfic             ! input grib file name
CHARACTER(LEN=2)  :: csatid

REAL(KIND=JPRB),ALLOCATABLE :: ptab(:,:,:)   ! Decoded files
REAL(KIND=JPRB),ALLOCATABLE :: values(:,:,:) ! Decoded files
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) jfic, nbfovtot, nbscantot, nbfov, nbscan
INTEGER(KIND=JPIM) jfov,jscan,iflg, jc, nbchannels,iretalloc

IF (LHOOK) CALL DR_HOOK('BATOR_LGRIB_SEVB',0,ZHOOK_HANDLE)

nbchannels=8
iflg=32783  ! rdbflag@body  num 1 2 3 4 9

! Namelist parameters 
WRITE(BATOUT,*) "NFREQ_SEV=",NFREQ_SEV,"NLON_GRIB=",NLON_GRIB,"NLAT_GRIB=",NLAT_GRIB
nomfic='GRIB.sevb'
nbfovtot=NLON_GRIB
nbscantot=NLAT_GRIB


! date and time conversion
t_date(:) = ReturnDateArray(AnalysisDate)

! Grid size

nbfov = int(nbfovtot/NFREQ_SEV)
nbscan = int(nbscantot/NFREQ_SEV)
if (allocated(values)) deallocate(values)
allocate (values(nbfov,nbscan,nbfic),STAT=iretalloc)
IF (iretalloc /= 0) CALL Abor1('** ERROR : bator_lgrib_sevb() cannot allocate memory for values(:,:,:)')

write(BATOUT,101) nbfov,nbscan,NFREQ_SEV
if (allocated(ptab)) deallocate(ptab)
allocate(ptab(nbfovtot,nbscantot,nbfic),STAT=iretalloc)
IF (iretalloc /= 0) CALL Abor1('** ERROR : bator_lgrib_sevb() cannot allocate memory for ptab(:,:,:)')

call decodegrib(nomfic,nbfovtot,nbscantot,ptab)

! thinning
do jfic=1,nbfic
  do jfov=NFREQ_SEV,nbfovtot,NFREQ_SEV
    do jscan=NFREQ_SEV,nbscantot,NFREQ_SEV
      values(INT(jfov/NFREQ_SEV),INT(jscan/NFREQ_SEV),jfic) = ptab(jfov,jscan,jfic)
    enddo
  enddo
enddo

write(BATOUT,*); write(NULOUT,401); write(NULOUT,402)
write(BATOUT,403) values(10,10,14),values(10,10,15)
write(BATOUT,404) values(10,10,16),values(10,10,17)
write(BATOUT,405) values(10,10,1),values(10,10,2),values(10,10,3),values(10,10,4), &
  &               values(10,10,5),values(10,10,6),values(10,10,7),values(10,10,8)
write(BATOUT,406) int(values(10,10,10)),int(values(10,10,12))
write(BATOUT,407) int(values(10,10,11)),int(values(10,10,13))
write(BATOUT,401); write(NULOUT,*)

! ecriture pour bator
!-------------------------------------------------------------------------
do jfov=1,nbfov
subset : do jscan=1,nbscan

! verification de tb
  do jc=1,8
    if ((values(jfov,jscan,1) < 100.).or.(values(jfov,jscan,1) > 500.)) &
      & cycle subset
  enddo

  kobs = kobs +1
  CLSID(kobs)(1:6) = "     0"               ! 71:MSG1 - 72:MSG2
  WRITE(csatid,'(i2)') nsatidata
  CLSID(kobs)(7:8) = trim(adjustl(csatid))  ! 71:MSG1 - 72:MSG2

  ZENT(kobs,NCIOTP) = 7               ! Observation type (SATEM)
  ZENT(kobs,NCIRFL) = 11111 
  ZENT(kobs,NCIOCH) = 211210
  ZENT(kobs,NCIALT) = 36000000        ! Altitude of the measurements
  ZENT(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)  ! YYYYMMDD
  ZENT(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)  ! HHmm
  ZENT(kobs,NCILAT) = values(jfov,jscan,14)  ! Latitude
  ZENT(kobs,NCILON) = values(jfov,jscan,15)  ! Longitude
  ZENT(kobs,NCINLV) = nbchannels      ! Channels number
  ZENTSUP(kobs,1) = 29                ! SEVIRI sensor number (MDBSSIA)  
  ZENTSUP(kobs,2) = jscan                ! Scan line (MDB_SCANLINE_AT_RADIANCE)
  ZENTSUP(kobs,3) = jfov                ! Field of view (MDB_SCANPOS_AT_RADIANCE)
  ZENTSUP(kobs,4) = values(jfov,jscan,10)    ! Cloud type (MDBCLDNE_1)
!*AF  ZENTSUP(kobs,5) = 36000000          ! Altitude (MDBSTHA)
  ZENTSUP(kobs,6) = values(jfov,jscan,17)    ! Zenithal angle (MDBSAZA)
  ZENTSUP(kobs,7) = values(jfov,jscan,16)    ! Azimuthal angle (MDBSABA)
  ZENTSUP(kobs,8) = values(jfov,jscan,12)    ! Cloud type QF (MDBCLDNE_2)
  ZENTSUP(kobs,9) = values(jfov,jscan,17)    ! Solar zenith (MDBSOZA)
  ZENTSUP(kobs,10)= values(jfov,jscan,16)    ! Solar azimuth (MDBSOBA)
  ZENTSUP(kobs,11)= values(jfov,jscan,11)    ! Cloud Top Pressure (MDBCLDTOP_1)
  ZENTSUP(kobs,12)= values(jfov,jscan,13)    ! Cloud Top Pressure QF (MDBCLDTOP_2)
  wagons : do jc=1,nbchannels
    kw=kw+1
    ZWAGON(kw,1) = 119
    ZWAGON(kw,2) = jc
    ZWAGON(kw,4) = values(jfov,jscan,jc)
    ZWAGON(kw,5) = iflg
  enddo wagons
   
enddo subset
enddo

IF (LHOOK) CALL DR_HOOK('BATOR_LGRIB_SEVB',1,ZHOOK_HANDLE)
RETURN

! - formats
!---------------------------------------
101 format(/,'Number of SEVIRI pixels to process: ',i4,' x ',i4,'  (NFREQ_SEV=',i2,')')
401 format('*******************************************************************')
402 format('example for the (10,10) gridpoint')
403 format(' lat :',F10.2,7x,' lon :',F10.2)
404 format(' azimuth :',F10.2,7x,' zenith :',F10.2)
405 format(' tb : ',4F10.2,/,6x,4F10.2)
406 format(' cloud type  :',i6,'    quality flag :',i6)
407 format(' cloud press :',i6,'    quality flag :',i6)

END SUBROUTINE bator_lgrib_sevb

!=============================================================

SUBROUTINE DECODEGRIB(NOMFIC,PLON,PLAT,PSEV)

IMPLICIT NONE
!
!     Purpose.
!     --------
!
!     Read SEVIRI GRIB file via GRIBEX
!
!     Externals.
!     ----------
!
!     GRIBEX
!     PBOPEN
!     PBGRIB
!     PBCLOSE
!
!     Reference.
!     ----------
!
!     WMO Manual on Codes for GRIB definition.
!     WMO Publication No. 9, Volume B, for grid catalogue numbers.
!
!     See accessing GRIB and BUFR data for a description of the subroutines
!     PBOPEN, PBGRIB and PBCLOSE.
!
!     Author.
!     ---------
!
!     A. Trojakova  2006/10/03  following grdemo.F
!     F. Guillaume  2010/06/18  call to ABOR1 instead using STOP

!     -----------------------------------------------------------------
!
!     Arrays are dimensioned to accommodate GRIB with 1150 lon and 700 lat.
!
INTEGER, PARAMETER :: JPACK=1200000
INTEGER, PARAMETER :: JPBYTES=4
!                        `---> The number of bytes in an INTEGER
!
!     Integer arguments for GRIBEX call
!
INTEGER (KIND=JPIM) :: KSEC0(2)
INTEGER (KIND=JPIM) :: KSEC1(1024)
INTEGER (KIND=JPIM) :: KSEC2(1024)
INTEGER (KIND=JPIM) :: KSEC3(2)
INTEGER (KIND=JPIM) :: KSEC4(512)
!
!     Floating point arguments for GRIBEX call
!
REAL (KIND=JPRB) :: PSEC2(512)
REAL (KIND=JPRB) :: PSEC3(2)
REAL (KIND=JPRB) :: PSEC4(JPACK*5)
!
!     Array for the GRIB product
!
INTEGER (KIND=JPIM) :: KGRIB(JPACK)
!
INTEGER (KIND=JPIM) :: FILE, JCOUNT, KLENG, LENOUT
INTEGER (KIND=JPIM) :: KLENP, KRET, KWORD
INTEGER (KIND=JPIM) :: I,J,II,KPARAM

! 17 products should be read from one GRIB file
INTEGER, PARAMETER :: NPARAM=17

INTEGER (KIND=JPIM) :: PLON,PLAT
REAL (KIND=JPRB) :: PSEV(PLON,PLAT,NPARAM)

! name of input GRIB file
CHARACTER(len=13),  INTENT(IN)    :: NOMFIC
!
!     Open the data file
!
CALL PBOPEN( FILE,trim(NOMFIC), 'r', KRET)
IF( KRET.NE.0 ) THEN
   WRITE (*, *) 'DECODEGRIB: Return code from PBOPEN = ',KRET
   CALL PBCLOSE(FILE, KRET)
   CALL Abor1('Fault in PBOPEN')
ENDIF
!
!     Loop through GRIB products in the file.
!
JCOUNT = 0
!
   50 CONTINUE
!
!       Increment count of products.
!
   JCOUNT = JCOUNT + 1
!
!       Read the GRIB-coded field into KGRIB.
!
   KLENG = JPACK*JPBYTES
   CALL PBGRIB( FILE, KGRIB, KLENG, LENOUT, KRET )
   IF( KRET.LT.0 ) THEN
     IF( KRET.EQ.-1 ) THEN
        WRITE (*,*) 'DECODEGRIB: End of file.'
        WRITE (*,*) 'DECODEGRIB: Number of products in grib file =',(JCOUNT-1)
        CALL PBCLOSE(FILE, KRET)
        RETURN 
     ELSE
        WRITE (*, *) 'DECODEGRIB: Return code from PBGRIB = ',KRET
        WRITE (*, *) 'DECODEGRIB: after ', JCOUNT,' products.'
        CALL PBCLOSE(FILE, KRET)
        CALL Abor1('Fault in PBGRIB')
     ENDIF
   ENDIF
   WRITE (*,*) 'DECODEGRIB: Return length from PBGRIB = ',LENOUT
!
!       Decode (unpack) entire GRIB message.
!
   KLENG = (LENOUT+JPBYTES-1)/JPBYTES
   KLENP = JPACK*5
   KRET = 1
   CALL GRIBEX(KSEC0,KSEC1,KSEC2,PSEC2,KSEC3,PSEC3,KSEC4, &
       &                   PSEC4,KLENP,KGRIB,KLENG,KWORD,'D',KRET)
!
!       Check return code.
!
   WRITE (*,*) 'DECODEGRIB: GRIBEX return code = ',KRET
   IF( KRET.GT.0 ) THEN
     CALL Abor1('DECODEGRIB: Error in GRIBEX ')
   ENDIF
   WRITE(*,*) "KSEC1(6)=",KSEC1(6),"KSEC1(8)=",KSEC1(8)
   ! KSEC1(6) and KSEC1(8) defines product of GRIB file
   ! and their values are harcoded in to_grib.F90
   ! read satellite id from data 
   nsatidata=KSEC1(3)
   IF ((KSEC1(6).EQ.1).AND.(KSEC1(8).EQ.39)) THEN
     KPARAM=1
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.62)) THEN
     KPARAM=2
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.73)) THEN
     KPARAM=3
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.87)) THEN
     KPARAM=4
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.97)) THEN
     KPARAM=5
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.108)) THEN
     KPARAM=6
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.120)) THEN
     KPARAM=7
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.134)) THEN
     KPARAM=8
   ELSEIF (KSEC1(6).EQ.2 ) THEN
     KPARAM=9
   ELSEIF (KSEC1(6).EQ.3 ) THEN
     KPARAM=10
   ELSEIF (KSEC1(6).EQ.4 ) THEN
     KPARAM=11
   ELSEIF (KSEC1(6).EQ.5 ) THEN
     KPARAM=12
   ELSEIF (KSEC1(6).EQ.6 ) THEN
     KPARAM=13
   ELSEIF (KSEC1(6).EQ.7 ) THEN
     KPARAM=14
   ELSEIF (KSEC1(6).EQ.8 ) THEN
     KPARAM=15
   ELSEIF (KSEC1(6).EQ.9 ) THEN
     KPARAM=16
   ELSEIF (KSEC1(6).EQ.10 ) THEN
     KPARAM=17
   ELSE
    CALL Abor1('Wrong data')
   ENDIF
   ! create predefined PSEV array for bator_decodgrib
   II=1
   DO J=1,PLAT
     DO I=1,PLON
       PSEV(I,J,KPARAM)=PSEC4(II)
       II=II+1
     ENDDO
   ENDDO
!
!       Go round again for the next GRIB message.
!
GOTO 50
!
END SUBROUTINE DECODEGRIB

!=============================================================

END MODULE BATOR_DECODGRIB_MOD
