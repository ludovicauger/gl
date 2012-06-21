!=============================================================
!  liste des modules
!         bator_lgrib_sev
!=============================================================

!=============================================================
!  T. Montmerle   CNRM/GMAP/OBS     07/2004
!      mise en forme    D. Puech  01/2006
!
!  MSG/Seviri data Grib to bator converter
!=============================================================

SUBROUTINE bator_lgrib_sev(kobs,kw)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE bator_module

implicit none

INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs,kw
INTEGER, PARAMETER :: nbfic = 17          ! Number of SEVIRI fields to extract

! For grib decoding (using rgb lib)
CHARACTER(LEN=12) :: cgrid              ! Grid defined in &NAMGRID of nam_rgb_sev
CHARACTER(LEN=12) :: cmodl              ! Model defined in &NAMMMODE
CHARACTER(LEN=12) :: ctparam(nbfic)     ! Parameters which grib codes are stored in &NAMPARA
CHARACTER(LEN=12) :: ctniv(nbfic)       ! Levels defined in &NAMLEV
CHARACTER(LEN=12) :: CCNMODE(50)        ! symbolic model names
CHARACTER(LEN=2)  :: csatid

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

INTEGER(KIND=JPIM) NBMODE,iloop,isat
INTEGER(KIND=JPIM) ierr,jfic, nbfovtot, nbscantot, nsatid, nbfov, nbscan
INTEGER(KIND=JPIM) jfov,jscan,iflg, jc, inbdat, iret, nbchannels

NAMELIST / NAMMODE / NBMODE,CCNMODE,NMODEDES
!-----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BATOR_LGRIB_SEV',0,ZHOOK_HANDLE)
WRITE(NULOUT,*) "====>> BATOR_DECODGRIB"

nbchannels=8
iflg=32783  ! rdbflag@body  num 1 2 3 4 9
NULNAM=14

!-----------------------------------------------------------

cgrid = 'SPACEMS08'   ! MSG grid (defined in &NAMGRID)

! Grid size
call rgb_init(iret)
if (iret < 0) then
  write(NULOUT,801) iret; STOP 1
endif
call rgb_getparam(cgrid,2,nbfovtot,iret)
if (iret < 0) then
  write(NULOUT,802) iret; STOP 1
endif
call rgb_getparam(cgrid,3,nbscantot,iret)
if (iret < 0) then
  write(NULOUT,803) iret; STOP 1
endif

nbfov = int(nbfovtot/NFREQ_SEV)
nbscan = int(nbscantot/NFREQ_SEV)
allocate (values(nbfov,nbscan,nbfic))
write(NULOUT,101) nbfov,nbscan,NFREQ_SEV

!* Initialisations
!------------------
itdatdeb(1) = int(NDATE/10000); itdatdeb(2) = mod(int(NDATE/100.),100)
itdatdeb(3) = mod(NDATE,100); itdatdeb(4) = NRESO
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

write(NULOUT,201)
write(NULOUT,202) iret
write(NULOUT,203) cgrid,iopzon
write(NULOUT,204) itcorsg(1:6)
write(NULOUT,205) cmodl,0
write(NULOUT,206) itdatdeb(:)

!* Reading of the sat number in RGB namelist
!-------------------------------------------
OPEN (UNIT=NULNAM,FILE='namelist_rgb',STATUS='OLD',FORM='FORMATTED',IOSTAT=ierr)
IF ( ierr.NE.0) THEN
  WRITE(NULOUT,*) 'BATOR_DECODGRIB:  ERROR , namelist_rgb file can not been opened'
  RETURN
ENDIF
NMODEDES = -1
READ (UNIT=NULNAM,NML=NAMMODE,IOSTAT=IERR)
DO iloop=1,NBMODE
  IF (trim(CCNMODE(iloop))=='AMS08') isat=iloop
ENDDO
nsatid=NMODEDES(isat,3)
WRITE(NULOUT,*) "  *** NSATID:",nsatid
WRITE(csatid,'(i2)') nsatid
CLOSE(NULNAM)

! lecture des donnees sur grib
!-------------------------------------------------------------------------
!allocate(ptab(nbfovtot, nbscantot, 1))

do jfic=1,nbfic

  inbdat=0; iret=-1

  if (allocated(ptab)) deallocate(ptab)
  allocate(ptab(nbfovtot, nbscantot, 1))

  write(NULOUT,301) jfic,ctparam(jfic),ctniv(jfic),itnivau(jfic)
  call wdhdat(inbdat, cgrid, iopzon, itcorsg, cmodl, itdatdeb, itdatfin, &
  & itdtime, 0.0, ctparam(jfic), ctniv(jfic), itnivau(jfic),   &
            & ptab, nbfovtot, nbscantot, 1, iret)

  if (iret < 0) then
    write(NULOUT,804) jfic; STOP 1
  endif

  do jfov=NFREQ_SEV,nbfovtot,NFREQ_SEV
    do jscan=NFREQ_SEV,nbscantot,NFREQ_SEV
      values(INT(jfov/NFREQ_SEV),INT(jscan/NFREQ_SEV),jfic) = ptab(jfov,jscan,1)
    enddo
  enddo

enddo

write(NULOUT,*); write(NULOUT,401); write(NULOUT,402)
write(NULOUT,403) values(10,10,14),values(10,10,15)
write(NULOUT,404) values(10,10,16),values(10,10,17)
write(NULOUT,405) values(10,10,1),values(10,10,2),values(10,10,3),values(10,10,4), &
  &               values(10,10,5),values(10,10,6),values(10,10,7),values(10,10,8)
write(NULOUT,406) int(values(10,10,10)),int(values(10,10,12))
write(NULOUT,407) int(values(10,10,11)),int(values(10,10,13))
write(NULOUT,401); write(NULOUT,*)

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
  CLSID(kobs) = "     0"//trim(csatid)  ! 71:MSG1 - 72:MSG2

  ZENT(kobs,NCIOTP) = 7               ! Observation type (SATEM)
  ZENT(kobs,NCIRFL) = 11111
  ZENT(kobs,NCIOCH) = 211210
  ZENT(kobs,NCIALT) = 36000000        ! Altitude of the measurements
  ZENT(kobs,NCIDAT) = NDATE           ! YYYYMMDD
  ZENT(kobs,NCIETM) = NRESO*10000     ! HHmm
  ZENT(kobs,NCILAT) = values(jfov,jscan,14)  ! Latitude
  ZENT(kobs,NCILON) = values(jfov,jscan,15)  ! Longitude
  ZENT(kobs,NCINLV) = nbchannels      ! Channels number
  ZENTSUP(kobs,1) = 29                ! SEVIRI sensor number (MDBSSIA)
  ZENTSUP(kobs,2) = jscan                ! Scan line (MDBSCLA)
  ZENTSUP(kobs,3) = jfov                ! Field of view (MDBFOVA)
  ZENTSUP(kobs,4) = values(jfov,jscan,10)    ! Cloud type (MDBCLDNE_1)
  ZENTSUP(kobs,5) = 36000000          ! Altitude (MDBSTHA)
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

801 format(/,'ERR : lecgrib_sev/rgb_init  iret = ',i3,/)
802 format(/,'ERR : lecgrib_sev/rgb_getparam-2  iret = ',i3,/)
803 format(/,'ERR : lecgrib_sev/rgb_getparam-3  iret = ',i3,/)
804 format(/,'ERR : lecgrib_sev : grib file missing  numfic = ',i2)

END SUBROUTINE bator_lgrib_sev
