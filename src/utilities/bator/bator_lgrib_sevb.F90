!=============================================================
!  liste des modules
!         bator_lgrib_sevb
!=============================================================

!=============================================================
!  T. Montmerle   CNRM/GMAP/OBS     07/2004
!      mise en forme    D. Puech  01/2006
!  04/2006 : Trojakova A. : adding decoding via GRIBEX 
!
!  MSG/Seviri data Grib to bator converter
!=============================================================

SUBROUTINE bator_lgrib_sevb(kobs,kw) 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE bator_module

implicit none

INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs,kw
INTEGER, PARAMETER :: nbfic = 17          ! Number of SEVIRI fields to extract

CHARACTER(LEN=13) :: nomfic             ! input grib file name

REAL(KIND=JPRB),ALLOCATABLE :: ptab(:,:,:)   ! Decoded files
REAL(KIND=JPRB),ALLOCATABLE :: values(:,:,:) ! Decoded files
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) jfic, nbfovtot, nbscantot, nbfov, nbscan
INTEGER(KIND=JPIM) jfov,jscan,iflg, jc, nbchannels

IF (LHOOK) CALL DR_HOOK('BATOR_LGRIB_SEV',0,ZHOOK_HANDLE)

nbchannels=8
iflg=32783  ! rdbflag@body  num 1 2 3 4 9

! Namelist parameters 
WRITE(NULOUT,*) "NFREQ_SEV=",NFREQ_SEV,"NLON_GRIB=",NLON_GRIB,"NLAT_GRIB=",NLAT_GRIB
nomfic='GRIB.sevb'
nbfovtot=NLON_GRIB
nbscantot=NLAT_GRIB

! Grid size

nbfov = int(nbfovtot/NFREQ_SEV)
nbscan = int(nbscantot/NFREQ_SEV)
if (allocated(values)) deallocate(values)
allocate (values(nbfov,nbscan,nbfic))
write(NULOUT,101) nbfov,nbscan,NFREQ_SEV
if (allocated(ptab)) deallocate(ptab)
allocate(ptab(nbfovtot,nbscantot,nbfic))
call decodegrib(nomfic,nbfovtot,nbscantot,ptab)

! thinning
do jfic=1,nbfic
  do jfov=NFREQ_SEV,nbfovtot,NFREQ_SEV
    do jscan=NFREQ_SEV,nbscantot,NFREQ_SEV
      values(INT(jfov/NFREQ_SEV),INT(jscan/NFREQ_SEV),jfic) = ptab(jfov,jscan,jfic)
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
subset : do jfov=1,nbfov
         do jscan=1,nbscan

! verification de tb
  do jc=1,8
    if ((values(jfov,jscan,1) < 100.).or.(values(jfov,jscan,1) > 500.)) &
      & cycle subset
  enddo

  kobs = kobs +1
  CLSID(kobs) = "     071"            ! Meteosat-8 (MSG)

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
   
enddo
enddo subset

IF (LHOOK) CALL DR_HOOK('BATOR_LGRIB_SEV',1,ZHOOK_HANDLE)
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
