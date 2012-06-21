!+ Initialise satellite-dependent data for tovs.
!
SUBROUTINE TOVCF (kerr, msat, kidsat, knsat, ivch)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
!
! Description:
! to initialise satellite-dependent data and coefficients
! for tovs rt routines for all noaa satellites.
!
! Method:
!
! Current code owner: saf nwp
!
! History:
! version   date        comment
! -------   ----        -------
!          18/09/91  changed coeff files for noaa-12
!          13/08/92. for version 2. store for required sats only
!                    add ssu and change channel indices to:
!                    1-20 = hirs 1-20, 21-24 = msu 1-4, 25-27 = ssu 1-3
!          18/3/95  modified by marco matricardi,ecmwf, to read sequential
!                    formatted input files*
!          11/7/96   modified to read file faster on vpp and also sat height
!          modified by erik andersson to read either ascii or ieee input file
!          modified by roger saunders to add bias file version in arg list
!          19/6/97 modified to include ozone 
!          (dec 97) modified by rose munro to add msat as an input parameter
!          (may 98)  modified by roger saunders for 43 lev code + atovs + satzen
!          (mar 99) modified by roger saunders to allow for (noaa-2->noaa-5)
!              note for vtpr filter sets 1 and 3 are loaded up for all 4 sats
!                 so there are 16 channels
!          12/15/99   v. sherlock 
!                    modified to read ir emissivity coeffs"
!                     have included read of unformatted (binary) input file but have"
!                     not generated corresp. ieee file (or modif code to generate ieee file)"
!                    iu1 replaced by nui1 at rws request"
!          26/1/00   r. saunders  made backward compatible with rttov-5 
!          21/08/00  Steve Engish: number of mw emissivity coeffs increased from 59 to 140
! Declarations:
! Modules used:
  USE cparam , ONLY : &
  ! imported paramters:
  jpnsat ,&     ! total max sats to be used
  jplev  ,&     ! no. of pressure levels
  jptovs ,&     ! max no. of sats in coef file
  jpch   ,&     ! max. no. of tovs channels
  jphir  ,&     ! max. no. of hirs channels
  jpmsu  ,&     ! max. no. of msu channels
  jpamsu ,&     ! max. no. of amsu channels
  jpssu  ,&     ! max. no. of ssu channels
  jpvtpr ,&     ! max. no. of vtpr channels
  jpcofm ,&     ! mixed gas coeffs (max)
  jpcofw ,&     ! water vapour coeffs (max)
  jpcofo ,&     ! ozone coeffs (max)
  nulout ,&     ! unit for error messages
  rcnv   ,&     ! kg/kg--> ppmv
  ! imported scalar variables with intent (in):
  niu1          ! unit for rt files 

  USE taucfn 

  USE tovchn , ONLY : &
  ! imported arrays with intent (out):
  wvnum  ,&      ! wavenumber in cm**-1
  bcon1  ,&      ! 1st planck function constant in mw/m**2/sr/cm**-4
  bcon2  ,&      ! 2nd planck function constant in k/cm**-1
  tc1    ,&      ! band correction coefficient: offset in k
  tc2    ,&      ! band correction coefficient: slope in k/k
  gamma          ! "gamma factor" transmittance corrections

  USE msufrq , ONLY : &
  ! imported arrays with intent (out):
  freq           ! channel frequencies in ghz

  USE prfref , ONLY : &
  ! imported array variables with intent (out):
  pref   ,&     ! reference pressure profile in hpa
  tref   ,&     ! ref. temperature profile for humidity in k
  wref   ,&     ! ref. specific humidity profile in kg/kg
  tozref ,&     ! ref. temperature profile for ozone in k
  ozref         ! reference ozone profile in ppmv

  USE prfcon , ONLY : &
  ! imported scalar variables with intent (out):
  nrttov         ! rttov version number

  USE prflim , ONLY : &
  ! imported array variables with intent (out):
  tmax  ,&      ! maximum temperature limit  (k)
  tmin  ,&      ! minimum temperature limit  (k)
  qmax  ,&      ! maximum specific humidity limit (g/kg)
  qmin  ,&      ! minimum specific humidity limit (g/kg)
  ozmax ,&      ! maximum ozone limit (ppmv)
  ozmin         ! minimum ozone limit (ppmv)

  USE geocon , ONLY : &
  ! imported array variables with intent (out):
  htsat ,&      ! satellite altitude in km
  ratoe         ! ratio satellite-orbit/earth radii

  USE emisir , ONLY : &
  ! imported array variables with intent (out):
  emcir         ! satellite and ir channel for surf. emissivity model ssirem

  USE emismw , ONLY : &
  ! imported array variables with intent (out):
  emc    ,&     ! emissivity model data
  mpol          ! polarisation of each channel

  IMPLICIT NONE

  ! subroutine arguments
  ! scalar arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(in) :: knsat         ! input number of sat. to be processed
  ! array  arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(in) :: kidsat(knsat) ! input list of satellites to be proc
  ! scalar arguments with intent(inout):
  INTEGER(KIND=JPIM), INTENT(inout) :: msat       ! in input first satellite index to use
                                       ! in output last satellite index
  ! array  arguments with intent(inout):
  INTEGER(KIND=JPIM), INTENT(inout) :: ivch(jpch,jpnsat) ! output list of valid channels
  ! scalar arguments with intent(out):
  INTEGER(KIND=JPIM), INTENT(out) :: kerr         ! return code (0=ok)
  !
  ! local scalars:
  CHARACTER(LEN=6) :: head1
  CHARACTER(LEN=7) :: head2
  CHARACTER(LEN=1) :: header
  CHARACTER(LEN=5) :: header1
  CHARACTER(LEN=7) :: header2
  CHARACTER(LEN=6) :: header3
  CHARACTER(LEN=7) :: header4
  CHARACTER(LEN=40) :: header5
  CHARACTER(LEN=255) :: filename
  INTEGER(KIND=JPIM) :: jpmax
  INTEGER(KIND=JPIM) :: insat
  INTEGER(KIND=JPIM) :: satid
  INTEGER(KIND=JPIM) :: ifound
  INTEGER(KIND=JPIM) :: ios
  INTEGER(KIND=JPIM) :: m
  INTEGER(KIND=JPIM) :: ilev
  INTEGER(KIND=JPIM) :: iilev
  INTEGER(KIND=JPIM) :: jsat
  INTEGER(KIND=JPIM) :: jjsat
  INTEGER(KIND=JPIM) :: i
  INTEGER(KIND=JPIM) :: ijpchoz
  INTEGER(KIND=JPIM) :: irec
  INTEGER(KIND=JPIM) :: jch
  INTEGER(KIND=JPIM) :: ji
  INTEGER(KIND=JPIM) :: jj
  INTEGER(KIND=JPIM) :: jk
  INTEGER(KIND=JPIM) :: ijpch
  INTEGER(KIND=JPIM) :: mchus
  INTEGER(KIND=JPIM) :: numhd
  INTEGER(KIND=JPIM) :: numdt
  INTEGER(KIND=JPIM) :: nbias
  REAL(KIND=JPRB)    :: pp
  REAL(KIND=JPRB)    :: rearth = 6371.03
  REAL(KIND=JPRB)    :: zpeedl
  REAL(KIND=JPRB)    :: zpcon1
  REAL(KIND=JPRB)    :: zpcon2
  LOGICAL :: lera40
  LOGICAL :: llget
  LOGICAL :: llieee

  ! local arrays:
  INTEGER(KIND=JPIM) :: ich(jpnsat)
  INTEGER(KIND=JPIM) :: status(jpch,jpnsat)
  INTEGER(KIND=JPIM) :: iksat(jptovs)
  REAL(KIND=JPRB)    :: zhtsat(jpnsat) 

!- end of header ------------------------------------------------------
  
  !
  !*********************************************************************
  !  1.  read transmission coefficients,gammas,wavenumbers   etc
  !*********************************************************************
  !
  jpmax     = jphir+jpmsu+jpssu+jpamsu
  insat     = msat
  ilev      = jplev
  ifound    = 0
  lera40    = .FALSE.
  !
  filename =  'rt_coef_atovs_newpred_ieee.dat'
  INQUIRE(file=TRIM(filename),exist=llieee)

  IF(llieee) THEN
     WRITE(nulout,*) 'tovcf now reading ieee-file'
     OPEN(niu1,status='old',access='sequential',       &
          form='unformatted',file=TRIM(filename),iostat=ios)
     IF(ios /= 0) THEN
        kerr = 1
        WRITE(nulout,*) 'tovcf rt file open problem'
        RETURN
     ENDIF
     READ(niu1) satid, ijpch, iilev
     IF(ijpch == jpvtpr) lera40 = .TRUE.
     REWIND(niu1)
  ELSE
     filename =  'rt_coef_atovs_newpred_fmt.dat'
     WRITE(nulout,*) 'tovcf now reading ascii-file'
     OPEN(niu1, status='old', access='sequential',       &
          form='formatted', file=TRIM(filename), iostat=ios)
     IF(ios /= 0) THEN
        kerr = 1
        WRITE(nulout,*) 'tovcf rt file open problem'
        RETURN
     ENDIF
     READ(niu1,104) head1, satid, head2
     READ(niu1,105) header, numhd, numdt, header1, nbias, header2, &
          nrttov, header3, iilev, header4, ijpch, header5
     IF(ijpch == jpvtpr) lera40 = .TRUE.
     REWIND(niu1)
     IF ( nrttov < 4 ) THEN
        kerr = 4
        WRITE(nulout,*) 'old coefficient file!'
        RETURN
     ENDIF
  ENDIF
  !
  !..put required sat ids in array 
  DO jjsat=1,knsat
     IF(lera40)THEN
        iksat(jjsat) = kidsat(jjsat)      ! allow for vtpr
     ELSE      
        iksat(jjsat) = kidsat(jjsat)-4     
     ENDIF
     IF (iksat(jjsat) < 1 .OR. iksat(jjsat) > jptovs) THEN
        kerr = 9
        RETURN
     ENDIF
  ENDDO
  !
  DO jsat=1,jptovs
     IF(ifound < knsat)THEN           ! only read if want more sats
        !
        IF(llieee) THEN
           READ(niu1) satid, ijpch, iilev
           IF(ijpch > jpch .OR. iilev /= ilev) THEN
              WRITE(nulout,*) 'tovcf:too many chans or levels differ' 
              kerr = 11
              RETURN
           ENDIF
        ELSE
           READ(niu1,104) head1, satid, head2
        ENDIF
        !
        IF(satid <= 0 .OR. satid > jptovs)THEN
           kerr = 9
           WRITE(nulout,*) 'tovcf:bad satid ' 
           RETURN
        ENDIF
        !
        !..is this a satellite we want?
        llget = .FALSE.
        DO jjsat = 1 , knsat 
           IF (satid == iksat(jjsat))THEN
              llget     = .TRUE.
              msat      = jjsat + insat
              ifound    = ifound + 1
              ich(msat) = jphir+jpmsu+jpssu               ! tovs satellite
              IF(lera40 .AND. satid <= 4) ich(msat) = jpvtpr ! vtpr satellite
              IF((lera40.AND.satid > 14) .OR. &
                   (.NOT.lera40.AND.satid > 10))ich(msat)=47   ! atovs
              IF(ich(msat) > jpch)THEN
                 kerr = 3
                 RETURN
              ENDIF
           ENDIF
        ENDDO
        !
        IF(llieee) THEN
           IF(llget) THEN
              IF(ijpch /= ich(msat)) THEN
                 kerr = 11
                 RETURN
              ENDIF
              READ(niu1) zpeedl,zpcon1,zpcon2,zhtsat(msat),nbias,nrttov
              READ(niu1) m,status(1:jpmax,msat),wvnum(1:jpmax,msat) &
                   ,tc1(1:jpmax,msat),tc2(1:jpmax,msat),gamma(1:jpmax,msat)
              IF(nrttov > 5)READ(niu1) m,m,m, (emcir(msat,:,ji), ji=1,5)
              READ(niu1) emc(:),mpol(1:jpmax,msat)
              READ(niu1) pref(:,msat),tref(:,msat),wref(:,msat), &
                   tozref(:,msat),ozref(:,msat)
              wref (:,msat) = wref (:,msat)*1E+06*1.60771704  ! kg/kg to ppmv
              ozref(:,msat) = ozref(:,msat)*rcnv !kg/kg-->ppmv               
              !
              READ(niu1)tmax(:,msat),tmin(:,msat),qmax(:,msat), &
                   qmin(:,msat),ozmax(:,msat),ozmin(:,msat) 
              CALL allocfm(msat,jplev,jpmax,jpcofm)
              CALL allocfw(msat,jplev,jpmax,jpcofw)
              CALL allocfo(msat,jplev,jpmax,jpcofo)
              READ(niu1) (cf(msat)%m(:,1:jpmax,ji),ji=1,jpcofm)
              READ(niu1) (cf(msat)%w(:,1:jpmax,ji),ji=1,jpcofw)
              READ(niu1) (cf(msat)%o(:,1:jpmax,ji),ji=1,jpcofo)
              IF ( nrttov < 4 ) THEN
                 kerr = 4
                 WRITE(nulout,*) 'old coefficient file!'
                 RETURN
              ENDIF
           ELSE
              READ(niu1)
              READ(niu1)
              READ(niu1)
              READ(niu1)
              READ(niu1)
              READ(niu1)
              READ(niu1)
              READ(niu1)
              READ(niu1)
           ENDIF
        ELSE
           READ(niu1,105)header,numhd,numdt,header1,nbias,header2, &
                nrttov,header3,iilev,header4,ijpch,header5
           IF ( nrttov < 4 ) THEN
              kerr = 4
              WRITE(nulout,*) 'old coefficient file!'
              RETURN
           ENDIF
           IF(llget)THEN
              IF(ijpch /= ich(msat) .OR. iilev /= ilev) THEN
                 kerr = 11
                 RETURN
              ENDIF
           ENDIF
           !     
           DO i=1,numhd
              READ(niu1,*)
           ENDDO
           IF(llget) THEN
              READ(niu1,*) zpeedl,zpcon1,zpcon2,zhtsat(msat)
           ELSE
              READ(niu1,*)
           ENDIF
           READ(niu1,*)
           READ(niu1,*)
           !
           DO jch=1,ijpch
              IF(llget) THEN
                 READ(niu1,415)m,status(jch,msat),wvnum(jch,msat), &
                      tc1(jch,msat),tc2(jch,msat),gamma(jch,msat)
              ELSE
                 READ(niu1,*) 
              ENDIF
           ENDDO
           IF(nrttov > 5)THEN
              DO irec=1,3
                 READ(niu1,*)
              ENDDO
              IF (lera40 .AND. satid <= 4) THEN  ! vtpr satellite
                 DO jch=1,jpvtpr
                    IF (llget) THEN
                       READ(niu1,*) m, m, m,                      &
                            emcir(msat,jch,1),emcir(msat,jch,2),  &
                            emcir(msat,jch,3),emcir(msat,jch,4),  &
                            emcir(msat,jch,5)
                    ELSE
                       READ(niu1,*)
                    ENDIF
                 ENDDO
              ELSE
                 DO jch=1,jphir+jpmsu+jpssu
                    IF (llget) THEN
                       READ(niu1,*) m, m, m,                      &
                            emcir(msat,jch,1),emcir(msat,jch,2),  &
                            emcir(msat,jch,3),emcir(msat,jch,4),  &
                            emcir(msat,jch,5)
                    ELSE
                       READ(niu1,*)
                    ENDIF
                 ENDDO
              ENDIF
           ENDIF
           !          
           DO irec=1,4
              READ(niu1,*)
           ENDDO
           !....read microwave surface emissivity model coeffs...
           IF(llget) THEN
              DO irec=1,35
                  READ(niu1,*)(emc((irec-1)*4+i),i=1,4)
              ENDDO
              READ(niu1,*)
              IF((lera40.AND.satid <= 14).OR.    &
                   (.NOT.lera40 .AND. satid <= 10))THEN
                 READ(niu1,*)(mpol(20+i,msat),i=1,jpmsu)
              ELSE
                 READ(niu1,*)(mpol(27+i,msat),i=1,jpamsu)
              ENDIF
           ELSE
              DO irec = 1 , 37
                 READ(niu1,*)
              ENDDO
           ENDIF
           READ(niu1,*)
           !....read reference profile........................
           READ(niu1,*)
           DO i=1,ilev
              IF(llget) THEN
                 READ(niu1,515) pref(i,msat), tref(i,msat), &
                      wref(i,msat), tozref(i,msat) ,ozref(i,msat)
                 wref(i,msat)  = wref(i,msat)*1E+06*1.60771704  ! kg/kg to ppmv
                 ozref(i,msat) = ozref(i,msat)*rcnv !kg/kg-->ppmv
              ELSE
                 READ(niu1,*)
              ENDIF
           ENDDO
           !....now read rt limits ............................
           READ(niu1,*)
           DO i = 1 , ilev  
              IF(llget) THEN
                 READ(niu1,915)pp,tmax(i,msat),tmin(i,msat), &
                      qmax(i,msat),qmin(i,msat),ozmax(i,msat),ozmin(i,msat) 
              ELSE
                 READ(niu1,*)
              ENDIF
           ENDDO
           !...now read transmittance coefficients............
           READ(niu1,*)
           IF(llget) THEN
             CALL ALLOCFM(MSAT,ilev,ijpch,jpcofm)
           ENDIF
           DO jk=1,ijpch
              DO jj=1,ilev
                 IF(llget) THEN
                    READ(niu1,615)(cf(msat)%m(jj,jk,ji),ji=1,5)
                    READ(niu1,615)(cf(msat)%m(jj,jk,ji),ji=6,10)
                    READ(niu1,615)(cf(msat)%m(jj,jk,ji),ji=11,jpcofm)
                 ELSE
                    READ(niu1,*)
                    READ(niu1,*)
                    READ(niu1,*)
                 ENDIF
              ENDDO
           ENDDO
           !
           READ(niu1,*)
           IF(llget) THEN
             CALL allocfw(msat,ilev,ijpch,jpcofw)
           ENDIF
           DO jk=1,ijpch
              DO jj=1,ilev
                 IF(llget) THEN
                    READ(niu1,615)(cf(msat)%w(jj,jk,ji),ji=1,5)
                    READ(niu1,615)(cf(msat)%w(jj,jk,ji),ji=6,10)
                    READ(niu1,615)(cf(msat)%w(jj,jk,ji),ji=11,jpcofw)
                 ELSE
                    READ(niu1,*)
                    READ(niu1,*)
                    READ(niu1,*)
                 ENDIF
              ENDDO
           ENDDO
           !
           READ(niu1,*)
           IF(lera40.AND.satid <= 4)THEN
              ijpchoz = jpvtpr
           ELSE
              ijpchoz = jphir
           ENDIF
           IF(llget) THEN
             CALL allocfo(msat,ilev,ijpchoz,jpcofo)
           ENDIF
           DO jk=1,ijpchoz
              DO jj=1,ilev
                 IF(llget) THEN
                    READ(niu1,615)(cf(msat)%o(jj,jk,ji),ji=1,5)
                    READ(niu1,615)(cf(msat)%o(jj,jk,ji),ji=6,10)
                    READ(niu1,615)(cf(msat)%o(jj,jk,ji),ji=11,jpcofo)
                 ELSE
                    READ(niu1,*)
                    READ(niu1,*)
                    READ(niu1,*)
                 ENDIF
              ENDDO
           ENDDO
        ENDIF
        !
     ENDIF
  ENDDO
  !
105 FORMAT(a1,i1,1x,i4,1x,a5,i2,a7,i1,a6,i2,a7,i2,a40)
215 FORMAT(f13.1,1x,e13.7,1x,f8.6,1x,f5.1)
104 FORMAT(a6,i2,5x,a7)
315 FORMAT(f10.8,1x,f10.8,1x,f10.8,1x,f10.8)
415 FORMAT(i2,1x,i1,1x,e18.10,1x,e18.10,1x,e18.10,1x,e18.10)
515 FORMAT(f7.2,1x,f7.3,1x,e12.6,1x,f7.3,1x,e12.6) 
615 FORMAT(5(1x,e15.8))
915 FORMAT(3(1x,f7.2),4(1x,e10.4)) 
  !
  !
  !**************************************************************************
  !*     compute all specific constants/coeffs   
  !**************************************************************************
  !
  !*  store planck function coefficients + valid channel ids.
  !
  DO jsat=insat + 1, insat + knsat
     mchus = 0
     DO jch=1,ich(jsat)
        bcon1(jch,jsat) = zpcon1*wvnum(jch,jsat)**3
        bcon2(jch,jsat) = zpcon2*wvnum(jch,jsat)
        IF(status(jch,jsat) == 1)THEN
           mchus            = mchus + 1
           ivch(mchus,jsat) =jch
        ENDIF
     END DO
  END DO
  !
  !     -----------------------------------------------------------------
  !
  !* store frequencies in ghz
  !
  DO jsat=insat + 1,insat + knsat
     DO jch=1,ich(jsat)
        freq(jch,jsat)=wvnum(jch,jsat)*zpeedl/1.0e9
     END DO
  END DO
  !
  !* set up satellite geometry constants
  !              --- -- --------- -------- ----------
  DO jsat=insat + 1,insat + knsat
     htsat(jsat) = zhtsat(jsat)          ! satellite height
     ratoe(jsat) = (rearth+htsat(jsat))/rearth
  END DO
  !
  !     -----------------------------------------------------------------
  !
  CLOSE(niu1)
  msat = insat + ifound
  !
  RETURN
END SUBROUTINE TOVCF
