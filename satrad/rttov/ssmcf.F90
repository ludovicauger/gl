!+ Initialise satellite-dependent data for .SSM/I and TMI on TRMM
!
SUBROUTINE SSMCF (kerr, msat, kidsat, knsat, ivch)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
! Description:
! to initialise satellite-dependent data and coefficients
! for tovs rt routines for all DMSP satellites.
!
!
! Method:
!
! Current code owner: saf nwp
!
! History:
! version   date        comment
! -------   ----        -------
!     Removed MRFSFILE AND YOMLUN  R. Saunders 26 Jan 00
!     Added TMI coeff reading      R. Saunders 21 Feb 00
!     Added fastem v2 coeff reading S. English 8 Aug 00
! Declarations:
! Modules used:
  USE cparam , ONLY : &
  ! imported paramters:
  jpnsat ,&     ! total max sats to be used
  jplev  ,&     ! no. of pressure levels
  jpdmsp ,&     ! max no. of sats in coef file
  jpch   ,&     ! max. no. of tovs channels
  jpssmi ,&     ! max. no. of ssmi channels
  jphir  ,&
  jpmsu  ,&
  jpssu  ,&
  jpamsu ,&
  jptmi  ,&     ! max. no. of tmi channels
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
  REAL(KIND=JPRB)  :: pp
  REAL(KIND=JPRB)  :: rearth = 6371.03
  REAL(KIND=JPRB)  :: zpeedl
  REAL(KIND=JPRB)  :: zpcon1
  REAL(KIND=JPRB)  :: zpcon2
  LOGICAL :: llget
  LOGICAL :: llieee

  ! local arrays:
  INTEGER(KIND=JPIM) :: ich(jpnsat)
  INTEGER(KIND=JPIM) :: status(jpch,jpnsat)
  INTEGER(KIND=JPIM) :: iksat(jpdmsp)
  REAL(KIND=JPRB)  :: zhtsat(jpnsat) 
!- end of header ------------------------------------------------------
  !
  !*********************************************************************
  !  1.  read transmission coefficients,gammas,wavenumbers   etc
  !*********************************************************************
  !
  jpmax     = jphir+jpmsu+jpssu+jpamsu
  insat = msat
  ilev = jplev
  ifound = 0
!  mpol(:,:) = 0
  IF(knsat > 3)THEN
     WRITE(nulout,*) 'SSMCF:too many DMSP sats requested max of 3' 
     kerr=2
     RETURN
  ENDIF
!
  filename = 'rt_coef_ssmi_newpred_ieee.dat' 
  INQUIRE(file=TRIM(filename),exist=llieee)
  
  IF(llieee) THEN
     WRITE(nulout,*) 'SSMCF now reading ieee-file'
     OPEN(niu1,status='old',access='sequential',       &
          form='unformatted',file=TRIM(filename),iostat=ios)
  ELSE
     filename = 'rt_coef_ssmi_newpred.dat' 
     WRITE(nulout,*) 'SSMCF now reading ascii-file'
     OPEN(niu1,status='old',access='sequential',       &
          form='formatted',file=TRIM(filename),iostat=ios)
  ENDIF
  IF(ios /= 0) THEN
     kerr = 1
     WRITE(nulout,*) 'ssmcf rt file open problem'
     RETURN
  ENDIF
  !
  !..put required sat ids in array 
  DO jjsat = 1, knsat
     iksat(jjsat) = kidsat(jjsat)-6      ! F-8 first satellite
     IF (iksat(jjsat) < 1 .OR. iksat(jjsat) > jpdmsp) THEN
        kerr=9
        WRITE(nulout,*) 'ssmcf err 9               '
        RETURN
     ENDIF
  ENDDO
  !
  DO jsat = 1, jpdmsp
     IF(ifound < knsat)THEN           ! Only read if want more sats
        !
        IF(llieee) THEN
           READ(niu1) satid, ijpch, iilev
           print*,satid, ijpch, iilev
           IF(ijpch > jpch .OR. iilev /= ilev) THEN
              print*,satid,ijpch,jpch,iilev,ilev
              WRITE(nulout,*) 'SSMCF:Too many chans or levels differ' 
              kerr = 11
              RETURN
           ENDIF
        ELSE
           READ(niu1,104) head1,satid,head2
        ENDIF
        !
        IF(satid <= 0 .OR. satid > jpdmsp)THEN
           kerr = 9
           WRITE(nulout,*) 'SSMCF:bad satid ' 
           RETURN
        ENDIF
        !
        !..is this a satellite we want?
        llget = .FALSE.
        DO jjsat = 1 , knsat 
           IF (satid == iksat(jjsat))THEN
              llget     = .TRUE.
              msat      = insat  + jjsat            
              ifound    = ifound + 1
              ich(msat) = jpssmi              ! SSM/I 
              IF(satid == 1)ich(msat) = jptmi ! TMI
              IF(ich(msat) > jpch)THEN
                 kerr = 3
                 WRITE(nulout,*) 'ssmcf err 3               '
                 RETURN
              ENDIF
           ENDIF
        ENDDO
        !
        IF(llieee) THEN
           IF(llget) THEN
              IF(ijpch.NE.ich(msat)) THEN
                 kerr = 11
                 WRITE(nulout,*) 'ssmcf err 11              '
                 RETURN
              ENDIF
              READ(niu1) zpeedl, zpcon1, zpcon2, zhtsat(msat), nbias, nrttov
              READ(niu1) m, status(1:jpmax,msat), wvnum(1:jpmax,msat), &
                   tc1(1:jpmax,msat), tc2(1:jpmax,msat), gamma(1:jpmax,msat)
              READ(niu1) emc(:), mpol(1:jpmax,msat)
              READ(niu1) pref(:,msat), tref(:,msat), wref(:,msat), &
                   tozref(:,msat), ozref(:,msat)
              wref(:,msat)  = wref(:,msat)*1E+06*1.60771704  ! Kg/kg to ppmv 
              ozref(:,msat) = ozref(:,msat)*rcnv  !kg/kg-->ppmv               
              !
              READ(niu1)tmax(:,msat), tmin(:,msat), qmax(:,msat),  &
                   qmin(:,msat), ozmax(:,msat), ozmin(:,msat) 
              CALL allocfm(msat,jplev,jpmax,jpcofm)
              CALL allocfw(msat,jplev,jpmax,jpcofw)
              CALL allocfo(msat,jplev,jpmax,jpcofo)
              READ(niu1) (cf(msat)%m(:,1:jpmax,ji), ji=1,jpcofm)
              READ(niu1) (cf(msat)%w(:,1:jpmax,ji), ji=1,jpcofw)
              READ(niu1) (cf(msat)%o(:,1:jpmax,ji), ji=1,jpcofo)
              IF ( nrttov < 4 ) THEN
                 kerr = 4
                 WRITE(nulout,*) 'old ssmcf coefficient file!'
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
           ENDIF
        ELSE
           READ(niu1,105) header, numhd, numdt, header1, nbias, header2, &
                nrttov, header3, iilev, header4, ijpch, header5
           IF ( nrttov < 4 ) THEN
              kerr = 4
              WRITE(nulout,*) 'old ssmcf coefficient file!'
              RETURN
           ENDIF
           IF(llget)THEN
              IF(ijpch /= ich(msat) .OR. iilev /= ilev) THEN
                 kerr = 11
                 WRITE(nulout,*) 'ssmcf err 11           '
                 RETURN
              ENDIF
           ENDIF
           !     
           DO i= 1, numhd
              READ(niu1,*)
           ENDDO
           IF(llget) THEN
              READ(niu1,*) zpeedl, zpcon1, zpcon2, zhtsat(msat)
           ELSE
              READ(niu1,*)
           ENDIF
           READ(niu1,*)
           READ(niu1,*)
           !
           DO jch = 1, ijpch
              IF(llget) THEN
                 READ(niu1,415) m, status(jch,msat), wvnum(jch,msat), &
                      tc1(jch,msat), tc2(jch,msat), gamma(jch,msat)
              ELSE
                 READ(niu1,*)
              ENDIF
           ENDDO
           !          
           DO irec = 1, 4
              READ(niu1,*)
           ENDDO
           !....Read microwave surface emissivity model coeffs...
           IF(llget) THEN
              DO irec = 1, 35
                 READ(niu1,*)(emc((irec-1)*4+i),i=1,4)
              ENDDO
              READ(niu1,*)
              IF(satid > 1)THEN
                 READ(niu1,*)(mpol(i,msat),i=1,jpssmi)
              ELSE
                 READ(niu1,*)(mpol(i,msat),i=1,jptmi)
              ENDIF
           ELSE
              DO irec = 1 , 37
                 READ(niu1,*)
              ENDDO
           ENDIF
           READ(niu1,*)
           !....Read reference profile........................
           READ(niu1,*)
           DO i = 1, ilev
              IF(llget) THEN
                 READ(niu1,515) pref(i,msat), tref(i,msat),   &
                      wref(i,msat), tozref(i,msat), ozref(i,msat)
                 wref(i,msat)  = wref(i,msat)*1E+06*1.60771704  ! Kg/kg to ppmv  
                 ozref(i,msat) = ozref(i,msat)*rcnv  !kg/kg-->ppmv               
              ELSE
                 READ(niu1,*)
              ENDIF
           ENDDO
           !....Now read RT limits ............................
           READ(niu1,*)
           DO i = 1 , ilev  
              IF(llget) THEN
                 READ(niu1,915) pp,               &
                      tmax(i,msat), tmin(i,msat), &
                      qmax(i,msat), qmin(i,msat), &
                      ozmax(i,msat),ozmin(i,msat) 
              ELSE
                 READ(niu1,*)
              ENDIF
           ENDDO
           !...Now read transmittance coefficients............
           READ(niu1,*)
           IF(llget) THEN
             CALL ALLOCFM(MSAT,ilev,ijpch,jpcofm)
           ENDIF
           DO jk = 1, ijpch
              DO jj = 1, ilev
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
           DO jk = 1, ijpch
              DO jj = 1, ilev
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
           IF(llget) THEN
             CALL allocfo(msat,ilev,ijpch,jpcofo)
           ENDIF
           DO jk = 1, ijpch
              DO jj = 1, ilev
                 IF(llget) THEN
                    DO ji = 1 , jpcofo
                       cf(msat)%o(jj,jk,ji) = 0.0   ! NO OZONE FOR DMSP
                    ENDDO
                 ENDIF
              ENDDO
           ENDDO
        ENDIF
        !
     ENDIF
  ENDDO
  !
105 FORMAT(A1,I1,1X,I4,1X,A5,I2,A7,I1,A6,I2,A7,I2,A40)
215 FORMAT(F13.1,1x,E13.7,1x,F8.6,1x,F5.1)
104 FORMAT(A6,I2,5x,A7)
315 FORMAT(f10.8,1x,f10.8,1x,f10.8,1x,f10.8)
415 FORMAT(I2,1x,I1,1x,E18.10,1x,E18.10,1x,E18.10,1x,E18.10)
515 FORMAT(F7.2,1X,F7.3,1X,E12.6,1X,F7.3,1X,E12.6) 
615 FORMAT(5(1x,E15.8))
915 FORMAT(3(1X,F7.2),4(1X,E10.4)) 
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
  WRITE(nulout,*) ' ssmcf coefficient file ok !'
  RETURN
END SUBROUTINE SSMCF
