!+ Initialise satellite-dependent data for Meteosat.
!
SUBROUTINE EUMCF (kerr, msat, kidsat, knsat, ivch)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
! Description:
! To initialise satellite-dependent data and coefficients
! for rttov routines for all Meteosat satellites.
!
!
! Method:
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date        Comment
! -------   ----        -------
! 1         01/05/2000  Original code.
! 2         27/11/2002  Adaption for coefficent file including
!                       early MET satellites 1-4 (and 5-7)
! Code Description:
!   Language:          Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!
! Declarations:
! Modules used:
  USE cparam , ONLY : &
  ! imported paramters:
  jpnoaa ,&     ! Max no. of sats in coef file
  jpnsat ,&     ! total max sats to be used
  jplev  ,&     ! no. of pressure levels
  jpch   ,&     ! max. no. of tovs channels
  jpmet  ,&     ! Max. no. of meteosat satellites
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

  ! local arrays:
  INTEGER(KIND=JPIM) :: ich(jpnsat)
  INTEGER(KIND=JPIM) :: status(jpch,jpnsat)
  REAL(KIND=JPRB)  :: zhtsat(jpnsat) 

!- end of header ------------------------------------------------------

  !
  !*********************************************************************
  !  1.  read transmission coefficients,gammas,wavenumbers   etc
  !
  insat  = msat
  ilev   = jplev
  ifound = 0

  IF(knsat > jpmet)THEN        ! max of satellites allowed
     WRITE(nulout,*) 'eumcf:too many Meteosat sats ids max of ',jpmet
     kerr = 2
     RETURN
  ENDIF
  !
  filename = 'rt_coef_meteosat_newpred.dat' 
  WRITE(nulout,*) 'eumcf now reading ascii-file'
  OPEN(niu1,status='old',access='sequential', &
       form='formatted',file=TRIM(filename),iostat=ios)
  IF (ios /= 0) THEN
     kerr = 1
     WRITE(nulout,*) 'eumcf rt file open problem'
     RETURN
  ENDIF
  !
  !..put required sat ids in array 
  WRITE(NULOUT,*) '====>  EUMCF : Lecture du fichier rtcoef pour METEOSAT/MSG'
  WRITE(NULOUT,*) ' knsat:',knsat ,' jpmet: ',jpmet
  DO jjsat = 1, knsat
     IF (kidsat(jjsat) < 1 .OR. kidsat(jjsat) > (jpmet+1)) THEN
        kerr=9
        WRITE(NULOUT,*)'EUMCF: METEOSAT satid problem, kidsat',kidsat(jjsat)
        RETURN
     ENDIF
  ENDDO
!
  DO jsat=1,jpmet
     IF(ifound < knsat)THEN           ! Only read if want more sats
        !
        READ(niu1,104) head1,satid,head2
        WRITE(nulout,*) 'jsat: ',jsat,' satid: ',satid
        !
        IF(satid < 1 .OR. satid > (jpmet+1))THEN
           kerr = 9
           WRITE(nulout,*) 'eumcf:bad satid ', satid
           RETURN
        ENDIF
        !
        !..is this a satellite we want?
        llget = .FALSE.
        DO jjsat = 1 , knsat 
           IF (satid == kidsat(jjsat))THEN
              llget     = .TRUE.
              msat      = insat + jjsat  
              ifound    = ifound + 1
           ENDIF
        ENDDO
        !
        READ(niu1,105) header, numhd, numdt, header1, nbias, header2, &
             nrttov, header3, iilev, header4, ijpch, header5
        IF ( nrttov < 4 ) THEN
           kerr = 4
           WRITE(nulout,*) 'eumcf old coefficient file!'
           RETURN
        ENDIF
        IF(llget)THEN
           ich(msat) = ijpch
           IF((satid <= 7 .AND. ijpch > 2) .OR. iilev /= ilev) THEN
              kerr = 11
              WRITE(nulout,*) 'eumcf error 11             '
              RETURN
           ENDIF
        ENDIF
        !     
        DO i=1, numhd
           READ(niu1,*)
        ENDDO
        IF (llget) THEN
           READ(niu1,*) zpeedl, zpcon1, zpcon2, zhtsat(msat)
        ELSE
           READ(niu1,*)
        ENDIF
        READ(niu1,*)
        READ(niu1,*)
        !
        DO jch=1, ijpch
           IF (llget) THEN
              READ(niu1,415) m, status(jch,msat), wvnum(jch,msat),  &
                   tc1(jch,msat), tc2(jch,msat), gamma(jch,msat)
           ELSE
              READ(niu1,*)
           ENDIF
        ENDDO
        IF (NRTTOV.GT.5)THEN
           DO irec=1,3
              READ(niu1,*)
           ENDDO
           DO jch=1, ijpch
              IF (llget) THEN
                 READ(niu1,*) m, m , m,                      &
                      emcir(msat,jch,1), emcir(msat,jch,2),  &
                      emcir(msat,jch,3), emcir(msat,jch,4),  &
                      emcir(msat,jch,5)
              ELSE
                 READ(niu1,*)
              ENDIF
           ENDDO
        ENDIF
        !....read reference profile........................
        READ(niu1,*)
        DO i = 1, ilev
           IF(llget) THEN
              READ(niu1,515) pref(i,msat), tref(i,msat),      &
                   wref(i,msat), tozref(i,msat), ozref(i,msat)
              wref(i,msat)  = wref(i,msat)*1E+06*1.60771704  ! Kg/kg to ppmv 
              ozref(i,msat) = ozref(i,msat)*rcnv  !kg/kg-->ppmv               
           ELSE
              READ(niu1,*)
           ENDIF
        ENDDO
        !....Now read RT limits ............................
        READ(niu1,*)
        DO i = 1, ilev  
           IF(llget) THEN
              READ(niu1,915) pp,                 &
                   tmax(i,msat),  tmin(i,msat),  &
                   qmax(i,msat),  qmin(i,msat),  &
                   ozmax(i,msat), ozmin(i,msat) 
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
        READ(niu1,*)
        IF(llget) THEN
          CALL allocfo(msat,ilev,ijpch,jpcofo)
        ENDIF
        DO jk = 1, ijpch
           DO jj = 1, ilev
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
  ENDDO
  !
105   FORMAT(a1,i1,1x,i4,1x,a5,i2,a7,i1,a6,i2,a7,i2,a40)
215   FORMAT(f13.1,1x,e13.7,1x,f8.6,1x,f5.1)
104   FORMAT(a6,i2,5x,a7)
315   FORMAT(f10.8,1x,f10.8,1x,f10.8,1x,f10.8)
415   FORMAT(i2,1x,i1,1x,e18.10,1x,e18.10,1x,e18.10,1x,e18.10)
515   FORMAT(f7.2,1x,f7.3,1x,e12.6,1x,f7.3,1x,e12.6) 
615   FORMAT(5(1x,e15.8))
915   FORMAT(3(1x,f7.2),4(1x,e10.4)) 
  !
  !
  !**************************************************************************
  !*     compute all specific constants/coeffs   
  !**************************************************************************
  !     -----------------------------------------------------------------
  !
  !*         2.  Store planck function coefficients + valid channel ids.
  !
  DO jsat = insat + 1, insat + knsat
     mchus = 0
     DO jch = 1, ich(jsat)
        bcon1(jch,jsat) = zpcon1*wvnum(jch,jsat)**3
        bcon2(jch,jsat) = zpcon2*wvnum(jch,jsat)
        IF(status(jch,jsat).EQ.1)THEN
           mchus = mchus + 1
           ivch(mchus,jsat)=jch
        ENDIF
     END DO
  END DO
  !
  !
  !*         3.  Set up satellite geometry constants
  !              --- -- --------- -------- ----------
  DO jsat = insat + 1,insat + knsat
     htsat(jsat) = zhtsat(jsat)          ! satellite height
     ratoe(jsat) = (rearth+htsat(jsat))/rearth
  END DO
  !
  !     -----------------------------------------------------------------
  !
  CLOSE(niu1)
  msat = insat + ifound
  !
              WRITE(nulout,*) 'eumcf read coefficient file!'
  RETURN
END SUBROUTINE EUMCF
