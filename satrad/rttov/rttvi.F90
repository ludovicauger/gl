!+ Initialize fast radiative transfer model.
!
SUBROUTINE RTTVI(                                          &
     kerr, kppf, kpnsat, kplev, kpch, kpchus,              &
     kpnav, kpnsav, kpnssv, kpncv,                         &
     nseries, nsatid, nsubtype,                            &
     kseries, ksatid, ksubtype, jptseries_used,            &
     jptsatid_used, jptsubtype_used,                       &
     preslev, otmin, otmax, oqmin, oqmax, oozmin, oozmax,  &
     ivch, kiu1)
#include "tsmbkind.h" 
!
! Description:
! Initialisation for tovs rt routine, rttov.
! to be called before first call to rttov.
! allows ifs arrays to be allocated correct size.
!
! Method
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date        Comment
! -------   ----        -------
!        13/8/92.  For version 2. input sat ids required and
!                  store only data for these.
!        11/7/96   Modified to include meteosat & goes
!        9/12/96   Water vapour transmittance extended to level 1
!        6/12/97   Rose Munro - Modified for multiple satellite series,
!        6/12/97   Rose Munro - Modified for multiple satellite series,
!                            id's and subtypes
!        18/3/98   Roger Saunders - Modified to generalise no. of levels
!        18/8/98   Roger Saunders - Added key array sizes to output
!        06/4/99   Roger Saunders - Added ssm/i
!        01/12/99  Roger Saunders - Added variable unit number KIU1
!        04/01/00  Roger Saunders - Added AVHRRCF+GOESIMCF
!        01/05/2000     F90 code 
!        10/08/2000  P. Brunel    - Added GOESSNDCF
!
! Code Description:
!   Language:          Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!
! Declarations:
! Modules used:

  USE YOMLUN2, ONLY : NULOUT

  USE CPARAM , ONLY : &
  ! Imported Paramters:
  jplev  ,&     ! No. of pressure levels
  jpnsat ,&     ! Total max sats to be used
  jppf   ,&     ! Max no. profiles
  jpch   ,&     ! Max. no. of tovs channels
  jpchus ,&     ! Max. no. of channels used tovs
  jpcofm ,&     ! Mixed gas coeffs
  jpcofw ,&     ! Water vapour coeffs
  jpcofo ,&     ! Ozone coeffs
  jpnav  ,&     ! No. of profile variables
  jpnsav ,&     ! No. of surface air variables
  jpnssv ,&     ! No. of skin variables
  jpncv  ,&     ! No. of cloud variables
  rcnv   ,&     ! kg/kg--> ppmv
  ! Imported Scalar Variables with intent (in):
  niu1          ! Unit for rt files 

  USE PRFCON , ONLY : &
  ! Imported Scalar Variables with intent (in):
  wmin    ,&     ! Min water vapour specific humidity; in g/kg
  nlevw   ,&    ! Upper level for water vapour transmittance 
                ! calculation (assumed transmittance=1. above this).
  ozmin1  ,&    ! Minimum ozone value in ppmv set in rttvi
  ! Imported Array Variables with intent (in):
  xpres   ,&    ! Standard pressure levels for transmittance
                ! (and, currently, radiative transfer)
                ! calculation; from top down; in mb=hpa.
  xpres2  ,&    ! XPRES**2; in mb^2.
  dpres   ,&    ! Intervals between standard pressure levels in mb.
  advsnd

  USE PRFLIM , ONLY : &
  ! Imported Array Variables with intent (in):
  tmax  ,&      ! Maximum temperature limit  (K)
  tmin  ,&      ! Minimum temperature limit  (K)
  qmax  ,&      ! Maximum specific humidity limit (g/kg)
  qmin  ,&      ! Minimum specific humidity limit (g/kg)
  ozmax ,&      ! Maximum ozone limit (ppmv)
  ozmin         ! Minimum ozone limit (ppmv)

  USE PRFREF , ONLY : &
  ! Imported Array Variables with intent (in):
  pref          ! Reference pressure profile in hPa
  USE EMISMW , ONLY : &
  mpol              ! Polarisation of each channel

  USE TAUCFN, ONLY : cfm, cfw, cfo
 
  IMPLICIT NONE
  ! Subroutine arguments
  ! scalar arguments with intent(in):
  INTEGER_M, INTENT(in) :: kiu1    ! optional unit number to read rt_coef.... files.
  INTEGER_M, INTENT(in) :: nseries ! number of satellite series requested
  INTEGER_M, INTENT(in) :: jptseries_used  !maximum number of series
  INTEGER_M, INTENT(in) :: jptsatid_used   !maximum number of satellites per series
  INTEGER_M, INTENT(in) :: jptsubtype_used !maximum number of subtypes for each series

  ! Array  arguments with intent(in):
  INTEGER_M, INTENT(in) :: kseries(jptseries_used) ! requested series
  ! ............. for each series
  INTEGER_M, INTENT(in) :: nsatid(jptseries_used)                   ! number of sat. id's
  INTEGER_M, INTENT(in) :: nsubtype(jptseries_used)                 ! number of subtypes
  INTEGER_M, INTENT(in) :: ksatid(jptseries_used,jptsatid_used)     ! requested satid's 
  INTEGER_M, INTENT(in) :: ksubtype(jptseries_used,jptsubtype_used) ! required subtypes 
                                                 ! ........ not used
  ! Scalar arguments with intent(out):
  INTEGER_M, INTENT(out) :: kerr   ! error flag, returns kerr /= 0 if error
  INTEGER_M, INTENT(out) :: kppf   ! max no. profiles processed in parallel
  INTEGER_M, INTENT(out) :: kpnsat ! max no. of satellites
  INTEGER_M, INTENT(out) :: kplev  ! no of rt levels
  INTEGER_M, INTENT(out) :: kpch   ! max no. of channels  
  INTEGER_M, INTENT(out) :: kpchus ! max no. of channels used 
  INTEGER_M, INTENT(out) :: kpnav  ! max no of profile variables 
  INTEGER_M, INTENT(out) :: kpnsav ! max no of surface variables 
  INTEGER_M, INTENT(out) :: kpnssv ! max no of skin variables 
  INTEGER_M, INTENT(out) :: kpncv  ! max no of cloud variables 

  ! Array  arguments with intent(out):
  REAL_B, INTENT(out) ::    preslev(jplev)     ! 43 pressure levels for rttov
  REAL_B, INTENT(out) ::    otmin(jplev)       ! min temp array
  REAL_B, INTENT(out) ::    otmax(jplev)       ! max temp array
  REAL_B, INTENT(out) ::    oqmin(jplev)       ! min q array
  REAL_B, INTENT(out) ::    oqmax(jplev)       ! max q array
  REAL_B, INTENT(out) ::    oozmin(jplev)      ! min ozone array
  REAL_B, INTENT(out) ::    oozmax(jplev)      ! max ozone array
  INTEGER_M, INTENT(out) :: ivch(jpch,jpnsat)  ! array per sat. of valid channel numbers
  !
  ! Local scalars:
  INTEGER_M :: iseries
  INTEGER_M :: isubtype
  INTEGER_M :: no_id
  INTEGER_M :: iplev
  INTEGER_M :: isat
  INTEGER_M :: msat
  INTEGER_M :: j
  INTEGER_M :: jl
  INTEGER_M :: ref_ind
  INTEGER_M :: ilevw  = 1
  REAL_B    :: zwmin  = 0.002       ! min stratospheric mixing ratio in g/kg
  REAL_B    :: zozmin = 0.001       ! min ozone mixing ratio in ppmv
!- End of header ------------------------------------------------------
      
  !
  !     -----------------------------------------------------------------
  !*         1.   Set up profile constants.
  !               --- -- ------- ---------
  !
        write(nulout,*) 'rttvi: start'
  advsnd    = .FALSE.
  ivch(:,:) = 0 
  kerr   = 0
  kppf   = jppf
  kpnsat = jpnsat
  kplev  = jplev
  kpch   = jpch
  kpchus = jpchus
  kpnav  = jpnav
  kpnsav = jpnsav
  kpnssv = jpnssv
  kpncv  = jpncv
  iplev  = jplev
  !
  CALL sucomtovs
  !
  IF (kiu1.GT.0) niu1 = kiu1               ! Allow variable unit numbers
  !      
  !*         1.   Set up data for all satellites.
  !               --- -- ---- --- --- ----------
  !
  !     1.1 Set up Sat ids FOR TOVS/METEOSAT/GOES
  !
  no_id = 0
  DO iseries = 1, nseries
     IF (kseries(iseries) == 1) THEN
        no_id = no_id + nsatid(iseries)
     ELSE
        no_id = no_id + nsatid(iseries) * nsubtype(iseries)
     END IF
  END DO
  
  IF (no_id > jpnsat) THEN
     kerr=11
     RETURN
  END IF
  !
  !*    1.2  Set up transmittance coefficients arrays
  !

  IF (.NOT.ALLOCATED(cfm)) ALLOCATE(cfm(jplev,jpch,jpnsat,jpcofm))
  IF (.NOT.ALLOCATED(cfw)) ALLOCATE(cfw(jplev,jpch,jpnsat,jpcofw))
  IF (.NOT.ALLOCATED(cfo)) ALLOCATE(cfo(jplev,jpch,jpnsat,jpcofo))

  !
  !*    1.3  Set up satellite-specific data for tovs/meteosat/goes/airs
  !
  msat = 0
  ref_ind = 0
  mpol(:,:) = 0
  DO iseries = 1, nseries
     DO isubtype = 1, nsubtype(iseries)
        write(nulout,*) 'rttvi case',iseries,kseries(iseries)
        SELECT CASE(kseries(iseries))
        CASE(1)
           IF (isubtype == 1)  &
                CALL tovcf(kerr, msat, ksatid(iseries,1:nsatid(iseries)), &
                nsatid(iseries), ivch) ! tovs
           ref_ind = msat
        CASE(2)
           CALL ssmcf(kerr, msat, ksatid(iseries,1:nsatid(iseries)), &
                nsatid(iseries), ivch) ! ssm/i
           IF (ref_ind == 0) ref_ind = msat
        CASE(3)
           CALL eumcf(kerr, msat, ksatid(iseries,1:nsatid(iseries)), &
                nsatid(iseries),ivch)  ! meto
           IF (ref_ind == 0) ref_ind = msat
        CASE(4)
           CALL goesimcf(kerr, msat, ksatid(iseries,1:nsatid(iseries)), &
                nsatid(iseries), ivch)  ! goes imager
           IF (ref_ind == 0) ref_ind = msat
        CASE(5)
           CALL avhrrcf(kerr, msat, ksatid(iseries,1:nsatid(iseries)), &
                nsatid(iseries), ivch)  ! avhrr
           IF (ref_ind == 0) ref_ind = msat
        CASE(6)
           CALL airscf(kerr, msat, ksatid(iseries,1:nsatid(iseries)), &
                nsatid(iseries), ivch)  ! airs sounder
           advsnd=.TRUE.
           IF (ref_ind == 0) ref_ind = msat
        CASE(7)
           CALL goessndcf(kerr, msat, ksatid(iseries,1:nsatid(iseries)), &
                nsatid(iseries), ivch)  ! goes sounder
           IF (ref_ind == 0) ref_ind = msat
        END SELECT
     END DO
  END DO
  !
  !     -----------------------------------------------------------------
  !
  !*         2.1  Set up pressure level constants and limits and output
  !               array for ifs
  !
  IF (ref_ind == 0) THEN
     IF (( nseries == 1 ) .AND. (( kseries(1) == 2 ).OR.( kseries(1) == 6 ))) THEN
        RETURN
     ELSE       
        kerr = 12
        write(nulout,*) 'rttvi: reference profiles index zero'
        RETURN
     ENDIF
  ENDIF
  !
  DO j=1,iplev
     xpres(j)   = pref(j,ref_ind)
     xpres2(j)  = xpres(j)*xpres(j)
     preslev(j) = pref(j,ref_ind)*100.
     otmin(j)   = tmin(j,ref_ind)
     otmax(j)   = tmax(j,ref_ind)
     oqmin(j)   = qmin(j,ref_ind)
     oqmax(j)   = qmax(j,ref_ind)
     oozmin(j)  = ozmin(j,ref_ind)
     oozmax(j)  = ozmax(j,ref_ind)
  END DO
  dpres(1)=xpres(1)
  DO j=2,iplev
     dpres(j)=xpres(j)-xpres(j-1)
  END DO
  !
  !*         2.2  Set up upper level humidity/ozone constants
  !
  wmin   = zwmin               ! min stratospheric value
  ozmin1 = zozmin              ! min ozone mixing ratio
  nlevw  = ilevw               ! top level for wv transmittance calc
  !
  !*         2.3 Convert profile limits 
  !
  DO isat = 1 , msat
     DO jl = 1 , jplev
        qmax(jl,isat)  = qmax(jl,isat)*1E+06*1.60771704 !convert to ppmv
        qmin(jl,isat)  = qmin(jl,isat)*1E+06*1.60771704 !convert to ppmv
        ozmax(jl,isat) = ozmax(jl,isat)*rcnv         ! convert to ppmv
        ozmin(jl,isat) = ozmin(jl,isat)*rcnv         ! convert to ppmv
     END DO
  END DO
  !        
  !     -----------------------------------------------------------------
  !
  RETURN
END SUBROUTINE RTTVI
 
