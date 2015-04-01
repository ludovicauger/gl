SUBROUTINE CMEM_SETUP(cmem_var,zangle,kproma)
! Purpose
! -------
!   Initialize CMEM model for computing microwave emission of the surface 

! Interface
! ---------
!   none

! Method
! ------
! First check if used online or offline
! Define defalut values
! Read Namelists
! Check option consitency
! Define runing options and output filename CNAMEID
!
! Externals
! ---------

! Reference
! ---------

! Author
! ------
!  November 2006  T. Holmes
!  September 2007 P. de Rosnay 
!  January 2008   P. de Rosnay
!  January 2009   P. de Rosnay (Grib API as default option)
!  February 2010  J. Munoz Sabater (IFS interface)
!  August   2010  J. Munoz Sabater
!  Septem   2012  J. Munoz Sabater --> bug fix for incidence angle
!---------------------------------------------------------------------------
! IFS
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMLUN   , ONLY : NULOUT, NULNAM
! CMEM
USE YOMCMEMPAR
USE YOMCMEMTYPES
USE YOMSMOS, ONLY : YD_SMOS_CMEM 

IMPLICIT NONE

TYPE(cmem_fields), INTENT(INOUT) :: cmem_var
INTEGER(KIND = JPIM), INTENT(IN) :: kproma
REAL(KIND = JPRB)   , INTENT(IN), DIMENSION(kproma)   :: zangle


INTEGER(KIND = JPIM) :: JJ
INTEGER(KIND = JPIM) :: N

! Local variables
! Atmosphere
  REAL(KIND=JPRB) :: t_sky
  REAL(KIND=JPRB) :: rw
! Vegetation
  REAL(KIND=JPRB) :: sal_vw
  REAL(KIND=JPRB) :: a_geoL (2)
  REAL(KIND=JPRB) :: a_geoH (2)
! Soil
  REAL(KIND=JPRB) :: z1
  REAL(KIND=JPRB) :: z2
  REAL(KIND=JPRB) :: z3  
  REAL(KIND=JPRB) :: sal_soil
  REAL(KIND=JPRB) :: sal_sea
  REAL(KIND=JPRB) :: w0 
  REAL(KIND=JPRB) :: bw
  REAL(KIND=JPRB) :: rho_s
  REAL(KIND=JPRB) :: bh
  REAL(KIND=JPRB) :: eps_winf
  REAL(KIND=JPRB) :: eps_0
  REAL(KIND=JPRB) :: eps0
  COMPLEX(KIND=JPRB) :: ea
  COMPLEX(KIND=JPRB) :: er
  COMPLEX(KIND=JPRB) :: ef
! General
  REAL(KIND = JPRB),POINTER :: ftheta(:)
  REAL(KIND = JPRB),POINTER :: fcostheta(:)
  REAL(KIND = JPRB),POINTER :: fsintheta(:)


#include "abor_cmem.h"

!--------------------------------------------------------------------------
! 0.0 Define local variables:
!----------------------------
! Atmosphere
        t_sky = cmem_var % atmos % t_sky
           rw = cmem_var % atmos % rw
! Vegetation
       sal_vw = cmem_var % veget % sal_vw
   a_geoL (:) = cmem_var % veget % a_geoL (:)
   a_geoH (:) = cmem_var % veget % a_geoH (:)
! Soil
           z1 = cmem_var % soils % z1
           z2 = cmem_var % soils % z2
           z3 = cmem_var % soils % z3 
     sal_soil = cmem_var % soils % sal_soil  
      sal_sea = cmem_var % soils % sal_sea
           w0 = cmem_var % soils % w0
           bw = cmem_var % soils % bw
        rho_s = cmem_var % soils % rho_s
         eps0 = cmem_var % soils % eps0
           bh = cmem_var % soils % bh
     eps_winf = cmem_var % soils % eps_winf
        eps_0 = cmem_var % soils % eps_0
           ea = cmem_var % soils % ea
           er = cmem_var % soils % er
           ef = cmem_var % soils % ef

!--------------------------------------------------
!  0.1 Define local variables
!--------------------------------------------------
! General
          ftheta => cmem_var % ftheta 
       fcostheta => cmem_var % fcostheta 
       fsintheta => cmem_var % fsintheta 
!              JJ =  cmem_var % JJ

!---------------------------------------------------------------------------
! 1.0 Offline mode: if CMEM is not used in the ECMWF IFS, then initialize unit numbers:
!---------------------------------------------------------------------------

!Default run definition:
LOFFCMEM = .False.       ! Offline
LOFIELDEXP = .False.     ! Grid simulation
LOMASK_AUTO = .False.    ! Mask points with non physical inputs
LOMASK_OCEAN = .False.   ! Mask Ocean
LGPRINT = .False.        ! No debug info
JPHISTLEV = 1_JPIM       ! Basic output (TBH, TBH, TEFF)
CFINOUT = 'IFS'          ! Default Input/output is GribAPI
! **********************************************************************

!----------------------------
! 2.0 Default *SETUP* parameters
!----------------------------

CIDIEL  = yd_smos_cmem % CIDIEL 
CITEFF  = yd_smos_cmem % CITEFF
CISMR   = yd_smos_cmem % CISMR
CIRGHR  = yd_smos_cmem % CIRGHR
CIVEG   = yd_smos_cmem % CIVEG
CIATM   = yd_smos_cmem % CIATM
CITVEG  = yd_smos_cmem % CITVEG
CIDVEG  = yd_smos_cmem % CIDVEG
CITDIEL = yd_smos_cmem % CITDIEL


! Summarizes default options: 

CNAMEID = CIDIEL(1:2)//CITEFF(1:2)//CISMR(1:2)//CIRGHR(1:2)//CIVEG(1:2)//CIATM(1:2)//CITVEG(1:2)//CIDVEG(1:2)
!WRITE(0,*)  'CMEM options after namelist: ', CNAMEID

! Define dimension space
  N = kproma
!

! 2.2 Default radiometrique configuration (NAMRAD):
DO JJ = 1,N
  ftheta(JJ) = zangle(JJ)
END DO

!IF (zangle(1)>30.0 .AND. zangle(1)<31.0 ) THEN
!  WRITE(0,*) 'within setup: ftheta(1), zangle(1),JJ=',ftheta, zangle
!ENDIF

! 2.3 Define the soil input soil layer depth (NAMLEV):

nlay_soil = 1_JPIM  ! number of soil layer for radiometric model
! TESSEL
z1 = 0.07_JPRB        ! input soil layers depths
z2 = 0.21_JPRB
z3 = 0.72_JPRB
! ORCHIDEE
!z1 = 0.02151_JPRB
!z2 = 0.1642_JPRB
!z3 = 1.314_JPRB
!NFCASCMAX = 2000000 ! max size of ascii input can be changed

! Default number of levels in soil and atm (for CIDATM= 'Liebe')
nobs_atm = 60.0_JPRB


! ----------------
! 3.0 read namelist
! ----------------

! 3.1 check namelist option exist
! -------------------------------

IF (CIDIEL/= 'Wang'.AND.CIDIEL/= 'Dobson'.AND.CIDIEL/= 'Mironov') & 
  & CALL ABOR_CMEM('Wrong CIDIEL choice. Choose Wang, Dobson or Mironov.')
IF (CITEFF/= 'Tsoil'.AND.CITEFF/= 'Choudhury'.AND.CITEFF/= 'Wigneron'.AND.CITEFF/= 'Holmes') &
  & CALL ABOR_CMEM('Wrong CITEFF choice.')
IF (CISMR/= 'Fresnel'.AND.CISMR/= 'Wilheit') &
  & CALL ABOR_CMEM('Wrong CISMR choice. Choose Fresnel or Wilheit.')
IF(CIRGHR/= 'No'.AND.CIRGHR/= 'Choudhury'.AND.CIRGHR/= 'Wsimple'.AND.CIRGHR/= 'Wegmueller' & 
     & .AND. CIRGHR/= 'Wtexture' .AND. CIRGHR/= 'Wigneron') &
     &   CALL ABOR_CMEM('Wrong CIRGHR choice.')
IF(CIVEG/= 'No'.AND.CIVEG/= 'Kirdyashev'.AND.CIVEG/= 'Wegmueller'.AND.CIVEG/= 'Wigneron'&
     & .AND.CIVEG/= 'Jackson') CALL ABOR_CMEM('Wrong CIVEG choice.')
IF(CIATM/= 'No'.AND.CIATM/= 'Pellarin'.AND.CIATM/= 'Liebe'.AND.CIATM/= 'Ulaby') &
  & CALL ABOR_CMEM('Wrong CIATM choice.')
IF(CITDIEL/= 'Teff'.AND.CITDIEL/= 'Tsurf') &
  & CALL ABOR_CMEM('Wrong CITDIEL choice. Choose Teff or Tsurf')
IF (CIDVEG /= 'Tessel'.AND.CIDVEG /= 'Ecoclimap') & 
  & CALL ABOR_CMEM('Wrong CIDVEG choice. Choose Tessel or Ecoclimap.')
IF(CITVEG/= 'Tsurf'.AND.CITVEG/= 'Tair'.AND.CITVEG/= 'Tir') &
  & CALL ABOR_CMEM('Wrong CITVEG choice. Choose Tsurf, Tair or Tr')

IF(CFINOUT/= 'gribapi'.AND.CFINOUT/= 'netcdf'.AND.CFINOUT/= 'ascii'.AND.CFINOUT/= 'IFS') &
  & CALL ABOR_CMEM('Wrong CFINOUT choice.  Choose gribapi, netcdf, ascii or IFS')

!-------------------------------------
! 4 Set Constants, and make conversions
!-------------------------------------

 PPG = 9.81_JPRB                                ! Gravity constant m/s2
 C = 2.998E8_JPRB                               ! Light speed
 tfreeze = 273.15_JPRB                          !
 rhowat = 1000._JPRB  
 pi = acos(-1._JPRB)
 f = fghz * 1E9_JPRB
 omega = 2._JPRB * pi * f
 lam = c / f           
 k = 2._JPRB * pi / lam    
 lamcm = lam * 100._JPRB 
 kcm = k / 100._JPRB 
DO JJ = 1,N
 fcostheta(JJ) = cos(ftheta(JJ)*pi/180._JPRB)
 fsintheta(JJ) = sin(ftheta(JJ)*pi/180._JPRB)
END DO

! Set atmospheric constants 
t_sky = 2.7_JPRB
rw = 461.51_JPRB

! Set vegetation constants 
sal_vw = 6.0_JPRB

a_geoL(:) = (/0.33,0.33/)
a_geoH(:) = (/0.66,0.66/)

! Set soil constants
! CMEM conv   rho_s = 2.664_JPRB
rho_s = 2.66_JPRB

sal_soil = 0._JPRB
sal_sea = 32.5_JPRB
ip_rgh_surf = 2.2_JPRB 
!ip_rgh_surf = 0.2_JPRB

w0 = 0.41_JPRB  
bw = 0.35_JPRB  


eps0 = 0.08_JPRB
bh = 0.87_JPRB
eps_winf  = 4.9_JPRB
eps_0 = 8.854e-12_JPRB
ea = (1.0, 0.0)
er = (5.5, 0.2)  
ef = (5.0, 0.5)

! Derived soil parameters
  ! ip_Q : Cross polarization parameter:

  ip_Q = 0.35_JPRB * (1.0_JPRB - exp(-0.6_JPRB * ip_rgh_surf**2._JPRB * fghz))
  IF ( fghz < 2._JPRB ) ip_Q=0._JPRB   ! Q is assumed zero at low frequency



!-----------------------------------
! 5.0 Check consistency between options
!-----------------------------------

SELECT CASE (CITEFF)
  CASE ( 'Choudhury' ) 
    IF ( fghz<2.5 ) THEN
!      WRITE(NULOUT,*) '*WARNING* Choudhury model neglects the strong soil moisture'
!      WRITE(NULOUT,*) '          effect on sensing depth at Frequencies below 2.5 GHZ'
    ENDIF
  CASE ( 'Wigneron','Holmes' ) 
    IF ( fghz>2.5 ) THEN
!      WRITE(NULOUT,*) '*WARNING* Effective temperature model calibrated for L-band Frequencies'
!      WRITE(NULOUT,*) '          CITEFF set to Choudhury'
      CITEFF = 'Choudhury'
    ENDIF
ENDSELECT

IF ((CIDIEL == 'Wang' .AND. fghz > 11.) .OR. (CIDIEL == 'Dobson' .AND. fghz > 20.)) THEN
!  WRITE(NULOUT,*) '*WARNING* Dielectric model not validated'
ENDIF

SELECT CASE (CISMR)
  CASE ( 'Fresnel' ) 
    IF ( nlay_soil /= 1_JPIM) THEN
      nlay_soil = 1_JPIM
!      WRITE(NULOUT,*) '*WARNING* Fresnel model uses only one soil layer :'
!      WRITE(NULOUT,*) '          nlay_soil set to 1'
    ENDIF
  CASE ( 'Wilheit' ) 
    IF ( nlay_soil < 2_JPIM ) THEN
      nlay_soil = 10_JPIM 
!      WRITE(NULOUT,*) '*WARNING* Wilheit model requires more than one soil layer :'
!      WRITE(NULOUT,*) '          nlay_soil set to default value of 10'
    ENDIF
!      WRITE(NULOUT,*) 'Wilheit model, number of layers is:' , nlay_soil 
    CITEFF = 'Tsoil'  ! wilhiet model calculats own Tef
    CITDIEL = 'Tsurf' ! wilhiet model calculats dielectric constant per soillayer
ENDSELECT

IF ((CIRGHR == 'Wsimple' .OR. CIRGHR == 'Wtexture' .OR. CIRGHR == 'Wigneron' ) .AND. fghz >= 2. ) THEN
!  WRITE(NULOUT,*) '*WARNING* Roughness model not valid'
  IF (fghz>10.) THEN 
!    WRITE(NULOUT,*) '          changed to Wegmueller'
    CIRGHR = 'Wegmueller'
  ELSE
!    WRITE(NULOUT,*) '          changed to Choudhury'
    CIRGHR = 'Choudhury'
  ENDIF    
ELSEIF (CIRGHR == 'Wegmueller' .AND. ftheta(1) >= 70. ) THEN
!ELSEIF (CIRGHR == 'Wegmueller' .AND. theta >= 70. ) THEN
  WRITE(0,*) 'CMEM_SETUP: CIRGHR == Wegmueller AND theta >= 70 ***************'
  !CALL ABOR_CMEM('CMEM_SETUP: CIRGHR == Wegmueller AND theta >= 70 ')
ENDIF

IF ((CIVEG == 'Kirdyashev' .AND. fghz > 7.5) .OR. (CIVEG == 'Wigneron' .AND. fghz > 11.)) THEN
!  WRITE(NULOUT,*) '*WARNING* Vegetation model not valid'
!  WRITE(NULOUT,*) '          changed to Wegmueller'
  CIVEG = 'Wegmueller'
ELSEIF (CIVEG == 'Wigneron' .AND. fghz > 2.5 ) THEN
!  WRITE(NULOUT,*) '*WARNING* Vegetation b-parameter is for L-band'
ENDIF

IF (CIATM == 'Pellarin' .AND. fghz >= 10. ) THEN
!  WRITE(NULOUT,*) '*WARNING* Atmospheric model is only valid for freqeuncies below 10GHz'
!  WRITE(NULOUT,*) '          CIATM set to Ulaby'
  CIATM = 'Ulaby'
ENDIF

!IF ( LOFIELDEXP .eqv. .True. .AND. CFINOUT /= 'ascii') CALL ABOR_CMEM('Stop: ascii format required for field experiments')


!---------------------------
! 6 Retained run configuration 
!---------------------------


CNAMEID = CIDIEL(1:2)//CITEFF(1:2)//CISMR(1:2)//CIRGHR(1:2)//CIVEG(1:2)//CIATM(1:2)//CITVEG(1:2)//CIDVEG(1:2)

!WRITE(NULOUT,*)  'Runing options: ', CNAMEID

!--------------------------------------------------------------------------
! 7.0 Return local value to structure-type:
!----------------------------
! Atmosphere
  cmem_var % atmos % t_sky = t_sky
  cmem_var % atmos % rw    = rw 
! Vegetation
  cmem_var % veget % sal_vw     = sal_vw
  cmem_var % veget % a_geoL (:) = a_geoL (:)
  cmem_var % veget % a_geoH (:) = a_geoH (:)
! Soil
  cmem_var % soils % z1       = z1
  cmem_var % soils % z2       = z2
  cmem_var % soils % z3       = z3
  cmem_var % soils % sal_soil = sal_soil  
  cmem_var % soils % sal_sea  = sal_sea
  cmem_var % soils % w0       = w0
  cmem_var % soils % bw       = bw
  cmem_var % soils % rho_s    = rho_s
  cmem_var % soils % eps0     = eps0
  cmem_var % soils % bh       = bh
  cmem_var % soils % eps_winf = eps_winf
  cmem_var % soils % eps_0    = eps_0
  cmem_var % soils % ea       = ea
  cmem_var % soils % er       = er
  cmem_var % soils % ef       = ef

!  cmem_var % JJ = JJ

   
!WRITE(0,*) ' I get to the end of cmem_setup and JJ=',JJ

END SUBROUTINE CMEM_SETUP
