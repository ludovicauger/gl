! Atmospheric models
!  1 : L-band, Pellarin
!  2 : Layered atmosphere, Liebe, 1989
!  3 : Ulaby
!===========================================================================

SUBROUTINE ATMPELLARIN (cmem_var)

! Purpose :
! -------
!   Calculate atmospheric opacity and up- and downwelling 
!   atmospheric radiation at L-band
!   For frequencies above 10 GHz, surface water vapor density should 
!      be accounted for
   
! Reference :
! ---------
!   Pellarin and Calvet, NOTE CNRM

! Author :
! ------
!   from lsmem

! Modifications :
! -------------
!   24-Sept-2006 Thomas Holmes, ECMWF
!   January 2008 Patricia de Rosnay, ECMWF
!   Febr 2010    Joaquin Munoz Sabater, ECMWF (IFS interface) 
!   Sept 2012    Joaquin Munoz Sabater, bug-fixed with inc.angle
! End Modifications

! Internal variables :
!  GOSSAT : ATMOSPHERIC LOSS FACTOR: GOSSAT = EXP( -tau_atm / fcostheta)
!  TAEQ : equivalent layer temperature [K]
!---------------------------------------------------------------------------

USE PARKIND1, ONLY : JPRB
USE YOMCMEMPAR, ONLY : LGPRINT,LOFIELDEXP
USE YOMCMEMTYPES
!USE YOMCMEMATM, ONLY : tair, Z,  t_sky, tau_atm, tb_ad, tb_au

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var
REAL(KIND=JPRB) :: GOSSAT, TAEQ
! Local variables (structure type) : ****************************************
   REAL(KIND = JPRB) :: tair
   REAL(KIND = JPRB) :: Z
   REAL(KIND = JPRB) :: t_sky
   REAL(KIND = JPRB) :: tau_atm
   REAL(KIND = JPRB) :: tb_ad
   REAL(KIND = JPRB) :: tb_au
   REAL(KIND = JPRB),POINTER :: fcostheta 

! 0.0 Define local variables and pointers:
!----------------------------
         tair = cmem_var % atmos % tair
            Z = cmem_var % atmos % Z
        t_sky = cmem_var % atmos % t_sky
      tau_atm = cmem_var % atmos % tau_atm
        tb_ad = cmem_var % atmos % tb_ad
        tb_au = cmem_var % atmos % tb_au
    fcostheta => cmem_var % fcostheta (cmem_var % JJ)
!---------------------------------------------------------------------------

! 1. Zenith atmospheric opacity

tau_atm = EXP( -3.926 - 0.2211 * Z - 0.00369 *tair)


! 2. Calculate up- and downward atmospheric radiation

GOSSAT = EXP(-tau_atm/ fcostheta )


TAEQ = EXP( 4.927 + 0.002195 * tair)

tb_ad = TAEQ*(1. - GOSSAT) + t_sky * GOSSAT


tb_au =  TAEQ*(1. - GOSSAT) 

SELECT CASE (LOFIELDEXP)

     CASE (.TRUE.)
      tb_au = 0.0
ENDSELECT

! Return local value to structure-type:
!----------------------------
  cmem_var % atmos % tair = tair
  cmem_var % atmos % Z = Z 
  cmem_var % atmos % t_sky = t_sky 
  cmem_var % atmos % tau_atm = tau_atm 
  cmem_var % atmos % tb_ad = tb_ad
  cmem_var % atmos % tb_au = tb_au 

END SUBROUTINE ATMPELLARIN

!===========================================================================

!SUBROUTINE ATMLIEBE (cmem_var)
!
!! Purpose :
!! -------
!!   Calculate atmospheric opacity and up- and downwelling atmospheric 
!!   radiation 
!   
!! Author :
!! ------
!!   from lsmem
!
!! Modifications :
!! -------------
!!   30-Aug-2006 Thomas Holmes   *ECMWF*
!! End Modifications
!
!! nlay : number of atmospheric layers
!!---------------------------------------------------------------------------
!
!USE PARKIND1, ONLY : JPIM, JPRB
!USE YOMCMEMPAR, ONLY : fghz , pi , fcostheta, nobs_atm , tfreeze, LGPRINT
!USE YOMCMEMTYPES
!!USE YOMCMEMATM  ! z_atm, p_atm, t_atm, rh_atm, t_sky, rw, twv, t02
!
!IMPLICIT NONE
!
!TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var
!
!! Local variables (structure type) : ****************************************
!   REAL(KIND = JPRB),POINTER :: z_atm (:)
!   REAL(KIND = JPRB),POINTER :: p_atm (:)
!   REAL(KIND = JPRB),POINTER :: t_atm (:)
!   REAL(KIND = JPRB),POINTER :: rh_atm (:)
!   REAL(KIND = JPRB) :: t_sky
!   REAL(KIND = JPRB) :: rw
!   REAL(KIND = JPRB) :: twv
!   REAL(KIND = JPRB),POINTER :: ah (:)
!   REAL(KIND = JPRB),POINTER :: r_atm (:)
!   REAL(KIND = JPRB) :: to2
!   REAL(KIND = JPRB) :: tau_atm
!   REAL(KIND = JPRB) :: tb_ad
!   REAL(KIND = JPRB) :: tb_au
!
!INTEGER(KIND=JPIM) :: nlay, toplay, i, j
!REAL(KIND=JPRB) :: cc, e, awv, ao2
!REAL, ALLOCATABLE, DIMENSION (:) :: cabsf
!REAL, ALLOCATABLE, DIMENSION (:) :: dz_lay
!REAL, ALLOCATABLE, DIMENSION (:) :: t_lay
!REAL, ALLOCATABLE, DIMENSION (:) :: p_lay
!REAL, ALLOCATABLE, DIMENSION (:) :: ah_lay
!!---------------------------------------------------------------------------
!
!! Define local variables:
!!----------------------------
!       z_atm => cmem_var % atmos % z_atm
!       p_atm => cmem_var % atmos % p_atm
!       t_atm => cmem_var % atmos % t_atm
!      rh_atm => cmem_var % atmos % rh_atm
!        t_sky = cmem_var % atmos % t_sky
!           rw = cmem_var % atmos % rw
!          twv = cmem_var % atmos % twv
!          ah => cmem_var % atmos % ah
!       r_atm => cmem_var % atmos % r_atm
!          to2 = cmem_var % atmos % to2
!      tau_atm = cmem_var % atmos % tau_atm
!        tb_ad = cmem_var % atmos % tb_ad
!        tb_au = cmem_var % atmos % tb_au
!
!
!nlay = nobs_atm - 1    
!
!ALLOCATE (cabsf(nlay))
!ALLOCATE (dz_lay(nlay))
!ALLOCATE (t_lay(nlay))
!ALLOCATE (p_lay(nlay))
!ALLOCATE (ah_lay(nlay))
!
!! 1 relative humidity (%) to absolute humidity (kg/m3)
!!DO i = 1, nobs_atm
!!  tc_atm = t_atm(i) - tfreeze
!!  if (tc_atm > 0.) then
!!    e = rh_atm(i) * 6.108 * exp( 17.1*tc_atm / (234.2+tc_atm) )
!!  else
!!    e = rh_atm(i) * 6.108 * exp( 17.8*tc_atm / (245.4+tc_atm) )
!!  endif
!!  ah(i) = 1000 * e / (rw * t_atm(i))
!!ENDDO
!! 1 specific humidity (kg/kg) to absolute humidity (kg/m3)
!DO i = 1, nobs_atm
!  ah(i) = r_atm(i) * rh_atm(i)
!ENDDO
!
!! Calculate layer averages
!
!CALL avepro (z_atm, p_atm, t_atm, ah, dz_lay, p_lay, t_lay, ah_lay, nobs_atm)
!! warning, avepro does not accept zero as input for pressure
!!WRITE(6,*) 'z_atm ', z_atm , 'p ', p_lay
!
!! Calculate layer absorption coefficients according to Liebe 89 for
!!  - water vapor and oxygen
!
!DO j = nlay, 1, -1
!  !CALL abwvl (ah_lay(j), t_lay(j), p_lay(j), fghz, awv)
!  !CALL abo2l (ah_lay(j), t_lay(j), p_lay(j), fghz, ao2)
!  cabsf(j) = (twv * awv + to2 * ao2)
!  IF (p_lay(j)<500) toplay = j
!ENDDO
!!WRITE(6,*) 'toplay', toplay , ' cabsf', cabsf
!
!! Calculate zenith opacity of atmosphere
!
!tau_atm = 0.
!DO j = 1, toplay
!  tau_atm = tau_atm + cabsf(j) * dz_lay(j)
!ENDDO
!
!! Calculate downward atmospheric radiation
!
!tb_ad = t_sky
!DO j = toplay,1, -1
!  cc = exp(-cabsf(j) * dz_lay(j) / fcostheta)
!  tb_ad = cc * tb_ad + (1.-cc) * t_lay(j)
!ENDDO
!
!! Calculate upward atmospheric radiation
!
!tb_au = 0.
!DO j = 1,toplay
!  cc = exp(-cabsf(j) * dz_lay(j) / fcostheta)
!  tb_au = cc * tb_au + (1.-cc) * t_lay(j)
!ENDDO
!
!! Clean
!
!DEALLOCATE (cabsf)
!DEALLOCATE (dz_lay)
!DEALLOCATE (t_lay)
!DEALLOCATE (p_lay)
!DEALLOCATE (ah_lay)
!
!! Return local value to structure-type:
!!----------------------------
!  cmem_var % atmos % t_sky = t_sky
!  cmem_var % atmos % rw =  rw
!  cmem_var % atmos % twv = twv
!
!END SUBROUTINE ATMLIEBE

!===========================================================================

SUBROUTINE ATMULABY (cmem_var)

! Purpose :
! -------
!   Calculate atmospheric opacity and up- and downwelling atmospheric 
!   radiation for L-band
   
! Reference :
! ---------
! Ulaby, 1986 (UMF: 279-287)

! Author :
! ------
!   from lmeb

! Modifications :
! -------------
!   24-Sept-2006 Thomas Holmes   *ECMWF*
! End Modifications

! LOSSAT=ATMOSPHERIC LOSS FACTOR: LOSSAT(DB)=TAUAT(DB)*SEC(TETA0)
!---------------------------------------------------------------------------

USE PARKIND1, ONLY : JPRB
USE YOMCMEMPAR, ONLY : LGPRINT
USE YOMCMEMTYPES
!USE YOMCMEMATM, ONLY : tair, t_sky, tau_atm, tb_ad, tb_au

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

REAL(KIND=JPRB) :: LOSSAT

! Local variables (structure type) : ****************************************
   REAL(KIND = JPRB) :: tair
   REAL(KIND = JPRB) :: t_sky
   REAL(KIND = JPRB) :: tau_atm
   REAL(KIND = JPRB) :: tb_ad
   REAL(KIND = JPRB) :: tb_au
   REAL(KIND = JPRB),POINTER :: fcostheta 

! Define local variables and pointers:
!----------------------------
         tair = cmem_var % atmos % tair
        t_sky = cmem_var % atmos % t_sky
      tau_atm = cmem_var % atmos % tau_atm
        tb_ad = cmem_var % atmos % tb_ad
        tb_au = cmem_var % atmos % tb_au
    fcostheta => cmem_var % fcostheta (cmem_var % JJ)
!---------------------------------------------------------------------------

! 1. Zenith atmospheric opacity

CALL ULABY_TAU_ATM (cmem_var)

! 2. Calculate up- and downward atmospheric radiation

LOSSAT = EXP((tau_atm/fcostheta)/4.34)

tb_ad = tair*(1. -1./LOSSAT) + t_sky/LOSSAT

tb_au = tair*(1. -1./LOSSAT) 

! Return local value to structure-type:
!----------------------------
  cmem_var % atmos % tair = tair
  cmem_var % atmos % t_sky = t_sky
  cmem_var % atmos % tau_atm = tau_atm
  cmem_var % atmos % tb_ad = tb_ad
  cmem_var % atmos % tb_au = tb_au



END SUBROUTINE ATMULABY

!===========================================================================

SUBROUTINE ULABY_TAU_ATM (cmem_var)

! Purpose :
! -------
!   Calculate zenith atmospheric opacity
   
! Reference :
! ---------
! Ulaby, 1986 (UMF: 279-287)

! Author :
! ------
!   from lmeb

! Modifications :
! -------------
!   24-Sept-2006 Thomas Holmes   *ECMWF*
! End Modifications

!  ROSWAT=SURFACE-WATER-VAPOR-DENSITY (ROSWAT=7.5G.M-3)
!---------------------------------------------------------------------------

USE PARKIND1, ONLY : JPRB
USE YOMCMEMPAR, ONLY : fghz, LGPRINT
USE YOMCMEMTYPES
!USE YOMCMEMATM, ONLY : tau_atm

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

REAL(KIND=JPRB), PARAMETER :: ROSWAT = 7.5
REAL(KIND=JPRB) :: X

REAL(KIND = JPRB) :: tau_atm

#include "abor_cmem.h"

! Define local variables:
!----------------------------
 tau_atm = cmem_var % atmos % tau_atm
!---------------------------------------------------------------------------

tau_atm = 0.

X=ABS((fghz-90.)/90.)
IF (X <= 0.1) THEN
    tau_atm=0.17+0.06*ROSWAT
ENDIF
X=ABS((fghz-35.)/35.)
IF (X <= 0.1) THEN
    tau_atm=0.17+0.013*ROSWAT
ENDIF
X=ABS((fghz-22.235)/22.235)
IF (X <= 0.1) THEN
    tau_atm=0.11+0.048*ROSWAT
ENDIF
X=ABS((fghz-15.)/15.)
IF (X <= 0.1) THEN
    tau_atm=0.055+0.004*ROSWAT
ENDIF
IF (fghz <= 11.) THEN
    tau_atm=0.04
ENDIF

IF (tau_atm == 0.) THEN
    CALL ABOR_CMEM('tau_atm == 0')
ENDIF

cmem_var % atmos % tau_atm = tau_atm



END SUBROUTINE ULABY_TAU_ATM

!===========================================================================

SUBROUTINE ec_p60l(cmem_var)
        
! Purpose :
!     Computes the 60-level vertical pressure grid
!       associated to the input surface pressure

! p_atm  :: 61-level vertical pressure grid (Pa)
! p_lay  :: 60-level vertical pressure grid, layer average (Pa)
!---------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMCMEMPAR, ONLY : nobs_atm, LGPRINT
USE YOMCMEMTYPES
!USE YOMCMEMATM, ONLY : p_atm, spres
        
IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

INTEGER(KIND=JPIM) :: i
INTEGER(KIND=JPIM), PARAMETER    :: nlev=60
REAL(KIND=JPRB)    :: aam(nlev+1), bbm(nlev+1)

! Local variables (structure type) : ****************************************
   REAL(KIND = JPRB),POINTER :: p_atm (:)
   REAL(KIND = JPRB) :: spres

! Define local variables:
!----------------------------
       p_atm => cmem_var % atmos % p_atm
        spres = cmem_var % atmos % spres
!---------------------------------------------------------------------------
        
      data aam / &
     &     0.000000,    20.000000,    38.425343, &
     &    63.647804,    95.636963,   134.483307, &
     &   180.584351,   234.779053,   298.495789, &
     &   373.971924,   464.618134,   575.651001, &
     &   713.218079,   883.660522,  1094.834717, &
     &  1356.474609,  1680.640259,  2082.273926, &
     &  2579.888672,  3196.421631,  3960.291504, &
     &  4906.708496,  6018.019531,  7306.631348, &
     &  8765.053711, 10376.126953, 12077.446289, &
     & 13775.325195, 15379.805664, 16819.474609, &
     & 18045.183594, 19027.695313, 19755.109375, &
     & 20222.205078, 20429.863281, 20384.480469, &
     & 20097.402344, 19584.330078, 18864.750000, &
     & 17961.357422, 16899.468750, 15706.447266, &
     & 14411.124023, 13043.218750, 11632.758789, &
     & 10209.500977,  8802.356445,  7438.803223, &
     &  6144.314941,  4941.778320,  3850.913330, &
     &  2887.696533,  2063.779785,  1385.912598, &
     &   855.361755,   467.333588,   210.393890, &
     &    65.889244,     7.367743,     0.000000, &
     &     0.000000 &
     &         /
      data bbm / &
     & 0.0000000000, 0.0000000000, 0.0000000000, &
     & 0.0000000000, 0.0000000000, 0.0000000000, &
     & 0.0000000000, 0.0000000000, 0.0000000000, &
     & 0.0000000000, 0.0000000000, 0.0000000000, &
     & 0.0000000000, 0.0000000000, 0.0000000000, &
     & 0.0000000000, 0.0000000000, 0.0000000000, &
     & 0.0000000000, 0.0000000000, 0.0000000000, &
     & 0.0000000000, 0.0000000000, 0.0000000000, &
     & 0.0000758235, 0.0004613950, 0.0018151561, &
     & 0.0050811190, 0.0111429105, 0.0206778757, &
     & 0.0341211632, 0.0516904071, 0.0735338330, &
     & 0.0996746942, 0.1300225109, 0.1643843204, &
     & 0.2024759352, 0.2439331412, 0.2883229554, &
     & 0.3351548910, 0.3838921487, 0.4339629412, &
     & 0.4847715795, 0.5357099175, 0.5861684084, &
     & 0.6355474591, 0.6832686067, 0.7287858129, &
     & 0.7715966105, 0.8112534285, 0.8473749161, &
     & 0.8796569109, 0.9078838825, 0.9319403172, &
     & 0.9518215060, 0.9676452279, 0.9796627164, &
     & 0.9882701039, 0.9940194488, 0.9976301193, &
     & 1.0000000000 &
     &         /
        
DO i = 1, nobs_atm
  p_atm(nobs_atm-i+1)=aam(i)+bbm(i)*spres
ENDDO

!DO i = 1, nobs_atm-1
!  p_lay(i)=0.5*(paph(i)+paph(i+1))
!ENDDO
        
     ! return
END SUBROUTINE ec_p60l
