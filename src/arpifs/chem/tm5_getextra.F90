SUBROUTINE TM5_GETEXTRA(KIDIA, KFDIA, KLON,KLEV,KJ,PDELP,PRSF1,PTP,PLP,PIP,PCEN,PYE)


!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!--------------------------------------------------------------------------
!
!*** Get fields with additional information required for the evaluation of reaction rates
!
!--------------------------------------------------------------------------
!
!
!
!**   INTERFACE.
!     ----------
!          *TM5_getextra  IS CALLED FROM *CHEM_TM5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KJ    :  current level
! PLP     (KLON,KLEV)         :  LCWC                         (kg/kg)
! PIP     (KLON,KLEV)         :  ICWC                         (kg/kg)
! PCEN(KLON,KLEV,NCHEM)       : CONCENTRATION OF TRACERS           (kg/kg)
!
!
! OUTPUTS:
! -------
! PYE (KLON,N_EXTRA)   : extra (meteo/aerosol) fields
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*
!        TM5-community    
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2009-09-08



USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMCST   , ONLY : RG , RNAVO
USE YOM_YGFL , ONLY : NCHEM
USE TM5_CHEM_MODULE, ONLY : N_EXTRA, IRINC, ILWC,IIWC,IAIRN, XMAIR

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON, KLEV,KJ
REAL(KIND=JPRB),INTENT(IN)    :: PDELP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PRSF1(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PTP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PLP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PIP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PCEN(KLON,KLEV,NCHEM) 
REAL(KIND=JPRB),INTENT(OUT)   :: PYE(KLON,N_EXTRA) 

! * LOCAL 
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

! Some aerosol quantities
!REAL(KIND=JPRB)    ::   zdry_aerosol_mass,   zdry_aerosol_volume
!REAL(KIND=JPRB)    :: zwater_aerosol_mass, zwater_aerosol_volume

! iwc / lwc quantities
REAL(KIND=JPRB)     :: ZX1,ZX2,ZXLIQ,ZXICE

REAL(KIND=JPRB)     :: ZRGI 

! * counters
INTEGER(KIND=JPIM) :: JL

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TM5_GETEXTRA',0,ZHOOK_HANDLE )

ZRGI=1.0_JPRB/RG

DO JL=KIDIA,KFDIA
   ! calculate the rinc: relative radius growth of aerosols due to water.
   ! this is used for the calculation of heterogeneous removal rates 
   ! on sulfate aerosol SO4
   !
   !
   ! ZDELP=PDELP(JL,KJ)
   ! zdry_aerosol_mass = (PCEN(JL,KJ,ISO4) + PCEN(JL,KJ,INH4))*ZDELP*ZRGI  !kg? 
   ! zwater_aerosol_mass = PCEN(JL,KJ,IH2OPART)*ZDELP*ZRGI     !kg ( Note! This variable is only updated in eqsam...)
   !g --> cm3 ---> m3  (aerdens in g/cm3)
   ! zdry_aerosol_volume = zdry_aerosol_mass*1e-3_JPRB/aerdens
   ! zwater_aerosol_volume = zwater_aerosol_mass*1e-3_JPRB
   !   IF (  zdry_aerosol_volume > tiny(zdry_aerosol_volume) ) THEN  
   !     PYE(JL,irinc) = ((zdry_aerosol_volume + zwater_aerosol_volume)/ &
   !                      zdry_aerosol_volume)**(0.3333_JPRB)
   !   ELSE
   !    PYE(JL,irinc) = 0.0_JPRB
   !   END IF
   PYE(JL,irinc) = 1.0   ! try this version
   
   ! Fill array with air mass

   PYE(JL,iairn) = 7.24291e16_JPRB*PRSF1(JL,KJ)/PTP(JL,KJ)

   ! Fill arrays for liquid water and ice water content

   ! zx1: kg water to m3 water(m3 water/ kg air)
   ZX1=PLP(JL,KJ)*1.e-3_JPRB 
   ZX2=xmair*1.e3_JPRB*PYE(JL,iairn)/RNAVO    ! kg/m3 (air)
   ZXLIQ = ZX1/ZX2                            ! dimensionless number (m^3/m^3)
   ! avoid negatives and artificial values(1e-10 is about 0.0001 g/m3)
   if ( ZXLIQ < 1e-10_JPRB ) ZXLIQ=0._JPRB 
   PYE(JL,ilwc) = ZXLIQ

   ZX1=PIP(JL,KJ)*1.e-3_JPRB                  ! kg ice to m3 ice
   ZXICE=ZX1/ZX2
   ! avoid negatives and artificial values)
   if ( ZXICE < 1e-10_JPRB ) ZXICE=0._JPRB 
   PYE(JL,iiwc) = ZXICE 
ENDDO


IF (LHOOK) CALL DR_HOOK('TM5_GETEXTRA',1,ZHOOK_HANDLE )

END SUBROUTINE TM5_GETEXTRA


