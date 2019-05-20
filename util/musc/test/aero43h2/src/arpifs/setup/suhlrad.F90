! Library:phys $Id: suhlrad.F90 14144 2015-06-24 13:32:44Z niko $

!options xopt(noeval)
SUBROUTINE SUHLRAD

!     Purpose:
!     --------
!     Initialize YHLRAD which contains a group of
!     constants applied in the radiation scheme of
!     Hannu Savijaervi. 
!     SUHLRAD replaces HIRLAM's INIRAD

!     Interface:
!     ----------
!     call suhlrad

!     Implicit arguments :
!     --------------------
!     YHLRAD

!     Author:
!     --------
!     Nov-1992 Bent H.Sass    The Danish Meteorological Institute

!     Modifications:
!     --------------
!     Jun-2002 Modified by Colin Jones and Laura Rontu

!     02-Jun-2005 S.Niemela     Original version for ARPEGE/IFS/ALADIN.      
!                            a) minc,secc not used --> removed
!                               csur2  not used --> removed.
!                               cetyp  not used --> removed.
!                               chybcr not used --> removed.
!                               remx   not used --> removed. 
!                               emc(nlev) not used --> removed.

!     28-Sep-2005 S.Niemela    Initialization of cadd, fabso3 and csusa 
!                              are moved to HLRADIA. 

!     03-Oct-2005 S.Niemela a) Initialization of "sa", "cosd" and 
!                              "sind" removed. In HIRLAM, use HLSOLAR.
!                              In Aladin, take from YOMRIP,YOMPHYS3. 
!                              monthc, dayc and ceqt removed.
!                           b) Some parameters not used by HLRADIA.
!                              List of removed:
!                              c10e,cem1,cem2,cem3,cem4,ctrmin
!     End modifications
!     ------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM ,   JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOERDI   , ONLY : YRERDI
USE YHLCONST  ,ONLY : GRAVIT
USE YHLRAD    ,ONLY : NTABM, CQPMIN, CPAT, CKILGR,     &
 &             CSUR1, CSUR3, COSMIN, CDEGR, CPATSH,    &
 &             CAADRY, CAAHUM, CBBDRY, CBBHUM, CSAC,   &
 &             CFRAC1, CFRAC2, CAAK, CASK, CPF, CPC,   &
 &             CPSREF, CDPSUR, CREFRAD, SHTAB, CQCO2,  &
 &             CEML1, CEML2, CEML3, CEML4, CPATE,      &
 &             CEME1A, CEME2A, CEME1B, CEME2B, CEME3B, &
 &             CEME4B, CEME5B, CPATC, CEMC1A, CEMC2A,  &
 &             CEMC3A, CEMC1B, CEMC2B, CEMC3B, CEMC4B, &
 &             CA1, CA2, CA3, CA4, CA5, CB1, CB2, CB3, &
 &             CB4, CB5, CEMADD, CMMY, REMN, CRELAND,  &
 &             CRESEA, B10A, B10B, B11, B12, B13A,     &
 &             B13B, B14, A1, A2, A3

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE


!     Declaration of working variables


REAL(KIND=JPRB) :: ZGRAVI,ZPREF,ZINCR,ZX,ZCO2

INTEGER(KIND=JPIM), PARAMETER :: JPTABM = 5000
INTEGER(KIND=JPIM) :: J


IF (LHOOK) CALL DR_HOOK('suhlrad',0,ZHOOK_HANDLE)

ASSOCIATE(RCCO2 => YRERDI%RCCO2)

!     Constants used in longwave radiation.
!     =====================================

!     -------------------------------------------------------
!     Minimum water path length "cqpmin"
!     -------------------------------------------------------
      CQPMIN=2.E-5_JPRB

!     -------------------------------------------------------
!     Scaling factor "cpat" involved in calculating water
!     path in cm of precipitable water.
!     -------------------------------------------------------
      ZGRAVI=GRAVIT
      ZPREF=101325._JPRB
      CPAT=1._JPRB/( ZGRAVI*ZPREF*10._JPRB )

!     -------------------------------------------------------
!     emissivity constants
!     -------------------------------------------------------
      CFRAC1=1.0_JPRB
      CFRAC2=2.0E4_JPRB

!     -------------------------------------------------------
!     Emission constants "csur1,csur2,csur3" for surface flux
!     calculations. Values of 'csur1' and 'csur2' have been
!     tuned by B.H.Sass 30/3 1993 to produce improved downward
!     radiative flux in the atmosphere.
!     "csur2" not use anymore.
!     -------------------------------------------------------

      CSUR1 = 15._JPRB

      CSUR3=1.00_JPRB

!     -------------------------------------------------------
!     conversion factor "ckilgr" from kilo to gram.
!     -------------------------------------------------------
      CKILGR=1000._JPRB

!     =======================================================
!     Constants and arrays used in shortwave radiation.
!     =======================================================

      CSAC=1.E-9_JPRB

      COSMIN=0.00001_JPRB
      CPATSH=0.05_JPRB

      CDEGR=0.0174533_JPRB

      CAADRY=0.05_JPRB
      CAAHUM=0.03_JPRB
      CBBDRY=0.63_JPRB
      CBBHUM=0.81_JPRB


!     ---------------------------------------------------------
!     Table "shtab(j)" applied in humid clear air absorbtion
!     ---------------------------------------------------------

      NTABM=JPTABM
      ZINCR=0.01_JPRB

      IF (.NOT. ALLOCATED(SHTAB)) ALLOCATE(SHTAB(NTABM))

      DO J=1,NTABM
        SHTAB(J)=( REAL(J)*0.5_JPRB*ZINCR )**(-CBBHUM)
      ENDDO

      CAAK=1.20_JPRB
      CASK=1.25_JPRB
      CPF=2500._JPRB

!     correct coefficient associated with cooling
!     rate below clouds, to get better agreement
!     with reference comparisons for thick cirrus clouds.

      CPC=7.0E4_JPRB
      CPSREF=100000._JPRB
      CDPSUR=2500._JPRB
      CREFRAD=1.66_JPRB

!     ---------------------------------------------------------
!     Constants and coefficients for the modified
!     computation of longwave clear-sky emissivities

!     -------------------------------------------
!     Carbon dioxide volume and mass mixing ratio
!     -------------------------------------------
!      zco2 = 882.5e-6_JPRB   ! CO2 Hadley fakt=2.5
!      zco2 = 706.e-6_JPRB ! CO2 ECHAM, ERA  fakt=2.0
!      ZCO2 = 353.E-6_JPRB ! cntr Hadley, ECHAM, ERA
      ZCO2 = RCCO2
      CQCO2 = ZCO2 *44._JPRB/28.9644_JPRB

!     ----------------------------------------------------------
!     Water vapor line (&p-type continuum) emissivity parameters
!     ----------------------------------------------------------
      CEML1 = 6.54860_JPRB
      CEML2 = -11.9669_JPRB
      CEML3 = 7.82396_JPRB
      CEML4 = -1.79180_JPRB

!     ----------------------------------------------------------
!     Water vapor e-type continuum emissivity parameters
!     ----------------------------------------------------------

      CPATE  = 10._JPRB**(-2.5_JPRB)
      CEME1A = 31.811_JPRB
      CEME2A = -1463.1_JPRB
      CEME1B = -8.2253E-2_JPRB
      CEME2B = 3.1258_JPRB
      CEME3B = -2.1966_JPRB
      CEME4B = -3.6719_JPRB
      CEME5B = 4.0475_JPRB

!     ----------------------------------------------------------
!     Carbon dioxide emissivity parameters
!     ----------------------------------------------------------

      CPATC  = 0.001_JPRB
      CEMC1A = 4.5297_JPRB
      CEMC2A = -109.83_JPRB
      CEMC3A = 1264.4_JPRB
      CEMC1B = 0.21332_JPRB
      CEMC2B = 2.8000E-2_JPRB
      CEMC3B = 2.2341E-3_JPRB
      CEMC4B = 1.6113E-4_JPRB

!     -----------------------------------------------------------
!     Coefficients for water vapour line and continuum absorption
!     overlap factor
!     -----------------------------------------------------------

      CA1 = 1.8062_JPRB
      CA2 = -8.0828_JPRB
      CA3 = 10.029_JPRB
      CA4 = -4.948_JPRB
      CA5 = 0.88512_JPRB

!     ---------------------------------------------------------------
!     Coefficients for water vapour and carbon dioxide overlap factor
!     ---------------------------------------------------------------
      ZX = 2.1449_JPRB*((ZCO2/500.E-6_JPRB)**(1._JPRB/3._JPRB)-1._JPRB)
      CB1 = 0.11293_JPRB
      CB2 = 4.4780_JPRB +1.4774E-2_JPRB*ZX
      CB3 = -9.777_JPRB -8.5438E-2_JPRB*ZX
      CB4 = 6.313_JPRB +0.19318_JPRB*ZX
      CB5 = -1.317_JPRB -8.1497E-2_JPRB*ZX

!     ---------------------------------------------------------------
!     Typical contribution of other factors than H2O line absorption
!     to single-layer clear-sky emissivity:
!     ---------------------------------------------------------------
      CEMADD = 0.12_JPRB

!     ---------------------------------------------------------
!     Definitions needed for effective radius parameterization
!     ---------------------------------------------------------
      CMMY=1.0E+06_JPRB
      REMN=4._JPRB
      CRELAND=9.528E-5_JPRB
      CRESEA= 1.434E-4_JPRB
      B10A = 1.55E-4_JPRB
      B10B = 8.18E-3_JPRB
      B11 = 1.29_JPRB
      B12 = 0.545_JPRB
      B13A = 7.00_JPRB
      B13B = -4.75_JPRB
      B14 = 8.30E-2_JPRB
      A1=0.522_JPRB
      A2=-4.551_JPRB
      A3=4.115_JPRB

    END ASSOCIATE
    IF (LHOOK) CALL DR_HOOK('suhlrad',1,ZHOOK_HANDLE)
END SUBROUTINE SUHLRAD
