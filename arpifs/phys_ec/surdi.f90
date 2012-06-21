!OPTIONS XOPT(HSFUN)
SUBROUTINE SURDI


!**** *SURDI*   - INITIALIZE COMMON YOERDI CONTROLLING RADINT

!     PURPOSE.
!     --------
!           INITIALIZE YOERDI, THE COMMON THAT CONTROLS THE
!           RADIATION INTERFACE

!**   INTERFACE.
!     ----------
!        CALL *SURDI* FROM *SURAD*
!              ------        -----

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOERDI

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE
!     "IN CORE MODEL"

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-12-15
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOECLD   , ONLY : REPSEC
USE YOERDI   , ONLY : RSDTSN   ,RRAE     ,RMU00    ,RALBICE  ,&
            &RALBSEA  ,RCARDI   ,REMISD   ,REMISL   ,REMISN   ,&
            &REMISS   ,RCH4     ,RN2O     ,RO3      ,RCFC11   ,&
            &RCFC12   ,REPALB   ,REPCLC   ,REPH2O   ,RALFOMI  ,&
            &RSALFO   ,RSALBG   ,RSALSLO  ,RF1SLO   ,RALICED


IMPLICIT NONE


!     LOCAL REAL SCALARS
REAL_B :: RSUPSAT, ZAIRMWG, ZALFOMA, ZC11MWG, ZC12MWG,&
          &ZCH4MWG, ZCO2MWG, ZN2OMWG, ZO3MWG

!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


RSDTSN  = 5.0_JPRB

RRAE = 0.1277E-02_JPRB
RMU00 = RRAE/SQRT(RRAE*(RRAE+_TWO_))

RALBICE = 0.55_JPRB
!*  Ocean surface albedo for diffuse radiation (Taylor et al., 1997)      
RALBSEA = 0.06_JPRB
!*  Concentration of the various trace gases (IPCC/SACC values for 1990)
!        CO2         CH4        N2O        CFC11       CFC12
!      353ppmv     1.72ppmv   310ppbv     280pptv     484pptv

ZAIRMWG = 28.970_JPRB
ZCO2MWG = 44.011_JPRB
ZCH4MWG = 16.043_JPRB
ZN2OMWG = 44.013_JPRB
ZO3MWG  = 47.9982_JPRB
ZC11MWG = 137.3686_JPRB
ZC12MWG = 120.9140_JPRB

RCARDI  = 353.E-06_JPRB*ZCO2MWG/ZAIRMWG
RCH4    = 1.72E-06_JPRB*ZCH4MWG/ZAIRMWG
RN2O    = 310.E-09_JPRB*ZN2OMWG/ZAIRMWG
RO3     =   1.E-06_JPRB*ZO3MWG /ZAIRMWG
RCFC11  = 280.E-12_JPRB*ZC11MWG/ZAIRMWG
RCFC12  = 484.E-12_JPRB*ZC12MWG/ZAIRMWG

!- sea surface emissivity and other surfaces outside the window region     
REMISS  = 0.99_JPRB
!- snow window emissivity      
REMISN  = 0.98_JPRB
!- land window emissivity      
REMISL  = 0.96_JPRB
!- desert window emissivity (lower bound when dry)      
REMISD  = 0.93_JPRB

RSUPSAT = 0.01_JPRB

!   SNOW ALBEDO CONSTANTS

RALFOMI=0.13_JPRB
ZALFOMA=0.15_JPRB
RSALFO=0.2_JPRB
RSALBG=0.7_JPRB
RSALSLO=(RSALBG-RSALFO)/(ZALFOMA-RALFOMI)
RF1SLO=_ONE_/(ZALFOMA-RALFOMI)
RALICED=0.4_JPRB

REPSEC=1.E-12_JPRB
REPCLC=1.E-12_JPRB
REPH2O=1.E-12_JPRB
REPALB=1.E-12_JPRB

!     -----------------------------------------------------------------

RETURN
END SUBROUTINE SURDI
