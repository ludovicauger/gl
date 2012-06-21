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

      USE YOECLD   , ONLY : REPSEC
      USE YOERDI   , ONLY : RSDTSN   ,RRAE     ,RMU00    ,RALBICE  ,
     &            RALBSEA  ,RCARDI   ,REMISD   ,REMISL   ,REMISN   ,
     &            REMISS   ,RCH4     ,RN2O     ,RO3      ,RCFC11   ,
     &            RCFC12   ,REPALB   ,REPCLC   ,REPH2O   ,RALFOMI  ,
     &            RSALFO   ,RSALBG   ,RSALSLO  ,RF1SLO   ,RALICED

      IMPLICIT LOGICAL(L)
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


      RSDTSN  = 5.0

      RRAE = 0.1277E-02
      RMU00 = RRAE/SQRT(RRAE*(RRAE+2.))

      RALBICE = 0.55
!*  Ocean surface albedo for diffuse radiation (Taylor et al., 1997)      
      RALBSEA = 0.06
!*  Concentration of the various trace gases (IPCC/SACC values for 1990)
!        CO2         CH4        N2O        CFC11       CFC12
!      353ppmv     1.72ppmv   310ppbv     280pptv     484pptv

      ZAIRMWG = 28.970
      ZCO2MWG = 44.011
      ZCH4MWG = 16.043
      ZN2OMWG = 44.013
      ZO3MWG  = 47.9982
      ZC11MWG = 137.3686
      ZC12MWG = 120.9140

      RCARDI  = 353.E-06*ZCO2MWG/ZAIRMWG
      RCH4    = 1.72E-06*ZCH4MWG/ZAIRMWG
      RN2O    = 310.E-09*ZN2OMWG/ZAIRMWG
      RO3     =   1.E-06*ZO3MWG /ZAIRMWG
      RCFC11  = 280.E-12*ZC11MWG/ZAIRMWG
      RCFC12  = 484.E-12*ZC12MWG/ZAIRMWG

!- sea surface emissivity and other surfaces outside the window region     
      REMISS  = 0.99
!- snow window emissivity      
      REMISN  = 0.98
!- land window emissivity      
      REMISL  = 0.96
!- desert window emissivity (lower bound when dry)      
      REMISD  = 0.93
      
      RSUPSAT = 0.01

!   SNOW ALBEDO CONSTANTS

      RALFOMI=0.13
      ZALFOMA=0.15
      RSALFO=0.2
      RSALBG=0.7
      RSALSLO=(RSALBG-RSALFO)/(ZALFOMA-RALFOMI)
      RF1SLO=1./(ZALFOMA-RALFOMI)
      RALICED=0.4

      REPSEC=1.E-12
      REPCLC=1.E-12
      REPH2O=1.E-12
      REPALB=1.E-12

!     -----------------------------------------------------------------

      RETURN
      END SUBROUTINE SURDI
