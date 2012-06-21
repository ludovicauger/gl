      SUBROUTINE SURDI15


!**** *SURDI15*   - INITIALIZE COMMON YOMRDI15 CONTROLLING RADINT
!****               FROZEN VERSION (CYCLE 15) OF SURDI

!     PURPOSE.
!     --------
!           INITIALIZE YOMRDI15, THE COMMON THAT CONTROLS THE
!           RADIATION INTERFACE

!**   INTERFACE.
!     ----------
!        CALL *SURDI15* FROM *SUECRAD*
!              -------        -------

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOMRDI15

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
!        96-11: Ph. Dandin. Meteo-France
!        ORIGINAL : 88-12-15 BY JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------

!     ------------------------------------------------------------------

      USE YOMRDI15 , ONLY : RSDTSN15 ,RRAE15   ,RMU0015  ,RALBICE15,
     &            RALBSEA15,RALBSNM15,RALBSNO15,RCARDI15 ,REMISS15 ,
     &            RSNOWAL15,RVLBDC15 ,RCH415   ,RN2O15   ,RCFC1115 ,
     &            RCFC1215 ,REPALB15 ,REPCLC15 ,REPH2O15
      USE YOMRDU15 , ONLY : REPSEC15

      IMPLICIT LOGICAL(L)
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


      RSDTSN15  = 5.0

      RRAE15 = 0.1277E-02
      RMU0015 = RRAE15/SQRT(RRAE15*(RRAE15+2.))

      RALBICE15 = 0.55
      RALBSEA15 = 0.07
      RALBSNO15 = 0.80
      RALBSNM15 = 0.40
      RSNOWAL15 = 0.01
!*  Concentration of the various trace gases (IPCC/SACC values for 1990)
!        CO2         CH4        N2O        CFC11       CFC12
!      353ppmv     1.72ppmv   310ppbv     280pptv     484pptv

      ZAIRMWG = 28.970
      ZCO2MWG = 44.011
      ZCH4MWG = 16.043
      ZN2OMWG = 44.013
      ZC11MWG = 137.3686
      ZC12MWG = 120.9140

      RCARDI15  = 353.E-06*ZCO2MWG/ZAIRMWG
      RCH415    = 1.72E-06*ZCH4MWG/ZAIRMWG
      RN2O15    = 310.E-09*ZN2OMWG/ZAIRMWG
      RCFC1115  = 280.E-12*ZC11MWG/ZAIRMWG
      RCFC1215  = 484.E-12*ZC12MWG/ZAIRMWG
      REMISS15  = 0.996
      ZSUPSAT = 0.01
      RVLBDC15  = 0.5

      REPSEC15=1.E-12
      REPCLC15=1.E-12
      REPH2O15=1.E-12
      REPALB15=1.E-12

!     -----------------------------------------------------------------

      RETURN
      END SUBROUTINE SURDI15
