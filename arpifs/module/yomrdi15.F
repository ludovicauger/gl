      MODULE YOMRDI15

      IMPLICIT NONE
      SAVE

!     -----------------------------------------------------------------
!*    ** *YOMRDI15* - COEFFICIENTS WITHIN RADIATION INTERFACE
!*                          FROZEN VERSION (CYCLE 15) OF YOERDI
!     -----------------------------------------------------------------

      REAL RSDTSN15 
      REAL RRAE15 
      REAL RMU0015 
      REAL RALBICE15 
      REAL RALBSEA15 
      REAL RALBSNM15 
      REAL RALBSNO15 
      REAL RCARDI15 
      REAL REMISS15 
      REAL RSNOWAL15 
      REAL RVLBDC15 
      REAL RCH415 
      REAL RN2O15 
      REAL RCFC1115 
      REAL RCFC1215 
      REAL REPALB15 
      REAL REPCLC15 
      REAL REPH2O15 


!        * E.C.M.W.F. PHYSICS PACKAGE *

!        96-11: Ph. Dandin. Meteo-France
!     J.-J. MORCRETTE       E.C.M.W.F.      89/07/14

!  NAME       TYPE     PURPOSE
!  ----    :  ----   : -------------------------------------------------
! RSDTSN15 :
! RRAE15   : EFFECT OF EARTH'S CURVATURE ON COSINE SOLAR ZENITH ANGLE
! RMU0015  : MINIMUM COSINE OF SOLAR ZENITH ANGLE DUE TO EARTH'S
!            CURVATURE
! RALBICE15: FLOATING ICE ALBEDO (Unusefull for FMR in Arpege-climat)
! RALBSEA15: OPEN SEA ALBEDO (Unusefull for FMR in Arpege-climat)
! RALBSNM15:       SNOW ALBEDO (Unusefull for FMR in Arpege-climat)
! RALBSNO15: THICK SNOW ALBEDO (Unusefull for FMR in Arpege-climat)

! RCARDI15 : SPECIFIC ATMOSPHERIC CONTENT IN CO2
! REMISS15 : SURFACE LONGWAVE EMISSIVITY

! RSNOWAL15: SNOW DEPTH (IN EQUIVALENT WATER) FOR WHICH SNOW IS
!            CONSIDERED AS THICK
! RVLBDC15 : SPECIFIES THE REDUCTION OF THERMAL DIFFUSION UNDER
!            VEGETATION
! REPALB15 : SECURITY TO AVOID ZERO ALBEDOS.
! REPCLC15 : SECURITY TO AVOID ZERO OR ONE CLOUD COVERS
! REPH2O15 : SECURITY TO AVOID WATER VAPOUR CONTENT IN A LAYER
!            TO BE MORE THAN THE RESPECTIVE VALUE AT SATURATION.
!     -----------------------------------------------------------------
      END MODULE YOMRDI15
