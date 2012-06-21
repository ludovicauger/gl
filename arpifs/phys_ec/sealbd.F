      SUBROUTINE SEALBED (IJS,IJL,XM,S,WIND,ZF,ALBD,ALBP)

!***  DETERMINE ALBEDO IN PRESENCE OF OCEAN WAVES

!     AUTHOR: PETER JANSSEN (JUNE 1995)
!     ------

!     VARIABLE       TYPE         PURPOSE
!     --------       ----         -------

!     IJS            INTEGER      STARTING INDEX
!     IJL            INTEGER      LAST INDEX
!     XM             REAL ARRAY   INCIDENCE ANGLE SUN
!     S              REAL ARRAY   RMS SLOPE
!     WIND           REAL ARRAY   SURFACE WIND
!     ZF             REAL ARRAY   WHITECAP FRACTION  

!     ALBD           REAL ARRAY   OCEAN SURFACE ALBEDO (DIFFUSE)
!     ALBP           REAL ARRAY   OCEAN SURFACE ALBEDO (PARALLEL)


!     REFERENCES:
!     ----------

!     P.M. SAUNDERS(1967), SHADOWING OF THE OCEAN AND THE EXISTENCE
!          OF THE HORIZON, J.G.R.,72,4643-4649.
!     PETER JANSSEN, BERND BECKER AND JEAN-JACQUES MORCRETTE(1996), 
!          NOTE ON THE SEA STATE DEPENDENCE OF THE
!          OCEAN SURFACE ALBEDO, ECMWF TECHNICAL MEMORANDUM NO. 228.

!----------------------------------------------------------------------

      REAL XM(IJS:IJL),S(IJS:IJL),WIND(IJS:IJL),ZF(IJS:IJL)
      REAL ALBD(IJS:IJL),ALBP(IJS:IJL)
      REAL TALBD(40)

!----------------------------------------------------------------------
      TALBD = (/      
     & 0.1112, 0.1098, 0.1086, 0.1075, 0.1066, 0.1059, 0.1053, 0.1048
     &,0.1044, 0.1041, 0.1039, 0.1039, 0.1039, 0.1040, 0.1043, 0.1046
     &,0.1051, 0.1057, 0.1063, 0.1071, 0.1080, 0.1091, 0.1102, 0.1115
     &,0.1129, 0.1144, 0.1160, 0.1178, 0.1197, 0.1217, 0.1238, 0.1261
     &,0.1285, 0.1311, 0.1338, 0.1367, 0.1397, 0.1428, 0.1461, 0.1495
     &         /)

!----------------------------------------------------------------------

!*    1.0  DETERMINE ALBEDO.
!          -----------------

      EPS   = 0.00001
      PI    = 4.*ATAN(1.)
      ITOT  = 50
      RANGE = 10.
      SQRT2 = SQRT(2.)
      RFOAM   = 0.3                
      ALPHA   = 0.05

      DO IJ=IJS,IJL
        SUM    = 0. 
        SUM1   = 0. 
        XMU    = XM(IJ)
        SIGMA  = S(IJ)

        PHI0   = PI*0.5-XMU
        DSIGMA = RANGE*SQRT2*SIGMA
        PHIMIN = PHI0 - DSIGMA
        PHIMAX = PHI0 + DSIGMA
        PHIMIN = MAX(PHIMIN,0.)
        PHIMAX = MIN(PHIMAX,PI)
        DELPHI = (PHIMAX-PHIMIN)/REAL(ITOT)

        DO I=1,ITOT
          PHI    = PHIMIN+DELPHI*REAL(I-1)
          BETA   = (PI*0.5-XMU-PHI)*0.5
          STP    = TAN(BETA)

          PHI = MAX(0.01,PHI)
          Z = SIN(PHI0) - STP*COS(PHI0)

          Z    = MAX(Z,0.)                                         
          FAC  = 0.5*Z*(1.+STP**2)
          DI   = P(STP,SIGMA)*SHADE(PHI,SIGMA)*FAC
          SUM1 = SUM1 + DI*DELPHI
          DI   = DI*RTOT(XMU+BETA)
          SUM  = SUM + DI*DELPHI   

        ENDDO

        ALB1 = SUM/SUM1


!----------------------------------------------------------------------

!*    2.0  ADD THE WHITECAPS AND UNDERLIGHT.
!          --------------------------------

        ALB1    = ZF(IJ)*RFOAM + (1.-ZF(IJ))*ALB1

        ZUNDER  = ALPHA*(1.-ALB1)
        ALBP(IJ) = ALB1 + ZUNDER


!----------------------------------------------------------------------

!*    3.0  DIFFUSE ALBEDO UNDER CLOUDS.
!          ----------------------------

        INDEX=MAX(1,MIN(40, INT(WIND(IJ) )))
        ALBD(IJ) = TALBD(INDEX)

      ENDDO

 60   FORMAT(2F10.4)
      RETURN
      END SUBROUTINE SEALBED


!----------------------------------------------------------------------

      FUNCTION P(S,SIGMA)

!***  DETERMINE PROBABILITY DISTRIBUTION OF SLOPES

!     VARIABLE       TYPE         PURPOSE
!     --------       ----         -------

!     S              REAL         SLOPE
!     SIGMA          REAL         RMS SLOPE

!----------------------------------------------------------------------

!*    1.0  DETERMINE PROBABILITY DISTRIBUTION.
!          -----------------------------------

      PI = 4.*ATAN(1.)
      P  = 1./(SIGMA*SQRT(2.*PI))*EXP(-0.5*(S/SIGMA)**2)

      RETURN
      END FUNCTION P


!----------------------------------------------------------------------

      FUNCTION RTOT(THETA)

!***  DETERMINE FRESNEL REFLECTION COEFFICIENTS


!     VARIABLE       TYPE         PURPOSE
!     --------       ----         -------

!     THETA          REAL         INCIDENCE ANGLE

!----------------------------------------------------------------------

!*    1.0  DETERMINE FRESNEL REFLECTION COEFFICIENTS
!          -----------------------------------------

      R  = 1.334
      R2 = R**2

      S = SIN(THETA)
      C = COS(THETA)

      SQ = SQRT(R2-S**2)

      RPERP = ( (SQ-R2*C)/(SQ+R2*C) )**2
      RPARR = ( (SQ-C)/(SQ+C) )**2

      RTOT = 0.5*(RPERP+RPARR)

      RETURN
      END FUNCTION RTOT


!----------------------------------------------------------------------


      FUNCTION SHADE(PHI,SIGMA)

!***  DETERMINE SHADOW FACTOR BY WAVES


!     VARIABLE       TYPE         PURPOSE
!     --------       ----         -------

!     PHI            REAL         LOOK ANGLE
!     SIGMA          REAL         MEAN SQUARE SLOPE SEA SURFACE

!----------------------------------------------------------------------

!*    1. DETERMINE SHADOW FACTOR.
!     ---------------------------

      EPS = 0.000001
      PI  = 4.*ATAN(1.)
      V   = ABS(TAN(PHI))/(SQRT(2.)*SIGMA)

      SHADE = 2.*V/( V*(1. + ERF(V)) + EXP(-V**2)/SQRT(PI) )
      IF (SIGMA.LE.0.01) SHADE = 1. 

      RETURN
      END FUNCTION SHADE


!----------------------------------------------------------------------


      FUNCTION ERF(V)

!***  DETERMINE ERROR FUNCTION


!     VARIABLE       TYPE         PURPOSE
!     --------       ----         -------

!     V              REAL         SHADE PARAMETER

!----------------------------------------------------------------------

!*    1. DETERMINE SHADOW FACTOR.
!     ---------------------------

      P  = .47047
      A1 = .3480242
      A2 = -.0958798
      A3 = .7478556

      Z = 1./(1.+P*V)  

      ERF = 1. -(A1*Z+A2*Z**2+A3*Z**3)*EXP(-V**2)

      RETURN
      END FUNCTION ERF


