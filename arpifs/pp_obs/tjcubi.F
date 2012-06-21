      SUBROUTINE TJCUBI (PX1,PY1,PX2,PY2,PX3,PY3,PX4,PY4,PXM,PYM,PXN
     &                   ,PYN,PENT,PEPS)

#ifdef DOC

!**** *TJCUBI*  - POST-PROCESSING FOR AERONAUTICS

!     PURPOSE.
!     --------
!        To post-process jet and ICAO tropopause
!     THIS SUBROUTINE COMPUTES THE PARAMETERS A,B,C,D OF A CUBIC CURVE
!     PY=APX3+BPX2+CPX+D  PASSANT PAR LES 4 POINTS (PX1,PY1)(PX2,PY2)(PX3,PY3)(PX4, PY4)
!     THIS IS A  4 EQUATION SYSTEM WITH  4 UNKNOWNS
!     IN ORDER TO HAVE A CRAMER SYSTEM THE DETERMINANT HAS TO BE NONZERO
!     LET PX1 PX2 PX3 ET PX4 TBE DIFFERENT?
!     IF THIS CONDITION IS FULFILLED THERE EXISTS AN UNIQUE SOLUTION

!     WE SEEK THE COORDINATES OF THE POINTS FOR WHICH
!     THE DERIVATIVE Y'(PX)=PENT WHICH LEADS TO SOLVE THE EQUATION
!     3APX2+2BPX+C=PENT
!                   --->     PXM,PYM=MAXI     PXN,PYN=MINI
!     IF THE POINT ARE ON A STRIGHT LINE?, CHOOSE THE POINT PX3,PY3 AS
!     MAXI MUM AND MINIMUM
!     BEEING MOST OF THE CASES WITH AN INTERPOLATION
!     FROM THE MODEL LEVELS WE MAKE THE COMPUTATIONS WITH PX=NIVEAU
!     WHICH ENSURES THE EXISTENCE OF A SOLUTION



!**   INTERFACE.
!     ----------
!       *CALL* *TJCUBI*

!        EXPLICIT ARGUMENTS
!        --------------------
!               INPUT :
!               ------

!               OUTPUT :
!               ------

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        F. Autones and V. Martin *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-03-01
!        Modified : 93-01-01 J.-Marie Carriere
!        Modified : 94-11-01 X. RAGOT, R. El Khatib (adaptation to ARPEGE/IFS)
!     ------------------------------------------------------------------
#endif


!                    CALCULATION OF THE PARAMETERS


      ZA1=PX2**2*(PX3-PX4)-PX2*(PX3**2-PX4**2)+PX4*PX3**2-PX3*PX4**2
      ZA2=PY2*(PX3-PX4)-PX2*(PY3-PY4)+PX4*PY3-PX3*PY4
      ZA3=PY2*(PX3**2-PX4**2)-PX2**2*(PY3-PY4)+PX4**2*PY3-PX3**2*PY4
      ZA4=PY2*(PX4*PX3**2-PX3*PX4**2)-PX2**2*(PY3*PX4-PX3*PY4)+
     &    PX2*(PY3*PX4**2-PY4*PX3**2)

      ZB1=PY2*(PX3-PX4)-PX2*(PY3-PY4)+PY3*PX4-PY4*PX3
      ZB2=PX2**3*(PX3-PX4)-PX2*(PX3**3-PX4**3)+PX4*PX3**3-PX3*PX4**3
      ZB3=PX2**3*(PY3-PY4)-PY2*(PX3**3-PX4**3)+PY4*PX3**3-PY3*PX4**3
      ZB4=PX2**3*(PY3*PX4-PY4*PX3)-PY2*(PX4*PX3**3-PX3*PX4**3)+
     &    PX2*(PY4*PX3**3-PY3*PX4**3)

      ZC1=PX2**2*(PY3-PY4)-PY2*(PX3**2-PX4**2)+PY4*PX3**2-PY3*PX4**2
      ZC2=PX2**3*(PY3-PY4)-PY2*(PX3**3-PX4**3)+PY4*PX3**3-PY3*PX4**3
      ZC3=PX2**3*(PX3**2-PX4**2)-PX2**2*(PX3**3-PX4**3)+
     &    PX3**3*PX4**2-PX4**3*PX3**2
      ZC4=PX2**3*(PY4*PX3**2-PY3*PX4**2)-PX2**2*(PY4*PX3**3-PY3*PX4**3)+
     &    PY2*(PX3**3*PX4**2-PX4**3*PX3**2)

      ZD1=PX2**2*(PX3*PY4-PX4*PY3)-PX2*(PY4*PX3**2-PY3*PX4**2)+
     &    PY2*(PX4*PX3**2-PX3*PX4**2)
      ZD2=PX2**3*(PX3*PY4-PX4*PY3)-PX2*(PY4*PX3**3-PY3*PX4**3)+
     &    PY2*(PX4*PX3**3-PX3*PX4**3)
      ZD3=PX2**3*(PY4*PX3**2-PY3*PX4**2)-PX2**2*(PY4*PX3**3-PY3*PX4**3)+
     &    PY2*(PX3**3*PX4**2-PX4**3*PX3**2)
      ZD4=PX2**3*(PX4*PX3**2-PX3*PX4**2)-PX2**2*(PX4*PX3**3-PX3*PX4**3)+
     &    PX2*(PX3**3*PX4**2-PX3**2*PX4**3)

      ZDELTA=PX1**3*ZA1-PX1**2*ZB2+PX1*ZC3-ZD4


      ZA=(PY1*ZA1-PX1**2*ZA2+PX1*ZA3-ZA4)/ZDELTA
      ZB=(PX1**3*ZB1-PY1*ZB2+PX1*ZB3-ZB4)/ZDELTA
      ZC=(PX1**3*ZC1-PX1**2*ZC2+PY1*ZC3-ZC4)/ZDELTA
      ZD=(PX1**3*ZD1-PX1**2*ZD2+PX1*ZD3-PY1*ZD4)/ZDELTA

!                    PARTICULAR CASE
!                    THE POINTS ARE ON A STRIGHT LINE

      IF(ABS(ZA).GE.PEPS.AND.ABS(ZB).GE.PEPS) THEN

!                    PARTICULAR CASE
!                    QUADRATIC CASE

!         IF (ABS(ZA).LT.PEPS) THEN
!            PXM=(PENT-ZC)/(2*ZB)
!            PXN=PXM
!            PYM=ZB*PXM**2+ZC*PXM+ZD
!            PYN=PYM
!         ELSE

!                    CALCULATION OF THE  SOLUTIONS OF
!                    Y'(PX)=3ZAPX2+2ZBPX+ZC=PENT

        ZDD=4.*ZB**2-12.*ZA*(ZC-PENT)

        IF (ZDD.LT.0) THEN
          PXM=0.
          PYM=0.
          PXN=0.
          PYN=0.
        ELSE
          PXM=(-2.*ZB+SQRT(ZDD))/(6.*ZA)
          PXN=(-2.*ZB-SQRT(ZDD))/(6.*ZA)
          PYM=ZA*PXM**3+ZB*PXM**2+ZC*PXM+ZD
          PYN=ZA*PXN**3+ZB*PXN**2+ZC*PXN+ZD
        ENDIF

        IF (PYM.LT.PYN) THEN
          PY0=PYM
          PYM=PYN
          PYN=PY0
          PX0=PXM
          PXM=PXN
          PXN=PX0
        ENDIF

!         ENDIF

      ELSE
        PXM=PX3
        PYM=PY3
        PXN=PX3
        PYN=PY3
      ENDIF

      RETURN
      END SUBROUTINE TJCUBI


