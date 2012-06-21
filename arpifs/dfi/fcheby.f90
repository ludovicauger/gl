      FUNCTION FCHEBY(PX,KN)

! Calcul de la valeur du polynome de Chebyshev d'ordre KN au point PX

      REAL FCHEBY

      IF (KN.LT.0) KN= -KN

      Z0= 1.
      Z1= PX

      IF (KN.EQ.0) THEN
        FCHEBY= Z0
        RETURN

      ELSEIF (KN.EQ.1) THEN
        FCHEBY= Z1
        RETURN

      ELSE
        DO J=2,KN
          Z2= 2.*PX*Z1 - Z0
          Z0= Z1
          Z1= Z2
        ENDDO
        FCHEBY= Z2
        RETURN

      ENDIF
      END


