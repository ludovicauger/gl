      FUNCTION FSPAND(PTAUS,PRIPPLE,LDOUBLE,PTSTEP)

! Computing the minimum length/order for a Dolph-Chebyshev filter
!     PTAUS   : stop-band edge period
!     PRIPPLE : target ripple-ratio
!     LDOUBLE : .T. if the filter is applied twice
!     PTSTEP  : time-step
! (result = time-span / time-step)

      IMPLICIT LOGICAL(L)

      REAL FSPAND

      ACOSH(Z)= LOG(Z+SQRT(Z*Z-1))

      IF ((PRIPPLE.LE.0.).OR.(PTAUS.LE.2.*PTSTEP).OR.(PTSTEP.LE.0.)) 
     &  CALL ABOR1(' FSPAND : PROBLEMS WITH ARGUMENTS !')

      IF (LDOUBLE) THEN
        ZRI = 1./SQRT(PRIPPLE)
      ELSE
        ZRI = 1./PRIPPLE
      ENDIF

      ZPI = 2.*ASIN(1.)
      ZTS = 1./COS(ZPI*PTSTEP/PTAUS)

	FSPAND = ACOSH(ZRI)/ACOSH(ZTS)

      RETURN
      END
