      SUBROUTINE Z2PICAO(PHT,PRES)

!**** SUBROUTINE Z2PICAO - CONVERT ICAO HEIGHT TO PRESSURE

!        JAN HASELER     ECMWF     28/7/89

!     PURPOSE
!     -------

!        CONVERT ICAO HEIGHT TO PRESSURE

!**   INTERFACE
!     ---------

!        CALL Z2PICAO(PHT,PRES)

!     WHERE PHT  = INPUT HEIGHT IN METRES
!           PRES = OUTPUT PRESSURE IN MB

!     METHOD
!     ------

!        THE STANDARD ICAO ATMOSPHERE HAS A CONSTANT LAPSE RATE OF
!     6.5K/KM UP TO 11KM, WITH A REFERENCE TEMPERATURE OF 288K AT
!     1013.25MB, AND AN ISOTHERMAL ATMOSPHERE, T=216.5K, ABOVE 11KM.

!        UP TO 11KM:

!             P = P0 * (1 - (LA/T0) * Z)**(G/(R*LA))

!     WHERE P   = PRESSURE
!           P0  = REFERENCE PRESSURE (1013.25MB)
!           LA  = LAPSE RATE (.0065K/M)
!           T0  = REFERENCE TEMPERATURE (288K)
!           Z   = HEIGHT
!           G   = ACCELERATION DUE TO GRAVITY
!           R   = GAS CONSTANT FOR DRY AIR

!        ABOVE 11KM:

!             P = P11 * EXP( -G/(R*T11) * (Z-Z11) )

!     WHERE P   = PRESSURE (MB)
!           P11 = PRESSURE AT 11KM (226.547MB)
!           T11 = TEMPERATURE AT 11KM (216.5K)
!           Z11 = HEIGHT AT 11KM (11000M)

!     THE EXACT FORMULATION AND CONSTANT VALUES USED PREVIOUSLY BY THE
!     OPERATIONAL DATA EXTRACTION PROGRAMS ARE REPRODUCED HERE.

!---------------------------------------------------------------------

      ZA   =     5.252368255329
      ZB   = 44330.769230769
      ZC   =      .000157583169442

      ZP0  =  1013.25
      ZP11 =   226.547172
      ZZ11 = 11000.

!---------------------------------------------------------------------

!*       1.             CALCULATE PRESSURE FROM ICAO HEIGHT
!                       -----------------------------------

!*          1.1         BELOW 11KM
      IF (PHT.LE.ZZ11) THEN
        PRES = ZP0 * (1.-PHT/ZB)**ZA

!*          1.2         ABOVE 11KM
      ELSE
        PRES = ZP11 * EXP(-ZC*(PHT-ZZ11))
      ENDIF

      RETURN
      END SUBROUTINE Z2PICAO


