
!*    NAMELIST NACOBS - RUN OBSERVATION CONTROL PARAMETERS FOR CANARI

#ifdef DOC

!      NAME                 MEANING                       DEFAULT
!      ----                 -------                       -------

!     OROLIM   MAXIMUM ALTITUDE FOR SURFACE OBS USE       10000.
!     ORODIF   MAXIMUM ALTITUDE DIFFERENCE BETWEEN        10000.
!              OBS AND MODEL
!     NBODLA   longueur d'une boite sur un meridien       10 (5)
!     NBODLO   longueur d'une boite sur un parallele      10 (5)

#endif

NAMELIST / NACOBS / OROLIM , ORODIF , NBODLA , NBODLO

!     ------------------------------------------------------------------
