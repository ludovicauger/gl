      SUBROUTINE SUCUMF


!     THIS ROUTINE DEFINES DISPOSABLE PARAMETERS FOR MASSFLUX SCHEME

!          M.TIEDTKE         E.C.M.W.F.    2/89

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *INIPHY*



      USE YOECUMF  , ONLY : ENTRPEN  ,ENTRSCV  ,ENTRMID  ,ENTRDD   ,
     &            RMFCTOP  ,RMFCMAX  ,RMFCMIN  ,RMFDEPS  ,RHCDD    ,
     &            RPRCON   ,LMFPEN   ,LMFSCV   ,LMFMID   ,LMFDD    ,
     &            LMFDUDV



!-----------------------------------------------------------------------

!     1.           SPECIFY PARAMETERS FOR MASSFLUX-SCHEME
!                  --------------------------------------


!     ENTRPEN: AVERAGE ENTRAINMENT RATE FOR PENETRATIVE CONVECTION
!     -------

      ENTRPEN=1.0E-4

!     ENTRSCV: AVERAGE ENTRAINMENT RATE FOR SHALLOW CONVECTION
!     -------

      ENTRSCV=3.0E-4

!     ENTRMID: AVERAGE ENTRAINMENT RATE FOR MIDLEVEL CONVECTION
!     -------

      ENTRMID=1.0E-4

!     ENTRDD: AVERAGE ENTRAINMENT RATE FOR DOWNDRAFTS
!     ------

      ENTRDD =2.0E-4

!     RMFCTOP:   RELATIVE CLOUD MASSFLUX AT LEVEL ABOVE NONBUOYANCY LEVE
!     -------

      RMFCTOP=0.33

!     RMFCMAX:   MAXIMUM MASSFLUX VALUE ALLOWED FOR UPDRAFTS ETC
!     -------

      RMFCMAX=1.0

!     RMFCMIN:   MINIMUM MASSFLUX VALUE (FOR SAFETY)
!     -------

      RMFCMIN=1.E-10

!     RMFDEPS:   FRACTIONAL MASSFLUX FOR DOWNDRAFTS AT LFS
!     -------

      RMFDEPS=0.3

!     RPRCON:    COEFFICIENTS FOR DETERMINING CONVERSION FROM CLOUD WATE
!     ------

      RPRCON =2.0E-4

!     NEXT VALUE IS RELATIVE SATURATION IN DOWNDRAFRS
!     BUT IS NO LONGER USED ( FORMULATION IMPLIES SATURATION)
!     -------------------------------------------------------

      RHCDD=1.


!     LOGICAL SWITCHES
!     ----------------

      LMFPEN  =.TRUE.
      LMFSCV  =.TRUE.
      LMFMID  =.TRUE.
      LMFDD   =.TRUE.
      LMFDUDV =.TRUE.


      RETURN
      END SUBROUTINE SUCUMF
