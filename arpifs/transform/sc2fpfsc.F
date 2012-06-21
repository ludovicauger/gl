      SUBROUTINE SC2FPFSC(KGL1,KGL2,PU,PV,KLEV)

!**** *SC2FPFSC* - Division by a*cos(theta) for post-processed wind

!     Purpose.
!     --------
!        In Fourier space divide u and v by a*cos(theta).

!**   Interface.
!     ----------
!        CALL SC2FPFSC(..)

!        Explicit arguments :  KGL1   - first latitude
!        --------------------  KGL2   - last latitude
!                              PU     - u-wind                  (input/output)
!                              PV     - v-wind                  (input/output)
!                              KLEV   - number of post-processing levels

!        Implicit arguments :  RACTHE (YOMLAP) - 1./(a*cos(theta))
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Temperton, 1991, MWR 119 p1303

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 94-04-08
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPROMA
      USE YOMLEG   , ONLY : RACTHE
      USE YOMGEM   , ONLY : NMEN
      USE YOMSC2   , ONLY : NSTABUF

      IMPLICIT LOGICAL (L)
      REAL PU  (NPROMA,KLEV)
      REAL PV  (NPROMA,KLEV)

!     ------------------------------------------------------------------

!*       1.    DIVIDE U V BY A*COS(THETA)
!              --------------------------


      DO JGL=KGL1,KGL2

        DO JLEV=1,KLEV
          DO JLON=NSTABUF(JGL)+1,NSTABUF(JGL)+2*(NMEN(JGL)+1)
            PU(JLON,JLEV)=PU(JLON,JLEV)*RACTHE(JGL)
            PV(JLON,JLEV)=PV(JLON,JLEV)*RACTHE(JGL)
          ENDDO
        ENDDO

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2FPFSC
