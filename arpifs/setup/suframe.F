      SUBROUTINE SUFRAME(CDMCA,LDPOLE,PMUCEN,PLOCEN,PSTRET,KSTTYP,KSMAX,
     &                   KDGL,KDLON,KLOEN,KMEN,PMU,LDGARD,KFLEV,PVP00,
     &                   PVALH,PVBH)

#ifdef DOC

!**** *SUFRAME* - Set up the frame of ARPEGE file

!     Purpose.   Initialize the frame of ARPEGE file
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUFRAME*

!        Explicit arguments :
!        --------------------
!     CDMCA : name of the frame
!     LDPOLE: .TRUE. if poles are written
!     PMUCEN: Sine of the latitude of the pole of interest
!     PLOCEN: longitude of the pole of interest
!     PSTRET: stretching factor
!     KSTTYP: type of transformation
!     KSMAX : truncation
!     KDGL  : number of latitudes
!     KDLON : number of longitude
!     KLOEN : number of points on each latitude row
!     KMEN  : max. zonal wave number for each latitude row
!     PMU   : Sine of latitudes of the Gaussian grid
!     LDGARD: .TRUE. if the frame should be kept after closing the last file
!     KFLEV : number of vertical levels
!     PVP00 : ref. pressure
!     PVALH : vertical function A
!     PVBH  : vertical function B

!        Implicit arguments : None.
!        --------------------

!     Method.
!     -------

!     Externals : FACADE
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 94-04-29 from SUOPH
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      CHARACTER*16 CDMCA
      INTEGER KLOEN((KDGL+1)/2),KMEN((KDGL+1)/2)
      REAL PMU((KDGL+1)/2), PVALH(0:KFLEV), PVBH(0:KFLEV)

      REAL ZSINLA((KDGL+1)/2)
      INTEGER INLOPA((KDGL+1)/2),INOZPA((KDGL+1)/2)
      REAL ZSINLB(0:(KDGL+1)/2)
      INTEGER INLOPB(0:(KDGL+1)/2),INOZPB(0:(KDGL+1)/2)
      REAL ZVALH(2),ZVBH(2)

!*       1.   DEFINE THE FRAME

      ZSLAPO = PMUCEN
      ZCLOPO = COS(PLOCEN)
      ZSLOPO = SIN(PLOCEN)
      ZCODIL = PSTRET
      ITYPTR = KSTTYP
      ITRONC = KSMAX
      INLATI = KDGL
      INXLON = KDLON
      IDGNH  = (KDGL+1)/2
      IF (LDPOLE) THEN
        INLATI = KDGL+2
        INLOPB(0) = KLOEN(1)
        INOZPB(0) = KMEN(1)
        ZSINLB(0) = 1.
        DO JGL=1,IDGNH
          INLOPB(JGL) = KLOEN(JGL)
          INOZPB(JGL) = KMEN(JGL)
          ZSINLB(JGL) = PMU(JGL)
        ENDDO
        IF (KFLEV.GT.1) THEN
          CALL FACADE(CDMCA,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,
     &     INLATI,INXLON,INLOPB,INOZPB,ZSINLB,KFLEV,PVP00,
     &     PVALH,PVBH,LDGARD)
        ELSE
          ZVALH(1) = 0.
          ZVALH(2) = 0.
          ZVBH(1) = 0.
          ZVBH(2) = 1.
          CALL FACADE(CDMCA,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,
     &     INLATI,INXLON,INLOPB,INOZPB,ZSINLB,KFLEV,PVP00,
     &     ZVALH,ZVBH,LDGARD)
        ENDIF
      ELSE
        DO JGL=1,IDGNH
          INLOPA(JGL) = KLOEN(JGL)
          INOZPA(JGL) = KMEN(JGL)
          ZSINLA(JGL) = PMU(JGL)
        ENDDO
        IF (KFLEV.GT.1) THEN
          CALL FACADE(CDMCA,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,
     &     INLATI,INXLON,INLOPA,INOZPA,ZSINLA,KFLEV,PVP00,
     &     PVALH,PVBH,LDGARD)
        ELSE
          ZVALH(1) = 0.
          ZVALH(2) = 0.
          ZVBH(1) = 0.
          ZVBH(2) = 1.
          CALL FACADE(CDMCA,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,
     &     INLATI,INXLON,INLOPA,INOZPA,ZSINLA,KFLEV,PVP00,
     &     ZVALH,ZVBH,LDGARD)
        ENDIF
      ENDIF

! -------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUFRAME


