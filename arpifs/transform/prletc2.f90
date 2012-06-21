      SUBROUTINE PRLETC2(KM,KNTMAX,KNDGL,KNDGNH,KNLED1,KNLED3
     &     ,KNSPOLEG,LDIOLPOL,KNBLIOLP,KNIOBFLP,KNIOLPOL
     &     ,KNDGLU,KNPMT,PRW,PNM,PLPBUF,PLEPO)

#ifdef DOC
!**** *PRLETC2* - Prepare Legendre polonomials for direct transform.

!     Purpose.
!     --------
!        Copy the the Legendre polynomials for
!     specific zonal wavenumber M to work arrays. Multiply by
!     Gaussian weights for use in direct transforms.
!     Order of storing is decreasing total wave numbers: one first stores
!     n=KNTMAX+2, then n=KNTMAX+1, then ..., then n=KM+1, then n=KM.

!**   Interface.
!     ----------
!        CALL PRLETC2(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          - KM       : zonal wavenumber.
!          - KNTMAX   : overdimensioned truncation.
!          - KNDGL    : number of Gaussian/Lobatto latitudes, poles
!                       and extra-polar latitudes excluded.
!          - KNDGNH   : kndgnh=kndgl/2 for even kndgl,
!                       kndgnh=(kndgl+1)/2 for odd kndgl.
!          - KNLED1   : first dimension for array PNM: kndgnh+mod(kndgnh,2).
!          - KNLED3   : (kntmax+2)+mod(kntmax+3,2).
!          - KNSPOLEG : second dimension for array PNM.
!          - LDIOLPOL : .T./.F.: IO scheme activated/not activated.
!          - KNBLIOLP : first dimension for PLPBUF.
!                       (different from 1 only if IO scheme is activated,
!                        in this case depends on KNSMAX and KNTMAX).
!          - KNIOBFLP : second dimension for PLPBUF.
!                       (different from 1 only if IO scheme is activated,
!                        in this case depends on the number of tasks).
!          - KNIOLPOL : MIO package file reference for Legendre polynomials.
!          - KNDGLU   : number of "north hemisphere" Gaussian/Lobatto latitudes
!                       where the zonal wave number KM is represented.
!          - KNPMT    : index array for Legendre polynomials array PNM.
!                       gives the index of the element PNM(n=KNTMAX+2,m=KM).
!          - PRW      : Gaussian/Lobatto weights.
!          - PNM      : Legendre polynomials.
!          - PLPBUF   : IO buffer.

!        OUTPUT:
!          - PLEPO    : Legendre polonomial for zonal wavenumber KM.

!        Implicit arguments : none
!        --------------------

!     Externals.   MIOREAD - read routine from MIO package
!     ----------   MIODONE - MIO package
!                  Called by LTINV.

!     Reference.
!     ----------
!        Documentation about spectral transforms.

!     Author.
!     -------
!        K. YESSAD (METEO-FRANCE/CNRM/GMAP) after routine PRLE2 coded by
!        Mats Hamrud and Philippe Courtier  *ECMWF*
!        Version of PRLE2 without common blocks, can be used for any
!        geometry and not necessary the model geometry.

!     Modifications.
!     --------------
!        Original : AUGUST 1996.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
!     INPUT:
      INTEGER,INTENT(IN) :: KM
      INTEGER,INTENT(IN) :: KNTMAX
      INTEGER,INTENT(IN) :: KNDGL
      INTEGER,INTENT(IN) :: KNDGNH
      INTEGER,INTENT(IN) :: KNLED1
      INTEGER,INTENT(IN) :: KNLED3
      INTEGER,INTENT(IN) :: KNSPOLEG
      LOGICAL,INTENT(IN) :: LDIOLPOL
      INTEGER,INTENT(IN) :: KNBLIOLP
      INTEGER,INTENT(IN) :: KNIOBFLP
      INTEGER,INTENT(IN) :: KNIOLPOL
      INTEGER,INTENT(IN) :: KNDGLU
      INTEGER,INTENT(IN) :: KNPMT
      REAL,INTENT(IN) :: PRW(KNDGL)
      REAL,INTENT(IN) :: PNM(KNLED1,KNSPOLEG)
      REAL,INTENT(IN) :: PLPBUF(KNBLIOLP,KNIOBFLP)
!     OUTPUT:
      REAL,INTENT(OUT) :: PLEPO(KNLED3,0:KNLED1)
!     Interface not yet coded.

      ISL=KNDGNH-KNDGLU+1
      ISL=MAX(ISL,1)

      IF(.NOT.LDIOLPOL) THEN

!     ------------------------------------------------------------------

!*       1.    COPY LEGENDRE POLONOMIALS, MULTIPLY BY GAUSSIAN WEIGHTS.
!              --------------------------------------------------------

        DO JN=1,KNTMAX-KM+2
          DO JGL=ISL,KNDGNH
            PLEPO(JN,JGL)=PNM(JGL,KNPMT+JN)*PRW(JGL)
          ENDDO
        ENDDO

      ELSE

!     ------------------------------------------------------------------

!*       2.       READ LEGENDRE POLONOMIALS, MULTIPLY BY GAUSSIAN WEIGHTS.
!                 --------------------------------------------------------

!        Not yet coded for PLEPOTC.

        ILEN=0
        IBUF=0
        IREC=KM+1
        CALL MIOREAD(KNIOLPOL,IREC,ILEN,IBUF,'WAIT')

        IC=0
        DO JN=1,KNTMAX-KM+2
          DO JGL=ISL,KNDGNH
            IC=IC+1
            PLEPO(JN,JGL)=PLPBUF(IC,IBUF)*PRW(JGL)
          ENDDO
        ENDDO
        CALL MIODONE(KNIOLPOL,IREC)

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PRLETC2


