      SUBROUTINE LETCDIR(KM,KFC,KNTMAX,KNDGNH,KNLED1,KNLED3,KNLED4
     &                  ,KNDGLU
     &                  ,PLEPO,PAIA,PSIA,POA1)

#ifdef DOC

!**** *LETCDIR* - Direct Legendre transform.
!                 Version of LEDIR without common blocks, can be used
!                 for a geometry different from the model geometry.

!     Purpose.
!     --------
!        Direct Legendre tranform of all variables.

!**   Interface.
!     ----------
!        CALL LETCDIR(...)

!        Explicit arguments :
!        --------------------
!          INPUT:
!            KM          - zonal wavenumber.
!            KFC         - number of fields to tranform.
!            KNTMAX      - overdimensioned truncation.
!            KNDGNH      - half of the even integer > or = the number
!                          of Gaussian/Lobatto latitudes.
!            KNLED1      - first dimension of array PAIA and PSIA.
!                          second dimension for array PLEPO.
!                          currently equal to kndgnh+mod(kndgnh,2).
!            KNLED3      - first dimension for array PLEPO: currently equal to
!                          (kntmax+2)+mod(kntmax+3,2).
!            KNLED4      - first dimension of output array POA1.
!                          currently equal to (kntmax+3)+mod(kntmax+4,2).
!            KNDGLU      - number of "north hemisphere" Gaussian/Lobatto
!                          latitudes where the zonal wave number KM is
!                          represented.
!            PLEPO       - Legendre polonomials for zonal wavenumber KM.
!            PAIA        - antisymmetric part of Fourier
!                          fields for zonal wavenumber KM.
!            PSIA        - symmetric part of Fourier
!                          fields for zonal wavenumber KM.

!          OUTPUT:
!            POA1        - spectral components after transformation for
!                          zonal wavenumber KM.

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!        Calls MXMAOP.
!        Called by LTDIR.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-01-28
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 93-03-19 D. Giard - NTMAX instead of NSMAX
!        Modified : AUGUST 96 by K. YESSAD:
!          - provisional duplication into LETCDIR.
!          - put all necessary common variables into dummy arguments
!            to allow use of this routine with a truncation different
!            from the model one.
!          - rewriting according to F90 norms.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)
!     INPUT:
      INTEGER,INTENT(IN) :: KM
      INTEGER,INTENT(IN) :: KFC
      INTEGER,INTENT(IN) :: KNTMAX
      INTEGER,INTENT(IN) :: KNDGNH
      INTEGER,INTENT(IN) :: KNLED1
      INTEGER,INTENT(IN) :: KNLED3
      INTEGER,INTENT(IN) :: KNLED4
      INTEGER,INTENT(IN) :: KNDGLU
      REAL,INTENT(IN) :: PLEPO(KNLED3,0:KNLED1)
      REAL,INTENT(IN) :: PAIA(0:KNLED1,KFC)
      REAL,INTENT(IN) :: PSIA(0:KNLED1,KFC)
!     OUTPUT:
      REAL,INTENT(OUT) :: POA1(KNLED4,KFC)
!     Interface not yet coded.

!     ------------------------------------------------------------------

!*       1.       PERFORM LEGENDRE TRANFORM.
!                 --------------------------

!*       1.1      PREPARATIONS.

      IA=1+MOD(KNTMAX-KM+2,2)
      IS=1+MOD(KNTMAX-KM+1,2)
      ILA=(KNTMAX-KM+2)/2
      ILS=(KNTMAX-KM+3)/2
      ISL=MAX(KNDGNH-KNDGLU+1,1)
      ILED1P1=KNLED1+1

      IF(KM.EQ.0)THEN
        ISKIP=2
        IFC=KFC/2
      ELSE
        ISKIP=1
        IFC=KFC
      ENDIF

!*       1.2      ANTISYMMETRIC PART.

      IDGLU=MIN(KNDGNH,KNDGLU)
      CALL MXMAOP(PLEPO(IA,ISL),2,KNLED3,PAIA(ISL,1),1,ILED1P1*ISKIP
     &   ,POA1(IA,1),2,KNLED4*ISKIP,ILA,IDGLU,IFC)

!*       1.3      SYMMETRIC PART.

      CALL MXMAOP(PLEPO(IS,ISL),2,KNLED3,PSIA(ISL,1),1,ILED1P1*ISKIP
     &    ,POA1(IS,1),2,KNLED4*ISKIP,ILS,IDGLU,IFC)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LETCDIR


