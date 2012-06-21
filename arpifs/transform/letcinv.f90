      SUBROUTINE LETCINV(KM,KFC,KNSMAX,KNDGNH,KNLEI1,KNLEI3,KNLEI4
     &           ,KNDGLU
     &           ,PLEPO,PIA,PAOA1,PSOA1)

#ifdef DOC

!**** *LETCINV* - Inverse Legendre transform.
!                 Version of LEINV without common blocks, can be used
!                 for a geometry different from the model geometry.

!     Purpose.
!     --------
!        Inverse Legendre tranform of all variables.

!**   Interface.
!     ----------
!        *CALL* *LETCINV(...)*

!        Explicit arguments :
!        --------------------

!          INPUT:
!            KM          - zonal wavenumber.
!            KFC         - number of fields to tranform.
!            KNSMAX      - truncation.
!            KNDGNH      - half of the even integer > or = the number
!                          of Gaussian/Lobatto latitudes.
!            KNLEI1      - first dimension of output array PIA.
!            KNLEI3      - first dimension for array PLEPO: currently equal to
!                          kndgnh+mod(kndgnh+2,2).
!            KNLEI4      - second dimension for array PLEPO: currently equal to
!                          knsmax+2.
!            KNDGLU      - number of "north hemisphere" Gaussian/Lobatto 
!                          latitudes where the zonal wave number KM is 
!                          represented.
!            PLEPO       - Legendre polonomials for zonal wavenumber KM.
!            PIA         - spectral components to be transformed for 
!                          zonal wavenumber KM.

!          OUTPUT:
!            PAOA1       - antisymmetric part of Fourier
!                          fields for zonal wavenumber KM.
!            PSOA1       - symmetric part of Fourier
!                          fields for zonal wavenumber KM.

!        Explicit arguments :
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!        Calls MXMAOP
!        Is called by LTINV.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-27
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : AUGUST 96 by K. YESSAD:
!          - provisional duplication into LETCINV.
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
      INTEGER,INTENT(IN) :: KNSMAX
      INTEGER,INTENT(IN) :: KNDGNH
      INTEGER,INTENT(IN) :: KNLEI1
      INTEGER,INTENT(IN) :: KNLEI3
      INTEGER,INTENT(IN) :: KNLEI4
      INTEGER,INTENT(IN) :: KNDGLU
      REAL,INTENT(IN) :: PLEPO(0:KNLEI3,KNLEI4)
      REAL,INTENT(IN) :: PIA(KNLEI1,KFC)
!     OUTPUT:
      REAL,INTENT(OUT) :: PAOA1(0:KNLEI3,KFC)
      REAL,INTENT(OUT) :: PSOA1(0:KNLEI3,KFC)
!     Interface not yet coded.

!     ------------------------------------------------------------------

!*       1.       PERFORM LEGENDRE TRANFORM.
!                 --------------------------

!*       1.1      PREPARATIONS.

      IA=1+MOD(KNSMAX-KM+2,2)
      IS=1+MOD(KNSMAX-KM+1,2)
      ILA=(KNSMAX-KM+2)/2
      ILS=(KNSMAX-KM+3)/2
      ISL=MAX(KNDGNH-KNDGLU+1,1)
      ILEI3P1=KNLEI3+1

      IF(KM.EQ.0)THEN
        ISKIP=2
        IFC=KFC/2
        DO J1=2,KFC,2
          DO JGL=ISL,KNDGNH
            PSOA1(JGL,J1)=0.
            PAOA1(JGL,J1)=0.
          ENDDO
        ENDDO
      ELSE
        ISKIP=1
        IFC=KFC
      ENDIF

!*       1.2      ANTISYMMETRIC PART.

      IDGLU=MIN(KNDGNH,KNDGLU)
      CALL MXMAOP(PLEPO(ISL,IA),1,2*ILEI3P1,PIA(1+IA,1),2,
     &            KNLEI1*ISKIP,PAOA1(ISL,1),1,ILEI3P1*ISKIP,
     &            IDGLU,ILA,IFC)

!*       1.3      SYMMETRIC PART.

      CALL MXMAOP(PLEPO(ISL,IS),1,2*ILEI3P1,PIA(1+IS,1),2,
     &            KNLEI1*ISKIP,PSOA1(ISL,1),1,ILEI3P1*ISKIP,
     &            IDGLU,ILS,IFC)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LETCINV


