      SUBROUTINE REESPESM(KFLSUR,KFIELD,PSPEC,PREEL)

!**** *REESPESM* -Direct transform to Spherical harmonics

!     Purpose.
!     --------
!     Direct transform from grid-point to spectral space.

!**   Interface.
!     ----------
!        *CALL* *REESPESM(KFLSUR,KFIELD,PSPEC,PREEL)

!        Explicit arguments :
!        --------------------
!           KFLSUR                            : first dimension of PSPEC
!           KFIELD                            : number of fields to be transformed
!           PSPEC(KFLSUR,NSPEC2)              : spectral array (output)
!           PREEL(NBDYSZ,KFIELD)              : grid point array (input)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of PREEL layout
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLSUR   ,NSMAX    ,NSPEC2
      USE YOMCT0   , ONLY : NFFTCR   ,LIOLPOL  ,LMESSP
      USE YOMFFT   , ONLY : TRIGS    ,NFAX     ,NFFTW
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,NBDYSZ
      USE YOMIOS   , ONLY : NIOLPOL  ,NBLIOLP  ,NIOBFLP

      IMPLICIT LOGICAL(L)
      REAL PSPEC(KFLSUR,NSPEC2),PREEL(NBDYSZ,KFIELD)
      REAL ZWORK(NDLSUR*NFFTW*NFFTCR)
      REAL ZLPBUF(NBLIOLP,NIOBFLP)
!     ------------------------------------------------------------------

!*       0.    Temporary special treatment for DM version

      IF (LMESSP) THEN
        CALL REESPEDM(KFLSUR,KFIELD,PSPEC,PREEL)
        RETURN
      ENDIF
!     ------------------------------------------------------------------

!*       1.    DIRECT FOURIER TRANSFORMS.
!              --------------------------

      DO JGL=1,NDGL
        CALL FFT99(PREEL(1+NSTAGP(JGL),1),ZWORK,
     &   TRIGS(1,JGL),NFAX(1,JGL),1,NBDYSZ,NLOEN(JGL),KFIELD,-1)
      ENDDO
!     ------------------------------------------------------------------

!     2.    RESET TO 0 OUTSIDE TRUNCATION.
!     ------------------------------------

      DO JGL=1,NDGL
        DO JFIE=1,KFIELD
          DO JM=2*(NMEN(JGL)+1)+1,NLOEN(JGL)+2
            PREEL(JM+NSTAGP(JGL),JFIE)=0.
          ENDDO
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!*       3.    LEGENDRE TRANSFORMS.
!              --------------------


!*       3.1   INITIALIZE IO-SCHEME.
      IF(LIOLPOL) THEN
        IMAXRECS=NSMAX+1
        CALL MIOBUFR(NIOLPOL,NIOBFLP,ZLPBUF,ZLPBUF,NBLIOLP)
        CALL MIOSREC(NIOLPOL,-1,0,IMAXRECS,0,0)
      ENDIF
!*       3.2   TRANSFORM.
      DO JM=0,NSMAX
        CALL LEGDIR(JM,KFLSUR,KFIELD,PSPEC,PREEL,ZLPBUF)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE REESPESM
