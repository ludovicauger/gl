      SUBROUTINE SPEREESM(KFLSUR,KFIELD,PSPEC,PREEL)

!**** *SPEREESM* -Inverse transform to Grid-point space

!     Purpose.
!     --------
!     Transform from Spectral space to grid-point space.

!**   Interface.
!     ----------
!        *CALL* *SPEREESM(...)

!        Explicit arguments :
!        --------------------
!           KFLSUR                            : first dimension of PSPEC
!           KFIELD                            : number of fields to be transformed
!           PSPEC(KFLSUR,NSPEC2)              : spectral input array
!           PREEL(NBDYSZ,KFIELD)              : grid point output array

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
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of dummy argument LDPOLE, and code under LDPOLE.
!         - removal of LDPOLE in 'CALL SPEREEDM', 'CALL LEGINV'.
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDLSUR   ,NSMAX    ,
     &            NSPEC2
      USE YOMCT0   , ONLY : NFFTCR   ,LIOLPOL  ,LMESSP
      USE YOMFFT   , ONLY : TRIGS    ,NFAX     ,NFFTW
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,NBDYSZ
      USE YOMIOS   , ONLY : NIOLPOL  ,NBLIOLP  ,NIOBFLP

      IMPLICIT LOGICAL(L)
      REAL PSPEC(KFLSUR,NSPEC2),PREEL(NBDYSZ,KFIELD)
      REAL ZWORK(NDLSUR*NFFTW*NFFTCR)
      REAL ZLPBUF(NBLIOLP,NIOBFLP)
!      -----------------------------------------------------------

!*       0.    Temporary special interface to DM version

      IF (LMESSP) THEN
        CALL SPEREEDM(KFLSUR,KFIELD,PSPEC,PREEL)
        RETURN
      ENDIF 
!     ------------------------------------------------------------------

!     1.    LEGENDRE TRANSFORMS.
!     --------------------------


!*       1.1   INITIALIZE IO-SCHEME.
      IF(LIOLPOL) THEN
        IMAXRECS=NSMAX+1
        CALL MIOBUFR(NIOLPOL,NIOBFLP,ZLPBUF,ZLPBUF,NBLIOLP)
        CALL MIOSREC(NIOLPOL,-1,0,IMAXRECS,0,0)
      ENDIF
!*       1.2   TRANSFORM.
      DO JM=0,NSMAX
        CALL LEGINV(JM,KFLSUR,KFIELD,PSPEC,PREEL,ZLPBUF)
      ENDDO
!     ------------------------------------------------------------------

!     2.    RESET TO 0 OUTSIDE TRUNCATION.
!     ------------------------------------

      ISL=1
      IEL=NDGL
      DO JGL=ISL,IEL
        DO JFIE=1,KFIELD
          DO JM=2*(NMEN(JGL)+1)+1,NLOEN(JGL)+2
            PREEL(JM+NSTAGP(JGL),JFIE)=0.
          ENDDO
        ENDDO
      ENDDO
      DO JGL=ISL,IEL
        DO JFIE=1,KFIELD
          PREEL(0+NSTAGP(JGL),JFIE)=0.
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!     3.    INVERSE FOURIER TRANSFORMS.
!     ---------------------------------

      DO JGL=ISL,IEL
        CALL FFT99(PREEL(1+NSTAGP(JGL),1),ZWORK,
     &   TRIGS(1,JGL),NFAX(1,JGL),1,NBDYSZ,NLOEN(JGL),KFIELD,1)
      ENDDO
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPEREESM
