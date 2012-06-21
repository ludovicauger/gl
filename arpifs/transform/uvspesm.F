      SUBROUTINE UVSPESM(PETPSI,PDIKHI,PU,PV,KFLSUR,KFIELD,KOUTP)

!**** *UVSPESM -- Compute vorticity and divergence from u and v

!     Purpose.
!     --------
!     Compute vorticity and divergence or psi and khi
!       from u and v

!**   Interface.
!     ----------
!        *CALL* *UVSPESM(PETPSI,PDIKHI,PU,PV,KFLSUR,KFIELD,KOUTP)

!        Explicit arguments :
!        --------------------
!           PETPSI                     : vorticity/stream function (output)
!           PDIKHI                     : divergence/vel.potential  (output)
!           PU                         : u velocity (input)
!           PV                         : v velocity (input)
!           KFLSUR                     : first dimension of spectral arrays
!           KFIELD                     : Number of fields
!           KOUTP                      : KOUTP=1 output vor/div
!                                      : KOUTP=2 outpute phi/kai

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
!        Documentation ARPEGE


!     Author.
!     -------
!        Yves Bouteloup  *EERM/CRMD*

!     Modifications.
!     --------------
!        Original : 90-10-15
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of PREEL layout
!        Modified : 97-06-11 K.YESSAD   - Call of UVSPEDM if DM.
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLSUR   ,NSMAX    ,NSPEC2
      USE YOMLAP   , ONLY : NVALUE   ,RLAPIN
      USE YOMCT0   , ONLY : NFFTCR   ,LIOLPOL  ,LMESSP
      USE YOMFFT   , ONLY : TRIGS    ,NFAX     ,NFFTW
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
      USE YOMIOS   , ONLY : NIOLPOL  ,NBLIOLP  ,NIOBFLP

      IMPLICIT LOGICAL(L)

      REAL PETPSI(KFLSUR,NSPEC2),PDIKHI(KFLSUR,NSPEC2)
      REAL PU(NBDYSZ,KFIELD),PV(NBDYSZ,KFIELD)
      REAL ZU(NBDYSZ,KFIELD),ZV(NBDYSZ,KFIELD)

      REAL ZWORK(NDLSUR*NFFTW*NFFTCR)
      REAL ZLPBUF(NBLIOLP,NIOBFLP)

!     ------------------------------------------------------------------

!*       0.    Temporary special treatment for DM version

      IF (LMESSP) THEN
        CALL UVSPEDM(PETPSI,PDIKHI,PU,PV,KFLSUR,KFIELD,KOUTP)
        RETURN
      ENDIF

!     ------------------------------------------------------------------

!*       1.    PREPARE THE FIELDS.


      ZU(:,:)=PU(:,:)
      ZV(:,:)=PV(:,:)

!     ------------------------------------------------------------------

!*       2.    DIRECT FOURIER TRANSFORMS.
!              --------------------------

      DO JFLD=1,KFIELD
        DO JGL=1,NDGL
          CALL FFT99(ZU(1+NSTAGP(JGL),JFLD),ZWORK,
     &     TRIGS(1,JGL),NFAX(1,JGL),1,NDLSUR,NLOEN(JGL),1,-1)
          CALL FFT99(ZV(1+NSTAGP(JGL),JFLD),ZWORK,
     &     TRIGS(1,JGL),NFAX(1,JGL),1,NDLSUR,NLOEN(JGL),1,-1)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       3.    COMPUTE SPECTRAL VORTICITY AND DIVERGENCE
!              -----------------------------------------


!*       3.1   INITIALIZE IO-SCHEME.

      IF(LIOLPOL) THEN
        IMAXRECS=NSMAX+1
        CALL MIOBUFR(NIOLPOL,NIOBFLP,ZLPBUF,ZLPBUF,NBLIOLP)
        CALL MIOSREC(NIOLPOL,-1,0,IMAXRECS,0,0)
      ENDIF

!*       3.2   TRANSFORM.

      DO JM=0,NSMAX
        CALL LEGVDI(JM,JM+1,KFLSUR,KFIELD,PETPSI,PDIKHI,ZU,ZV,ZLPBUF)
      ENDDO

!     ------------------------------------------------------------------

!*       4.    UPDATE FIELDS AND RESOLVE EQ OF POISSON
!              ---------------------------------------

      IF (KOUTP.EQ.2) THEN
        DO JLEV=1,KFIELD
          DO JSP=1,NSPEC2
            PETPSI(JLEV,JSP) = PETPSI(JLEV,JSP)*RLAPIN(NVALUE(JSP))
            PDIKHI(JLEV,JSP) = PDIKHI(JLEV,JSP)*RLAPIN(NVALUE(JSP))
          ENDDO
        ENDDO    
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE UVSPESM
