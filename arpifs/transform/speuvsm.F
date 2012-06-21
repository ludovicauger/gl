      SUBROUTINE SPEUVSM(PETPSI,PDIKHI,PU,PV,KFLSUR,KFIELD,KINP,LDPOLE)


!**** *SPEUVSM - Transform from spectral fields to winds in physical space

!     Purpose.
!     --------

!     Compute wind from vorticity/divergence or streamfunction/
!     velocity potential.

!**   Interface.
!     ----------
!        *CALL* *SPEUVSM(PETPSI,PDIKHI,PU,PV,KFLSUR,KFIELD,KINP,LDPOLE)

!        Explicit arguments :
!        --------------------
!           PETPSI                     : vorticity/stream function (input)
!           PDIKHI                     : divergence/vel.pot.       (input)
!           PU                         : u velocity                (output)
!           PV                         : v velocity                (output)
!           KFLSUR                     : first dimension of spectral arrays
!           KFIELD                     : Number of fields
!           KINP                       : KINP=1 - input vor/div
!                                      : KINP=2 - input psi/kai
!           LDPOLE                     : true if pole point requested

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals. LEGVIN - inverse Legendre transform for winds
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
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of PU,PV layout
!        Modified : 95-10-01 MPP Group   Adapted for Message Passing

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDLSUR   ,NSMAX    ,
     &            NSPEC2
      USE YOMLAP   , ONLY : NVALUE   ,RLAPDI
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NFFTCR   ,LIOLPOL  ,LMESSP
      USE YOMFFT   , ONLY : TRIGS    ,NFAX     ,NFFTW
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,NBDYSZ
      USE YOMIOS   , ONLY : NIOLPOL  ,NBLIOLP  ,NIOBFLP

      IMPLICIT LOGICAL(L)


!     ------------------------------------------------------------------

      REAL PETPSI(KFLSUR,NSPEC2)         , PDIKHI(KFLSUR,NSPEC2)
      REAL PU(NBDYSZ,KFIELD)
      REAL PV(NBDYSZ,KFIELD)

      REAL ZETPSI(KFLSUR,NSPEC2)         , ZDIKHI(KFLSUR,NSPEC2)
      REAL ZWORK(NDLSUR*NFFTW*NFFTCR)
      REAL ZLPBUF(NBLIOLP,NIOBFLP)

!     ------------------------------------------------------------------

!*       0.    Temporary special treatment for DM version

      IF (LMESSP) THEN
        CALL SPEUVDM(PETPSI,PDIKHI,PU,PV,KFLSUR,KFIELD,KINP,LDPOLE)
        RETURN
      ENDIF
!     ------------------------------------------------------------------

!*      1.   PREPARE THE FIELDS AND RESOLVE EQ OF POISSON
!            --------------------------------------------


      IF (KINP.EQ.1) THEN

!    INPUT VORTICITY/DIVERGENCE.

        DO JLEV=1,KFIELD
          DO JSP=1,NSPEC2
            ZETPSI(JLEV,JSP) = PETPSI(JLEV,JSP)
            ZDIKHI(JLEV,JSP) = PDIKHI(JLEV,JSP)
          ENDDO
        ENDDO
      ELSEIF(KINP.EQ.2) THEN

!    INPUT STREAMFUNCTION/VELOCITY POTENTIAL.

        DO JLEV=1,KFIELD
          DO JSP=1,NSPEC2
            ZETPSI(JLEV,JSP) = PETPSI(JLEV,JSP)*RLAPDI(NVALUE(JSP))
            ZDIKHI(JLEV,JSP) = PDIKHI(JLEV,JSP)*RLAPDI(NVALUE(JSP))
          ENDDO
        ENDDO

      ELSE
        WRITE(NULOUT,*) ' PB KINP IN SPEUVSM ',KINP
        CALL ABOR1('SPEUVSM: ABOR1 CALLED')
      ENDIF
!     ------------------------------------------------------------------

!*       2.   COMPUTE FOURIER COMPONENTS OF THE WIND
!             --------------------------------------


!*       2.1   INITIALIZE IO-SCHEME.

      IF(LIOLPOL) THEN
        IMAXRECS=NSMAX+1
        CALL MIOBUFR(NIOLPOL,NIOBFLP,ZLPBUF,ZLPBUF,NBLIOLP)
        CALL MIOSREC(NIOLPOL,-1,0,IMAXRECS,0,0)
      ENDIF
!*       2.2   TRANSFORM.

      DO JM=0,NSMAX
        CALL LEGVIN(JM,JM+1,KFLSUR,KFIELD,ZETPSI,ZDIKHI,PU,PV,ZLPBUF,
     &   LDPOLE)
      ENDDO

!      --------------------------------------------------

!*        3.   RESET TO 0 OUTSIDE TRUNCATION
!              -----------------------------

      IF (LDPOLE.AND.NDGSA.LT.1) THEN
        ISL=0
        IEL=NDGL+1
      ELSE
        ISL=1
        IEL=NDGL
      ENDIF
      DO JGL=ISL,IEL
        DO JLEV=1,KFIELD
          DO JM=2*(NMEN(JGL)+1)+1,NLOEN(JGL)+2
            PU(JM+NSTAGP(JGL),JLEV) = 0.
            PV(JM+NSTAGP(JGL),JLEV) = 0.
          ENDDO
        ENDDO
      ENDDO

!      ---------------------------------------------------

!*       4.    INVERSE FOURIER TRANSFORMS
!              --------------------------

      DO JFLD=1,KFIELD
        DO JGL=ISL,IEL
          CALL FFT99(PU(1+NSTAGP(JGL),JFLD),ZWORK,TRIGS(1,JGL),
     &     NFAX(1,JGL),1,NDLSUR,NLOEN(JGL),1,1)
          CALL FFT99(PV(1+NSTAGP(JGL),JFLD),ZWORK,TRIGS(1,JGL),
     &     NFAX(1,JGL),1,NDLSUR,NLOEN(JGL),1,1)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPEUVSM
