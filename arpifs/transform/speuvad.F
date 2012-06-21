      SUBROUTINE SPEUVAD(PETPSI,PDIKHI,PU,PV,KFLSUR,KFIELD,KINP,LDPOLE)


!**** *SPEUVAD - Transform from spectral fields to winds in physical space

!     Purpose.
!     --------

!     Compute wind from vorticity/divergence or streamfunction/
!     velocity potential.

!**   Interface.
!     ----------
!        *CALL* *SPEUVAD(PETPSI,PDIKHI,PU,PV,KFLSUR,KFIELD,KINP,LDPOLE)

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

!     Externals. LEGVINAD - inverse Legendre transform for winds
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
!        Modified : 95-06-06 Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of PU,PV layout
!        Modified : 96-02-20 L.Isaksen   Adapted for Message Passing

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
!DWD    CALL SPEUVDMAD(PETPSI,PDIKHI,PU,PV,KFLSUR,KFIELD,KINP,LDPOLE)
        CALL ABOR1('SPEUVAD not supported with LMESSP=true')
        RETURN
      ENDIF
!      ---------------------------------------------------

!        0.1    Initialization

      ZETPSI(:,:)=0.
      ZDIKHI(:,:)=0.

!*       4.    INVERSE FOURIER TRANSFORMS
!              --------------------------

      IF (LDPOLE.AND.NDGSA.LT.1) THEN
        ISL=0
        IEL=NDGL+1
      ELSE
        ISL=1
        IEL=NDGL
      ENDIF
      DO JFLD=1,KFIELD
        DO JGL=ISL,IEL
          CALL FFT99AD(PU(1+NSTAGP(JGL),JFLD),ZWORK,TRIGS(1,JGL),
     &    NFAX(1,JGL),1,NDLSUR,NLOEN(JGL),1,1)
          CALL FFT99AD(PV(1+NSTAGP(JGL),JFLD),ZWORK,TRIGS(1,JGL),
     &    NFAX(1,JGL),1,NDLSUR,NLOEN(JGL),1,1)
        ENDDO
      ENDDO

!      --------------------------------------------------

!*        3.   RESET TO 0 OUTSIDE TRUNCATION
!              -----------------------------

      DO JGL=ISL,IEL
        DO JLEV=1,KFIELD
          DO JM=2*(NMEN(JGL)+1)+1,NLOEN(JGL)+2
            PU(JM+NSTAGP(JGL),JLEV) = 0.
            PV(JM+NSTAGP(JGL),JLEV) = 0.
          ENDDO
        ENDDO
      ENDDO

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
        CALL LEGVINAD(JM,JM+1,KFLSUR,KFIELD,ZETPSI,ZDIKHI,PU,PV,ZLPBUF,
     &                LDPOLE)
      ENDDO

!     ------------------------------------------------------------------

!*      1.   PREPARE THE FIELDS AND RESOLVE EQ OF POISSON
!            --------------------------------------------

      IF (KINP.EQ.1) THEN

!    INPUT VORTICITY/DIVERGENCE.

        DO JLEV=1,KFIELD
          DO JNM=1,NSPEC2
            PETPSI(JLEV,JNM) = ZETPSI(JLEV,JNM)
            PDIKHI(JLEV,JNM) = ZDIKHI(JLEV,JNM)
          ENDDO
        ENDDO
      ELSEIF(KINP.EQ.2) THEN

!    INPUT STREAMFUNCTION/VELOCITY POTENTIAL.

        DO JLEV=1,KFIELD
          DO JNM=1,NSPEC2
            PETPSI(JLEV,JNM) = ZETPSI(JLEV,JNM)*RLAPDI(NVALUE(JNM))
            PDIKHI(JLEV,JNM) = ZDIKHI(JLEV,JNM)*RLAPDI(NVALUE(JNM))
          ENDDO
        ENDDO

      ELSE
        WRITE(NULOUT,*) ' PB KINP IN SPEUVAD ',KINP
        CALL ABOR1('SPEUVAD: ABOR1 CALLED')
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPEUVAD
