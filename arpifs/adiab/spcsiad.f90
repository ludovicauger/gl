      SUBROUTINE SPCSIAD(CDCONF,KM,KSTA,KEND,LDONEM,KSPEC2V,PSPVORG,
     &                   PSPDIVG,PSPTG,PSPSPG)


      USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF
      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
      USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LTWOTL   ,LSIDG    ,
     &            LSITRIC
      USE YOMDYN   , ONLY : SCGMAP   ,SIMO     ,SIMI     ,SIVP     ,
     &            SIHEG    ,SIHEG2   ,TDT      ,BETADT   ,VESL     ,
     &            XIDT     ,LIMPF
      USE YOMLAP   , ONLY : NVALUE   ,NSE0     ,RLAPDI   ,RLAPIN
      USE YOMGEM   , ONLY : RSTRET
      USE YOMNMIA  , ONLY : LNMIRQ
      USE YOMVAR   , ONLY : LJC
      USE YOMJG    , ONLY : LFGNMI

#ifdef DOC

!**** *SPCSIAD* - SPECTRAL SPACE SEMI-IMPLICIT COMPUTATIONS - ADJOINT

!               Caution! Only works for a triangular truncation, i.e.
!                        NASRN(n)=n.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCSIAD(..)

!        Explicit arguments :  CDCONF  - configuration (see doc.)
!        --------------------  KM      - Zonal wavenumber 
!                              KSTA    - First column processed
!                              KEND    - Number of columns processed
!                              LDONEM  - T if only one m if processed
!                              KSPEC2V - Wave dimensioning 
!                              PSPVORG - Vorticity columns
!                              PSPDIVG - Divergence columns
!                              PSPTG   - Temperature columns
!                              PSPSPG  - Surface Pressure

!     Method.
!     -------

!     Externals.
!     ----------
!        Calls SITNUAD,SIGAMAD,MXMAOP,MXTURE,MXTURS,MXPTMA.
!        Called by SPCMAD.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud, Jean-Noel Thepaut and Philippe Courtier (ECMWF)

!     Modifications.
!     --------------
!        Original : 87-11-24 (in the good old days spcsiad.F was part 
!                             of spcad.F)
!        Adjoint of the semi-implicit part: 89-12-12
!        K. YESSAD (03-1994): multitasking on zonal wave number.
!                             semi-implicit scheme with not reduced divergence.
!                             different coefficients for T and q diffusions.
!                             unified horizontal diffusions.
!                             CDCONF='I'.
!                             content of SPHDGAD put into SPCAD.
!        K. YESSAD (APRIL 1994): Unified horizontal diffusion scheme.
!        K. YESSAD (MARCH 1995):
!            - Real/imag parts stored in conventional order in work arrays
!              as it is already made in SPC.
!            - Use new array NSE0 (of YOMLAP) to define IS0.
!        L. Isaksen 95-06-06  Reordering of spectral arrays
!        K. YESSAD (NOV 1995): removal of HDC horizontal diffusion scheme.
!        L. Isaksen 96-05-05  NFLEV --> NFLEVG for consistency only
!        M.Tolstykh 96-10-14 Fourier space horizontal diffusion
!        L.Isaksen 96-12-12 Merged with message passing version.
!                           Renamed and recoded.
!        C. Temperton 97-02-24: modified first timestep when XIDT>0
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

      CHARACTER*1,INTENT(IN) :: CDCONF
      INTEGER,INTENT(IN) :: KM,KSTA,KEND
      LOGICAL,INTENT(IN) :: LDONEM
      REAL,INTENT(INOUT) :: PSPVORG (:,:)
      REAL,INTENT(INOUT) :: PSPDIVG (:,:)
      REAL,INTENT(INOUT) :: PSPTG   (:,:)
      REAL,INTENT(INOUT) :: PSPSPG  (:)
! === END OF INTERFACE BLOCK ===

      REAL ZZSPVORG(NFLEVG,KSTA:KEND)
      REAL ZZSPDIVG(NFLEVG,KSTA:KEND)
      REAL ZZSPTG  (NFLEVG,KSTA:KEND)
      REAL ZZSPSPG (       KSTA:KEND)

      REAL ZSDIV  (NFLEVG,KSTA:KEND)
      REAL ZHELP  (NFLEVG,KSTA:KEND)
      REAL ZST    (NFLEVG,KSTA:KEND)
      REAL ZSP    (       KSTA:KEND)
      REAL ZSDIVP (NFLEVG,KSTA:KEND)
      REAL ZSPDIVP(NFLEVG,KSTA:KEND)

      REAL ZSDIVPL (NFLEVG,KM:NSMAX,2)
      REAL ZSPDIVPL(NFLEVG,KM:NSMAX,2)

      REAL ZALPHA(KM:NSMAX+1)
      REAL ZDENIM(KM:NSMAX+1)
      REAL ZEPSI(KM:NSMAX)
      REAL ZFPLUS(KM:NSMAX+1)
      REAL ZFMINUS(KM:NSMAX+1)

! Check if adjoint code exists for the chosen configuration

      IF (LIMPF.OR.LSITRIC.OR.LTWOTL) CALL ABOR1(
     &     'SPCSIAD: OPTION NOT SUPPORTED')

! ---------------------------------------------------------------

! The use of nvalue must match the definition in sulap.F

      IF(NCONF.EQ.1.OR.NCONF.EQ.101.OR.(NCONF.EQ.151.AND.LNMIRQ)
     &   .OR.(NCONF.EQ.151..AND.LJC).OR.(NCONF/100.EQ.1.AND.LFGNMI)
     &   .OR.NCONF.EQ.131
     &   .OR.NCONF.EQ.301.OR.NCONF.EQ.351.OR.NCONF.EQ.401
     &   .OR.NCONF.EQ.501.OR.NCONF.EQ.601.OR.NCONF.EQ.801)THEN

        IF (LDONEM) THEN
          IOFF=NPTRSVF(MYSETV)-1
        ELSE
          IOFF=NPTRSV(MYSETV)-1
        ENDIF
        ISPCOL=KEND-KSTA+1

!       To avoid interface blocks we copy data to local arrays

        IF (LIMPF) ZZSPVORG(1:NFLEVG,KSTA:KEND)
     &   =PSPVORG(1:NFLEVG,KSTA:KEND)
        ZZSPDIVG(1:NFLEVG,KSTA:KEND)=PSPDIVG(1:NFLEVG,KSTA:KEND)
        ZZSPTG  (1:NFLEVG,KSTA:KEND)=PSPTG  (1:NFLEVG,KSTA:KEND)
        ZZSPSPG (  KSTA:KEND)=PSPSPG (  KSTA:KEND)

        IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'I') THEN


!*       1.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS.
!              ------------------------------------

!*        1.1  Preliminary initialisations.

          IF (LSLAG) THEN
            IF (LTWOTL) THEN
              ZBDT=(1.+VESL)*0.5*TDT*BETADT*(1.0+XIDT)
            ELSE
              ZBDT=(1.+VESL)*0.5*TDT*BETADT
            ENDIF
          ELSE
            ZBDT=0.5*TDT*BETADT
          ENDIF
          ZBDT2=(ZBDT*RSTRET)**2

          ZHELP(:,:)=0.
          ZST(:,:)=0.
          ZSP(:)=0.

!*       1.4  Increment Temperature and surface pressure

          DO JSP=KSTA,KEND
            ZSP(JSP)=ZSP(JSP)-ZBDT*ZZSPSPG(JSP)
          ENDDO
          DO JLEV=1,NFLEVG
            DO JSP=KSTA,KEND
              ZST(JLEV,JSP)=ZST(JLEV,JSP)-ZBDT*ZZSPTG(JLEV,JSP)
            ENDDO
          ENDDO

!*       1.3  Solve Helmholtz equation

!        If LSIDG, adjoint of following operation:
!          (GM**2 * DIVprim(t+dt)) --> [ tau * (GM**2 * DIVprim(t+dt)) ]
!                                  and [  nu * (GM**2 * DIVprim(t+dt)) ]
!        or if not LSIDG, adjoint of following operation:
!          (GMBAR**2 * DIVprim(t+dt)) --> [ tau * (GMBAR**2 * DIVprim(t+dt)) ]
!                                     and [  nu * (GMBAR**2 * DIVprim(t+dt)) ]
          CALL SITNUAD(1,NFLEVG,ZHELP,ZST,ZSP,ISPCOL)
          IF (LSIDG) THEN

            ZSPDIVPL(:,:,:)=0.
            ZSDIVPL(:,:,:)=0.

            DO JN=KM,NSMAX
              ISE=KSTA+2*(JN-KM)
              ZSPDIVPL(:,JN,1:2)=ZHELP(:,ISE:ISE+1)
            ENDDO

            IS0=NSE0(KM)
            IS02=0
            II=MIN(KM,1)+1

!           Adjoint of:
!           ZSPDIV=(DIVprim(t+dt)) --> ZHELP=(GM**2 * DIVprim(t+dt)) .
            CALL MXPTMA(NSMAX+1-KM,NFLEVG,NFLEVG,II,SCGMAP(IS0+1,1),
     &        SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),
     &        SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),
     &        ZSPDIVPL,ZSDIVPL)

            DO JN=KM,NSMAX
              ISE=KSTA+2*(JN-KM)
              ZHELP(:,ISE:ISE+1)=ZSDIVPL(:,JN,1:2)
            ENDDO

            DO JLEV=1,NFLEVG
              DO JSP=KSTA,KEND
                ZZSPDIVG(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)+ZHELP(JLEV,JSP)
              ENDDO
            ENDDO

          ELSE

!           Adjoint of:
!        ZSPDIV=(DIVprim(t+dt)) --> ZPSPDIVG=(GMBAR**2 * DIVprim(t+dt)).

            DO JLEV=1,NFLEVG
              DO JSP=KSTA,KEND
                ZZSPDIVG(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)+
     &                            ZHELP(JLEV,JSP)*RSTRET*RSTRET
              ENDDO
            ENDDO
          ENDIF


!         Vertical eigenmodes space --> current space.

          CALL MXMAOP(SIMO,NFLEVG,1,ZZSPDIVG,1,NFLEVG,ZSPDIVP,1,NFLEVG,
     &                NFLEVG,NFLEVG,ISPCOL)

          IF (LSIDG) THEN

!             Adjoint of: inversion of two tridiagonal systems
!                (Helmholtz equation) --> (SIMI*DIVprim(t+dt)).

            DO JN=KM,NSMAX
              ISE=KSTA+2*(JN-KM)
              ZSPDIVPL(:,JN,1:2)=ZSPDIVP(:,ISE:ISE+1)
            ENDDO

            IF (KM.GT.0) THEN
!             Inversion of a symmetric matrix: we keep the same
!              LU decomposition as in SPC.
              CALL MXTURS(NSMAX+1-KM,NFLEVG,NFLEVG,II,
     &         SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3),
     &         ZSPDIVPL,ZSDIVPL)
            ELSEIF (KM.EQ.0) THEN
!             Inversion of a non symmetric matrix: the decomposition
!              LU in the direct code gives here a decomposition
!              transp(U)*transp(L).
              CALL MXTURE(NSMAX+1-KM,NFLEVG,NFLEVG,II,-3,.TRUE.,
     &         SIHEG(1,IS0+1,1),SIHEG2(1,IS02+1,2),
     &         SIHEG2(1,IS02+1,3),ZSPDIVPL,ZSDIVPL)
              CALL MXTURE(NSMAX+1-KM,NFLEVG,NFLEVG,II,2,.FALSE.,
     &         SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3),
     &         ZSPDIVPL,ZSDIVPL)
            ENDIF

            DO JN=KM,NSMAX
              ISE=KSTA+2*(JN-KM)
              ZSDIVP(:,ISE:ISE+1)=ZSDIVPL(:,JN,1:2)
            ENDDO
          ELSE

!           Inversion of a diagonal system (Helmholtz equation)
!            --> (SIMI*DIVprim(t+dt)).

            DO JLEV=1,NFLEVG
              DO JSP=KSTA,KEND
                ZSDIVP(JLEV,JSP)=ZSPDIVP(JLEV,JSP)
     &          /(1.-ZBDT2*SIVP(JLEV)*RLAPDI(NVALUE(JSP+IOFF)))
              ENDDO
            ENDDO
          ENDIF

!         Current space --> vertical eigenmodes space.

          CALL MXMAOP(SIMI,NFLEVG,1,ZSDIVP,1,NFLEVG,ZSDIV,1,NFLEVG,
     &                NFLEVG,NFLEVG,ISPCOL)

!*      2.2  Computes right-hand side of Helmholtz equation.

          IF (LSIDG) THEN
            IF (KM.GT.0) THEN
              DO JLEV=1,NFLEVG
                DO JSP=KSTA,KEND
                  IN=NVALUE(JSP+IOFF)
                  ZZSPDIVG(JLEV,JSP)=RLAPIN(IN)*ZSDIV(JLEV,JSP)
                  ZSDIV(JLEV,JSP)=-ZBDT*ZSDIV(JLEV,JSP)
                ENDDO
              ENDDO
            ELSE
              DO JLEV=1,NFLEVG
                DO JSP=KSTA,KEND
                  IN=NVALUE(JSP+IOFF)
                  ZZSPDIVG(JLEV,JSP)=ZSDIV(JLEV,JSP)
                  ZSDIV(JLEV,JSP)=-ZBDT*RLAPDI(IN)*ZSDIV(JLEV,JSP)
                ENDDO
              ENDDO
            ENDIF
          ELSE
            DO JLEV=1,NFLEVG
              DO JSP=KSTA,KEND
                IN=NVALUE(JSP+IOFF)
                ZZSPDIVG(JLEV,JSP)=ZSDIV(JLEV,JSP)
                ZSDIV(JLEV,JSP)=-ZBDT*RLAPDI(IN)*ZSDIV(JLEV,JSP)
              ENDDO
            ENDDO
          ENDIF


!*        1.2  Computes right-hand side of Helmholtz equation.

          CALL SIGAMAD(1,NFLEVG,ZSDIV,ZZSPTG,ZZSPSPG,ISPCOL)
!     ------------------------------------------------------------------

        ENDIF

        IF (LIMPF) PSPVORG(1:NFLEVG,KSTA:KEND)
     &   =ZZSPVORG(1:NFLEVG,KSTA:KEND)
        PSPDIVG(1:NFLEVG,KSTA:KEND)=ZZSPDIVG(1:NFLEVG,KSTA:KEND)
        PSPTG  (1:NFLEVG,KSTA:KEND)=ZZSPTG  (1:NFLEVG,KSTA:KEND)
        PSPSPG (  KSTA:KEND)=ZZSPSPG (  KSTA:KEND)

      ENDIF

      RETURN
      END SUBROUTINE SPCSIAD
