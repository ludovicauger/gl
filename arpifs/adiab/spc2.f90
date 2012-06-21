      SUBROUTINE SPC2(CDCONF,KM)


      USE YOMDIM   , ONLY : NSMAX
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPSP
      USE YOMCT0   , ONLY : NCONF    ,NOPGMR   ,LSLAG    ,LSIDG    ,
     &            LTWOTL
      USE YOMCST   , ONLY : ROMEGA
      USE YOMDYN   , ONLY : RDIVOR   ,RDIDIV   ,RDISP    ,RDHU     ,
     &            SCGMAP   ,SIVP     ,SIHEG    ,SIHEG2   ,TDT      ,
     &            BETADT   ,REFGEO   ,VESL     ,LIMPF    ,XIDT
      USE YOMLAP   , ONLY : NASM0    ,NSE0     ,RLAPDI   ,RLAPIN
      USE YOMGEM   , ONLY : RSTRET

#ifdef DOC

!**** *SPC2* - SPECTRAL SPACE COMPUTATIONS MULTITASKED ON ZONAL WAVE NUMBER.

!                Caution! Only works for a triangular troncature, i.e.
!                         NASRN(n)=n.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPC2(CDCONF,KM)

!        Explicit arguments :
!        --------------------
!          INPUT:
!            CDCONF   - configuration of work.
!            KM       - wavenumber.

!     Method.
!     -------

!     Externals.
!     ----------
!        Calls MXMAOP,MXTURE,MXTURS,MXPTMA.
!        Called by SPC2M.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-24
!        =91-08-05= F.Rabier u,v formulation
!        =91-08-07= P.Courtier cleaning and optimisation
!        Modified DEC 1992 by K. YESSAD: decentering factor in semi-lag scheme.
!        Modified 93-04-15 L.labbe - NCONF=821 : 2D model
!        Modified JAN 1994 by K. YESSAD: semi-implicit computations
!           with not reduced divergence + new formulation of variable
!           mesh horizontal diffusion + multitasking on m instead of n.
!        K. YESSAD (APRIL 1994): Unified horizontal diffusion scheme.
!        Modified 94-08-31 M.Tolstykh: modified decentering in semi-Lag scheme
!        K. YESSAD (MARCH 1995):
!            - Optimisation of semi-implicit scheme if variable decentering
!              and remove of IMSL routines.
!            - Real/imag parts stored in conventional order in work arrays
!              as it is already made in SPC.
!            - Use new array NSE0 (of YOMLAP) to define IS0.
!        Modified 95-06-06 L.Isaksen: Reordering of spectral arrays
!        K. YESSAD (NOV 1995): removal of HDC horizontal diffusion scheme.
!        Modified OCT 1996 by K. YESSAD: removal of variable uncentering.
!        M. TOLSTYKH (OCT 1996): Fourier space horizontal diffusion.
!        Modified 97-05-21 by C. Temperton: LIMPF option added
!        Modified 98-01-19 by L. Isaksen: bugfix

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

      CHARACTER*1 CDCONF

      REAL ZSPDIV(KM:NSMAX,2)
      REAL ZSPVOR(KM:NSMAX,2)
      REAL ZSPDIVG(KM:NSMAX,2)
      REAL ZSPSP(KM:NSMAX,2)

      REAL ZSDIV(KM:NSMAX,2)

      REAL ZSPX(3,KM:NSMAX,2)
      REAL ZSPY(3,KM:NSMAX,2)

      REAL ZALPHA (KM:NSMAX+1)
      REAL ZDENIM (KM:NSMAX+1)
      REAL ZEPSI  (KM:NSMAX)
      REAL ZFPLUS (KM:NSMAX+1)
      REAL ZFMINUS(KM:NSMAX+1)

      REAL ZY(2,KM:NSMAX)
      REAL ZX(2,KM:NSMAX)


!     II=1 if KM=0, II=2 if KM different from 0.
      II=1+MIN(1,IABS(KM))
      IS0=NSE0(KM)
      IS02=0

      LLSHW=NCONF.EQ.201.OR.NCONF.EQ.121.OR.NCONF.EQ.321.OR.
     &      NCONF.EQ.421.OR.NCONF.EQ.521.OR.NCONF.EQ.621.OR.
     &      NCONF.EQ.821
      LLVEQ=NCONF.EQ.202.OR.NCONF.EQ.122.OR.NCONF.EQ.322.OR.
     &      NCONF.EQ.422.OR.NCONF.EQ.522.OR.NCONF.EQ.622
      LLGRW=NCONF.EQ.203.OR.NCONF.EQ.123.OR.NCONF.EQ.323.OR.
     &      NCONF.EQ.423.OR.NCONF.EQ.523.OR.NCONF.EQ.623

      IF(.NOT.(LLSHW.OR.LLVEQ.OR.LLGRW))THEN
        CALL ABOR1(' = SPC2 = ERROR NCONF ')
      ENDIF

!     ------------------------------------------------------------------

!*       1.    INITIAL MEMORY TRANSFER.
!              ------------------------


      DO JI=1,II
        DO JN=KM,NSMAX
          ISE=NASM0(KM)+(JN-KM)*2+JI-1
          ZSPDIV(JN,JI)=SPDIV(1,ISE)
          ZSPVOR(JN,JI)=SPVOR(1,ISE)
          ZSPSP(JN,JI)=SPSP(ISE)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       2.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS FOR SHALLOW WATER MODEL.
!              ------------------------------------------------------------


      IF(CDCONF.EQ.'A'.OR.CDCONF.EQ.'I')THEN
        IF (LLSHW) THEN

!*      2.1  Preliminary initialisations.


          IF (LSLAG) THEN
            ZBDT=(1.+VESL)*0.5*TDT*BETADT
          ELSE
            ZBDT=0.5*TDT*BETADT
          ENDIF
          ZBDT2=(ZBDT*RSTRET)**2

!            Set up helper arrays for implicit Coriolis case

          IF (LIMPF) THEN
            ZEM=REAL(KM)
            ZAL=2.0*ZBDT*ROMEGA*ZEM
            ILO=KM
            IF (KM.EQ.0) THEN
              ZALPHA(0)=0.0
              ZDENIM(0)=0.0
              ZEPSI(0)=0.0
              ILO=1
            ENDIF
            DO JL=ILO,NSMAX
              ZEN=REAL(JL)
              ZALPHA(JL)=ZAL/(ZEN*(ZEN+1.0))
              ZDENIM(JL)=1.0/(1.0+ZALPHA(JL)**2)
              ZEPSI(JL)=SQRT((ZEN*ZEN-ZEM*ZEM)/(4.0*ZEN*ZEN-1.0))
            ENDDO
            ZALPHA(NSMAX+1)=0.0
            ZDENIM(NSMAX+1)=0.0

            IF (KM.EQ.0) THEN
              ZFPLUS(0)=0.0
              ZFMINUS(0)=0.0
            ENDIF
            ZF=2.0*ZBDT*ROMEGA
            DO JL=ILO,NSMAX-1
              ZEN=REAL(JL)
              ZFPLUS(JL)=ZF*ZEN*ZEPSI(JL+1)/(ZEN+1.0)
              ZFMINUS(JL)=ZF*(ZEN+1.0)*ZEPSI(JL)/ZEN
            ENDDO
            ZEN=REAL(NSMAX)
            ZFPLUS(NSMAX)=0.0
            ZFMINUS(NSMAX)=ZF*(ZEN+1.0)*ZEPSI(NSMAX)/ZEN
            ZFPLUS(NSMAX+1)=0.0
            ZFMINUS(NSMAX+1)=0.0
          ENDIF

!*      2.2  Computes right-hand side of Helmholtz equation.


          IF (LSIDG) THEN
            DO JI=1,II
              IF (KM.GT.0) THEN
                DO JN=KM,NSMAX
                  ZSDIV(JN,JI)=RLAPIN(JN)*ZSPDIV(JN,JI)
     &             -ZBDT*ZSPSP(JN,JI)
                ENDDO
              ELSEIF (KM.EQ.0) THEN
                DO JN=KM,NSMAX
                  ZSDIV(JN,JI)=ZSPDIV(JN,JI)
     &             -ZBDT*RLAPDI(JN)*ZSPSP(JN,JI)
                ENDDO
              ENDIF
            ENDDO
          ELSE
            DO JI=1,II
              DO JN=KM,NSMAX
                ZSDIV(JN,JI)=ZSPDIV(JN,JI)-ZBDT*RLAPDI(JN)*ZSPSP(JN,JI)
              ENDDO
            ENDDO
          ENDIF

!        For implicit Coriolis case, multiply rhs of vorticity equn by INV[J]
!        Careful : LIMPF assumes all n-values are available !

          IF (LIMPF) THEN
            IF (KM.GT.0) THEN
              DO JN=KM,NSMAX
                ZTEMP=ZDENIM(JN)*(ZSPVOR(JN,2)
     &                   +ZALPHA(JN)*ZSPVOR(JN,1))
                ZSPVOR(JN,1)=ZDENIM(JN)*(ZSPVOR(JN,1)
     &                   -ZALPHA(JN)*ZSPVOR(JN,2))
                ZSPVOR(JN,2)=ZTEMP
              ENDDO
            ENDIF

!        Add [F] * result to rhs of Helmholtz equation

            DO JI=1,II
              DO JN=KM+1,NSMAX
                ZSDIV(JN,JI)=ZSDIV(JN,JI)+ZFMINUS(JN)*ZSPVOR(JN-1,JI)
              ENDDO
              DO JN=KM,NSMAX-1
                ZSDIV(JN,JI)=ZSDIV(JN,JI)+ZFPLUS(JN)*ZSPVOR(JN+1,JI)
              ENDDO
            ENDDO
          ENDIF

!*      2.3  Solve Helmholtz equation


          IF (LSIDG) THEN
!              Inversion of two tridiagonal systems (Helmholtz equation)
!                 --> (DIVprim(t+dt)).
            IF (KM.GT.0) THEN
              CALL MXTURS(NSMAX+1-KM,1,1,II,
     &         SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3)
     &                 ,ZSDIV(KM,1),ZSPDIV(KM,1))
            ELSEIF (KM.EQ.0) THEN
              CALL MXTURE(NSMAX+1-KM,1,1,II,-2,.TRUE.,
     &         SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3)
     &                   ,ZSDIV(KM,1),ZSPDIV(KM,1))
              CALL MXTURE(NSMAX+1-KM,1,1,II,3,.FALSE.,
     &         SIHEG(1,IS0+1,1),SIHEG2(1,IS02+1,2),
     &         SIHEG2(1,IS02+1,3),ZSDIV(KM,1),ZSPDIV(KM,1))
            ENDIF
          ELSEIF (LIMPF) THEN

!              Solve complex pentadiagonal system

!           (first have to transpose right-hand side)
            DO JI=1,II
              DO JN=KM,NSMAX
                ZY(JI,JN)=ZSDIV(JN,JI)
              ENDDO
            ENDDO
            CALL SIMPLICO(KM,NSMAX,1,1,ZALPHA(KM),ZDENIM(KM),
     &           ZFPLUS(KM),ZFMINUS(KM),SIVP(1),RLAPDI(0),
     &           ZBDT2,ZY,ZX)
!           (now transpose result)
            DO JI=1,II
              DO JN=KM,NSMAX
                ZSPDIV(JN,JI)=ZX(JI,JN)
              ENDDO
            ENDDO
          ELSE
!              Inversion of a diagonal system (Helmholtz equation)
!                 --> (DIVprim(t+dt)).
            DO JI=1,II
              DO JN=KM,NSMAX
                ZSPDIV(JN,JI)=ZSDIV(JN,JI)
     &           /(1.-ZBDT2*SIVP(1)*RLAPDI(JN))
              ENDDO
            ENDDO
          ENDIF

          IF (LSIDG) THEN
!           ZSPDIV=(DIVprim(t+dt)) --> ZSPDIVG=(GM**2 * DIVprim(t+dt)) .
            CALL MXPTMA(NSMAX+1-KM,1,1,II,SCGMAP(IS0+1,1),
     &         SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),
     &         SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),
     &         ZSPDIV(KM,1),ZSPDIVG(KM,1))
          ELSE
!           ZSPDIV=(DIVprim(t+dt)) --> ZSPDIVG=(GMBAR**2 * DIVprim(t+dt)) .
            DO JI=1,II
              DO JN=KM,NSMAX
                ZSPDIVG(JN,JI)=ZSPDIV(JN,JI)*RSTRET*RSTRET
              ENDDO
            ENDDO
          ENDIF

!*      2.4  Increment equivalent height.


          DO JI=1,II
            DO JN=KM,NSMAX
              ZSPSP(JN,JI)=ZSPSP(JN,JI)-ZBDT*SIVP(1)*ZSPDIVG(JN,JI)
            ENDDO
          ENDDO

!*       2.5  Increment vorticity

          IF (LIMPF) THEN
            IF (KM.EQ.0) THEN
              DO JN=2,NSMAX
                ZSPVOR(JN,1)=ZSPVOR(JN,1)
     &             -ZDENIM(JN)*ZFMINUS(JN)*ZSPDIVG(JN-1,1)
              ENDDO
              DO JN=1,NSMAX-1
                ZSPVOR(JN,1)=ZSPVOR(JN,1)
     &             -ZDENIM(JN)*ZFPLUS(JN)*ZSPDIVG(JN+1,1)
              ENDDO
            ELSE
              DO JN=KM+1,NSMAX
                ZSPVOR(JN,1)=ZSPVOR(JN,1)
     &             -ZDENIM(JN)*ZFMINUS(JN)*(ZSPDIVG(JN-1,1)
     &                 -ZALPHA(JN)*ZSPDIVG(JN-1,2))
                ZSPVOR(JN,2)=ZSPVOR(JN,2)
     &             -ZDENIM(JN)*ZFMINUS(JN)*(ZSPDIVG(JN-1,2)
     &                 +ZALPHA(JN)*ZSPDIVG(JN-1,1))
              ENDDO 
              DO JN=KM,NSMAX-1
                ZSPVOR(JN,1)=ZSPVOR(JN,1)
     &             -ZDENIM(JN)*ZFPLUS(JN)*(ZSPDIVG(JN+1,1)
     &                 -ZALPHA(JN)*ZSPDIVG(JN+1,2))
                ZSPVOR(JN,2)=ZSPVOR(JN,2)
     &             -ZDENIM(JN)*ZFPLUS(JN)*(ZSPDIVG(JN+1,2)
     &                 +ZALPHA(JN)*ZSPDIVG(JN+1,1))
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDIF  

!     ------------------------------------------------------------------

!*       3.    SPECTRAL COMPUTATIONS FOR VORTICITY EQ. MODEL.
!              ----------------------------------------------


      IF (LLVEQ) THEN
        DO JI=1,II
          DO JN=KM,NSMAX
            ZSPDIV(JN,JI)=0.
            ZSPSP (JN,JI)=0.
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       4.    SPECTRAL COMPUTATIONS FOR LINEAR GWD MODEL.
!              -------------------------------------------


      IF (LLGRW) THEN
        DO JI=1,II
          DO JN=KM,NSMAX
            ZSPVOR(JN,JI)=0.
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       5.    HORIZONTAL DIFFUSION ON WORK SPHERE.
!              ------------------------------------


      IF (CDCONF.EQ.'A') THEN

        IF (NOPGMR.EQ.0.OR.NOPGMR.EQ.4) THEN

!             5.1  Horizontal diffusion on work sphere.


          DO JI=1,II
            DO JN=KM,NSMAX
              ZSPVOR(JN,JI)=ZSPVOR(JN,JI)/(1.+TDT*RDIVOR(1,JN))
              ZSPDIV(JN,JI)=ZSPDIV(JN,JI)/(1.+TDT*RDIDIV(1,JN))
              ZSPSP(JN,JI)=ZSPSP(JN,JI)/(1.+TDT*RDISP(JN))
            ENDDO
          ENDDO

        ELSEIF (NOPGMR.EQ.2) THEN

!             5.2  Unified horizontal diffusion scheme.


          DO JI=1,II
            DO JN=KM,NSMAX
              ZSPX(1,JN,JI)=ZSPVOR(JN,JI)*RLAPIN(JN)
              ZSPX(2,JN,JI)=ZSPDIV(JN,JI)*RLAPIN(JN)
              ZSPX(3,JN,JI)=ZSPSP (JN,JI)
            ENDDO
          ENDDO

          IL=3
          CALL MXTURE(NSMAX+1-KM,IL,IL,II,-2,.TRUE.,
     &         RDHU(1,IS0+1,1),RDHU(1,IS0+1,2),RDHU(1,IS0+1,3),
     &         ZSPX(1,KM,1),ZSPY(1,KM,1))
          CALL MXTURE(NSMAX+1-KM,IL,IL,II,3,.FALSE.,
     &         RDHU(1,IS0+1,1),RDHU(1,IS0+1,4),RDHU(1,IS0+1,5),
     &         ZSPX(1,KM,1),ZSPY(1,KM,1))

          DO JI=1,II
            DO JN=KM,NSMAX
              ZSPVOR(JN,JI)=ZSPY(1,JN,JI)*RLAPDI(JN)
              ZSPDIV(JN,JI)=ZSPY(2,JN,JI)*RLAPDI(JN)
              ZSPSP (JN,JI)=ZSPY(3,JN,JI)
            ENDDO
          ENDDO

        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       6.    FINAL MEMORY TRANSFER.
!              ----------------------


      DO JI=1,II
        DO JN=KM,NSMAX
          ISE=NASM0(KM)+(JN-KM)*2+JI-1
          SPDIV(1,ISE)=ZSPDIV(JN,JI)
          SPVOR(1,ISE)=ZSPVOR(JN,JI)
          SPSP(ISE)=ZSPSP(JN,JI)
        ENDDO
      ENDDO
      IF(LLVEQ)THEN
        CALL BALADSM(1.,KM,NSMAX,SPVOR(1,NASM0(KM)),SPSP(NASM0(KM)))
        IF(KM.EQ.0) SPSP(NASM0(0))=REFGEO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPC2
