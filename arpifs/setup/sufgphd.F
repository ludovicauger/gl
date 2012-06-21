      SUBROUTINE SUFGPHD


      USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NDLON    ,NFLEVL   ,
     &            NFLEVG   ,NSMAX    ,NFTHER   ,NFPASS   ,LGPQ
      USE YOMGEM   , ONLY : NDGLU    ,RC2P1    ,RC2M1    ,VP00
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NOPGMR   ,LIOFOU1
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMDYN   , ONLY : TDT      ,HDUTIME  ,SLEVDHU  ,SLEVDHU2 ,
     &            HDFRVOR  ,HDFRDIV  ,HDFRT    ,HDFRQ    ,HDFRSV   ,
     &            HDFRSP
      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMSTA   , ONLY : STPRE
      USE YOMLEG   , ONLY : RMU
      USE YOMFHD   , ONLY : RKDMN    ,RKVMN    ,RKTMN    ,RKQMN    ,
     &            RKSMN    ,RFHDSP   ,RPWEN1   ,RPWEN2   ,
     &            RPWES1   ,RPWES2   ,RFHDVR   ,RFHDDV   ,RFHDT    ,
     &            RFHDQ    ,RFHDSV   ,RSCR     ,RSCRV    ,RSCRT    ,
     &            RSCRQ    ,RSCRS    ,RFDAL    ,RFVAL    ,
     &            RFTAL    ,RFQAL    ,RFSAL
      USE YOMMP    , ONLY : MYLEVS

#ifdef DOC

!**** *SUFGPHD* - Fourier space Horizontal Diffusion initialization

!     Purpose.
!     --------
!           Fourier space Horizontal Diffusion initialization

!**   Interface.
!     ----------
!       *CALL* *SUFGPHD(...)

!        Explicit arguments :  None
!        --------------------

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------
!       See documentation

!     Externals.
!     ----------
!      Calls CCFHD.
!      Called by SUDYN

!     Author.
!     -------
!        M. TOLSTYKH

!     Modifications.
!     --------------
!        Original  :  04/96
!        M.Tolstykh  11/97 : Bug correction

! -----------------------------------------------------------------------

#endif

      IMPLICIT LOGICAL(L)

!     LOCAL:
      REAL ZBD(5,0:NDGLG+1),ZCD(5,0:NDGLG+1)
      REAL ZSNFI(0:NDGLG+1),ZFIP(0:NDGLG+1)
      REAL ZRA(0:NDGLG+1),ZRC(0:NDGLG+1)
      REAL ZDFI(0:NDGLG+1),ZDFIC(0:NDGLG+1)

      ZDT=ABS(TDT)
      IF (HDUTIME.NE.ZDT.AND.NOPGMR.EQ.4) THEN

        WRITE(NULOUT,*)
     &   'SUFGPHD - Initialization of Fourier space horizontal
     &  diffusion'
        HDUTIME=ZDT
        IF (LECMWF) THEN
          WRITE(NULOUT,*)
     &     ' ECMWF CASE FOR FOURIER SPACE DIFFUSION IS NOT YET CODED'
          CALL ABOR1(' SUFGPHD')
        ENDIF
        IF (LIOFOU1) THEN
          WRITE(NULOUT,*)
     &     ' I/O SCHEME CASE FOR FOURIER SPACE DIFFUSION IS NOT YET
     &  CODED'
          CALL ABOR1(' SUFGPHD')
        ENDIF

        LL3D=NFLEVG.GT.1

!  0.  Preliminary initializations


!  0.1 Vertical dependencies

        IF (LL3D) THEN

          ZEPS=1.E-6
          IF (HDFRVOR.LT.1..OR.HDFRDIV.LT.1..OR.HDFRT.LT.ZEPS
     &     .OR.HDFRQ.LT.ZEPS.OR.HDFRSV.LT.ZEPS) THEN
            WRITE(NULOUT,*) ' PROBLEM OF HDF* IN SUFGPHD '
            CALL ABOR1(' SUFGPHD')
          ENDIF
          ZKDMN0 = (RA**2/REAL(NSMAX*(NSMAX+1)))**2/HDFRDIV
          RKDMN = ZKDMN0 * ZDT
          ZKVMN0 = (RA**2/REAL(NSMAX*(NSMAX+1)))**2/HDFRVOR
          RKVMN = ZKVMN0 * ZDT
          ZKTMN0 = (RA**2/REAL(NSMAX*(NSMAX+1)))**2/HDFRT
          RKTMN = ZKTMN0 * ZDT
          ZKQMN0 = (RA**2/REAL(NSMAX*(NSMAX+1)))**2/HDFRQ
          RKQMN = ZKQMN0 * ZDT
          ZKSMN0 = (RA**2/REAL(NSMAX*(NSMAX+1)))**2/HDFRSV
          RKSMN = ZKSMN0 * ZDT
          DO JLEV = 1, NFLEVL
            ILEV=MYLEVS(JLEV)

            ZP1DHF = MAX(2.*ZEPS,SLEVDHU*VP00)
            ZP2DHF = MIN(MAX(ZEPS,SLEVDHU2*VP00),ZP1DHF-ZEPS)
            IF (STPRE(ILEV).GE.ZP1DHF) THEN
!             LOW LAYER (BELOW SLEVDHU) :
!             THE DIFFUSION COEFFICIENT IS A(JN)
!             AND THE TRUNCATION IS NSMAX
              ZPKDHF = 1.
            ELSEIF (STPRE(ILEV).GE.ZP2DHF) THEN
!             MEDIUM LAYER :
!             THE DIFFUSION COEFFICIENT IS A(JN)/(PRESSURE-B(JN))
              ZPKDHF = ZP1DHF/ STPRE(ILEV)
            ELSE
!             HIGH LAYER (ABOVE SLEVDHU2) :
!             THE DIFFUSION COEFFICIENT IS A(JN)/PRESSURE
!             AND THE TRUNCATION IS MIN(NSMAX,NSREFDHU)
              ZPKDHF = ZP1DHF/STPRE(ILEV)
            ENDIF
            RFHDVR(JLEV) = ZPKDHF
            RFHDDV(JLEV) = ZPKDHF
            RFHDT(JLEV) = ZPKDHF
            RFHDQ(JLEV) = ZPKDHF
            RFHDSV(JLEV) = ZPKDHF
          ENDDO

        ELSE
          IF (HDFRVOR.LT.1..OR.HDFRDIV.LT.1.) THEN
            WRITE(NULOUT,*) ' PROBLEM OF HDF* IN SUFGPHD '
            CALL ABOR1(' SUFGPHD')
          ENDIF
          ZKDMN0 = (RA**2/REAL(NSMAX*(NSMAX+1)))**2/HDFRDIV
          RKDMN = ZKDMN0 *ZDT
          ZKVMN0 = (RA**2/REAL(NSMAX*(NSMAX+1)))**2/HDFRVOR
          RKVMN = ZKVMN0 *ZDT
          RFHDVR(1) = 1.
          RFHDDV(1) = 1.
        ENDIF
!
        RFHDSP = 1.
!
        IF (MYLEVS(NFLEVL).EQ.NFLEVG) THEN
          WRITE(NULOUT,'(A18,3E16.5)') ' DIV. COEFFICIENT:'
     &                       , ZKDMN0 ,RFHDDV(NFLEVL),RFHDVR(NFLEVL)
        ENDIF

!  0.2 Latitudes and related coefficients

        DO JJ = 1, NDGLG
          ZTT = (RC2P1*RMU(JJ)+RC2M1)/(RC2P1+RC2M1*RMU(JJ))
          ZSNFI(JJ) = ASIN(ZTT)
        ENDDO
        ZSNFI(0)= 0.5*RPI
        ZSNFI(NDGLG+1)= -0.5*RPI
        ZDFI0 = ZSNFI(1)-0.5*RPI
        ZDFIN = ZSNFI(NDGLG)+0.5*RPI
        DO JJ = 1, NDGLG+1
          ZFIP(JJ) = 0.5*(ZSNFI(JJ)+ZSNFI(JJ-1))
          ZDFI(JJ) = ZSNFI(JJ)-ZSNFI(JJ-1)
        ENDDO
        ZDLAM = 2.0*RPI/REAL(NDLON)
        DO JJ = 1, NDGLG
          ZDFIC(JJ) = ZFIP(JJ+1)-ZFIP(JJ)
          ZRA(JJ) = COS(ZFIP(JJ))/ZDFI(JJ)
          ZRC(JJ) = COS(ZFIP(JJ+1))/ZDFI(JJ+1)
          RSCR(JJ) = SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ))/RKDMN
          RSCRV(JJ) = SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ))/RKVMN
        ENDDO
        IF (LL3D) THEN
          DO JJ = 1, NDGLG
            RSCRT(JJ) = SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ))/RKTMN
            RSCRQ(JJ) = SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ))/RKQMN
            RSCRS(JJ) = SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ))/RKSMN
          ENDDO
        ENDIF

!  0.3 Coefficients for polar extrapolation

        RPWEN2 = -ZDFI(1)**2/(ZDFI(2)*(ZDFI(2)+2.*ZDFI(1)))
        RPWEN1 = 1. + RPWEN2
        RPWES2 = -ZDFI(NDGLG+1)**2
     &           /(ZDFI(NDGLG)*(ZDFI(NDGLG)+2.*ZDFI(NDGLG+1)))
        RPWES1 = 1. + RPWES2

        RSCR(0) = 1.D0/RKDMN
        RSCR(NDGLG+1) = 1.D0/RKDMN
        RSCRV(0) = 1.D0/RKVMN
        RSCRV(NDGLG+1) = 1.D0/RKVMN
        IF (LL3D) THEN
          RSCRT(0) = 1.D0/RKTMN
          RSCRT(NDGLG+1) = 1.D0/RKTMN
          RSCRQ(0) = 1.D0/RKQMN
          RSCRQ(NDGLG+1) = 1.D0/RKQMN
          RSCRS(0) = 1.D0/RKSMN
          RSCRS(NDGLG+1) = 1.D0/RKSMN
        ENDIF

!  1. Initialize coefficients of diffusion solver, case  M #0

        DO JM = 1, NSMAX

          IJST = NDGNH - NDGLU(JM)+1
          IJST = MAX(IJST, 1)
          IJEN = NDGLG + 1 - IJST
          IPN = IJST - 1
          IPP = IJEN + 1
          DO JJ = IJST, IJEN
            ZSNAF2 = 4.0*SIN(0.5*ZDLAM*REAL(JM))**2/(ZDLAM**2)
            ZSC = 0.5*ZSNAF2 * ZDFIC(JJ)
     &                    * (1.0/COS(ZFIP(JJ))+1.0/COS(ZFIP(JJ+1)))
            ZBD(4,JJ) = -(ZSC + ZRA(JJ) + ZRC(JJ))/RA**2
            ZBD(1,JJ) = ZBD(4,JJ)
            ZCD(3,JJ) = 0.0
            ZCD(2,JJ) = 0.0
            ZCD(4,JJ) = ZRC(JJ)/RA**2
            ZCD(1,JJ) = ZRC(JJ)/RA**2
          ENDDO
          ZCD(1,IPN) = 0.0
          ZCD(4,IPN) = 0.0
          ZCD(2,IPN) = 0.0
          ZCD(3,IPN) = 0.0
          ZBD(1,IPN) = 1.0
          ZBD(2,IPN) = 0.0
          ZBD(3,IPN) = 0.0
          ZBD(4,IPN) = 1.0
          ZBD(1,IPP) = 1.0
          ZBD(2,IPP) = 0.0
          ZBD(3,IPP) = 0.0
          ZBD(4,IPP) = 1.0

!  Initialize coefficients for 2x2 block tridiagonal solver

          RFDAL(5,IPP,JM) = 0.0
          DO JJ = IJST,IJEN
            RFDAL(5,JJ,JM) = ZRA(JJ)/RA**2
            ZBD(3,JJ) = - RSCR(JJ)*RKDMN
            ZBD(2,JJ) = RSCRV(JJ)
          ENDDO
          CALL CCFHD(IPN,IPP,NDGLG+1,ZBD,ZCD,RFDAL(1,0,JM))

          RFVAL(5,IPP,JM) = 0.0
          DO JJ = IJST,IJEN
            RFVAL(5,JJ,JM) = ZRA(JJ)/RA**2
            ZBD(3,JJ) = - RSCRV(JJ)*RKVMN
            ZBD(2,JJ) = RSCRV(JJ)
          ENDDO
          CALL CCFHD(IPN,IPP,NDGLG+1,ZBD,ZCD,RFVAL(1,0,JM))

          IF (LL3D) THEN
            RFTAL(5,IPP,JM) = 0.0
            DO JJ = IJST,IJEN
              RFTAL(5,JJ,JM) = ZRA(JJ)/RA**2
              ZBD(3,JJ) = - RSCRT(JJ)*RKTMN
              ZBD(2,JJ) = RSCRT(JJ)
            ENDDO
            CALL CCFHD(IPN,IPP,NDGLG+1,ZBD,ZCD,RFTAL(1,0,JM))
            RFQAL(5,IPP,JM) = 0.0
            DO JJ = IJST,IJEN
              RFQAL(5,JJ,JM) = ZRA(JJ)/RA**2
              ZBD(3,JJ) = - RSCRQ(JJ)*RKQMN
              ZBD(2,JJ) = RSCRQ(JJ)
            ENDDO
            CALL CCFHD(IPN,IPP,NDGLG+1,ZBD,ZCD,RFQAL(1,0,JM))
            IF (NFPASS.GT.0) THEN
              RFSAL(5,IPP,JM) = 0.0
              DO JJ = IJST,IJEN
                RFSAL(5,JJ,JM) = ZRA(JJ)/RA**2
                ZBD(3,JJ) = - RSCRS(JJ)*RKSMN
                ZBD(2,JJ) = RSCRS(JJ)
              ENDDO
              CALL CCFHD(IPN,IPP,NDGLG+1,ZBD,ZCD,RFSAL(1,0,JM))
            ENDIF
          ENDIF
!
        ENDDO

! 2. Initialize coefficients for M=0

        DO  JJ = 1, NDGLG
          ZBD(1,JJ) = -(ZRA(JJ) + ZRC(JJ))/RA**2
          ZCD(1,JJ) = ZRC(JJ)/RA**2
          ZBD(4,JJ) = ZBD(1,JJ)
          ZCD(4,JJ) = ZRC(JJ)/RA**2
          ZCD(2,JJ) = 0.0
          ZCD(3,JJ) = 0.0
        ENDDO
        ZCD(4,0) = 4.0/(ZDFI0*RA)**2
        ZCD(1,0) = 4.0/(ZDFI0*RA)**2
        ZBD(4,0) = -4.0/(ZDFI0*RA)**2
        ZBD(3,0) = -1.0
        ZBD(3,NDGLG+1) = -1.0
        ZBD(1,0) = -4.0/(ZDFI0*RA)**2
        ZBD(4,NDGLG+1) = -4.0/(ZDFIN*RA)**2
        ZBD(1,NDGLG+1) = -4.0/(ZDFIN*RA)**2
        ZCD(2,0) = 0.0
        ZCD(3,0) = 0.0

        DO JJ = 1, NDGLG
          RFDAL(5,JJ,0) = ZRA(JJ)/RA**2
          ZBD(2,JJ) = RSCR(JJ)
          ZBD(3,JJ) = -RSCR(JJ)*RKDMN
        ENDDO
        RFDAL(5,NDGLG+1,0) = 4.0/(ZDFIN*RA)**2
        RFDAL(5,0,0) = -4.0/(ZDFI0*RA)**2
        ZBD(2,0) = 1.0/RKDMN
        ZBD(2,NDGLG+1) = 1.0/RKDMN

        CALL CCFHD(0,NDGLG+1,NDGLG+1,ZBD,ZCD,RFDAL(1,0,0))

        DO JJ = 1, NDGLG
          RFVAL(5,JJ,0) = ZRA(JJ)/RA**2
          ZBD(2,JJ) = RSCRV(JJ)
          ZBD(3,JJ) = -RSCRV(JJ)*RKVMN
        ENDDO
        RFVAL(5,NDGLG+1,0) = 4.0/(ZDFIN*RA)**2
        RFVAL(5,0,0) = -4.0/(ZDFI0*RA)**2
        ZBD(2,0) = 1.0/RKVMN
        ZBD(2,NDGLG+1) = 1.0/RKVMN

        CALL CCFHD(0,NDGLG+1,NDGLG+1,ZBD,ZCD,RFVAL(1,0,0))

        IF (LL3D) THEN

          DO JJ = 1, NDGLG
            RFTAL(5,JJ,0) = ZRA(JJ)/RA**2
            ZBD(2,JJ) = RSCRT(JJ)
            ZBD(3,JJ) = -RSCRT(JJ)*RKTMN
          ENDDO
          RFTAL(5,NDGLG+1,0) = 4.0/(ZDFIN*RA)**2
          RFTAL(5,0,0) = -4.0/(ZDFI0*RA)**2
          ZBD(2,0) = 1.0/RKTMN
          ZBD(2,NDGLG+1) = 1.0/RKTMN

          CALL CCFHD(0,NDGLG+1,NDGLG+1,ZBD,ZCD,RFTAL(1,0,0))

          DO JJ = 1, NDGLG
            RFQAL(5,JJ,0) = ZRA(JJ)/RA**2
            ZBD(2,JJ) = RSCRQ(JJ)
            ZBD(3,JJ) = -RSCRQ(JJ)*RKQMN
          ENDDO
          RFQAL(5,NDGLG+1,0) = 4.0/(ZDFIN*RA)**2
          RFQAL(5,0,0) = -4.0/(ZDFI0*RA)**2
          ZBD(2,0) = 1.0/RKQMN
          ZBD(2,NDGLG+1) = 1.0/RKQMN

          CALL CCFHD(0,NDGLG+1,NDGLG+1,ZBD,ZCD,RFQAL(1,0,0))

          IF (NFPASS.GT.0) THEN

            DO JJ = 1, NDGLG
              RFSAL(5,JJ,0) = ZRA(JJ)/RA**2
              ZBD(2,JJ) = RSCRS(JJ)
              ZBD(3,JJ) = -RSCRS(JJ)*RKQMN
            ENDDO
            RFSAL(5,NDGLG+1,0) = 4.0/(ZDFIN*RA)**2
            RFSAL(5,0,0) = -4.0/(ZDFI0*RA)**2
            ZBD(2,0) = 1.0/RKSMN
            ZBD(2,NDGLG+1) = 1.0/RKSMN

            CALL CCFHD(0,NDGLG+1,NDGLG+1,ZBD,ZCD,RFSAL(1,0,0))

          ENDIF

        ENDIF

      ENDIF

! ------------------------------------------------------------

      RETURN
      END SUBROUTINE SUFGPHD
