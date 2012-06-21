      SUBROUTINE SUFGPHD

! Fourier space Horizontal Diffusion initialization


!   Author:
!   -------
!     M. Tolstykh, 04/1996

! --------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDLON    ,NFLEVL   ,
     &            NFLEVG   ,NSMAX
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
      USE YOMFHD   , ONLY : RKDMN    ,RFHDSP   ,RPWEN1   ,RPWEN2   ,
     &            RPWES1   ,RPWES2   ,RFHDVR   ,RFHDDV   ,RFHDT    ,
     &            RFHDQ    ,RFHDSV   ,RSCR     ,RFDAL
      USE YOMMP    , ONLY : MYLEVS

      IMPLICIT LOGICAL(L)
!   LOCAL:
      REAL ZBD(5,0:NDGL+1),ZCD(5,0:NDGL+1),ZAA(4)     
      REAL ZSNFI(0:NDGL+1),ZFIP(0:NDGL+1)
      REAL ZRA(0:NDGL+1),ZRC(0:NDGL+1)
      REAL ZDFI(0:NDGL+1),ZDFIC(0:NDGL+1)

      IF (HDUTIME.NE.TDT.AND.NOPGMR.EQ.4) THEN

        WRITE(NULOUT,*) 
     &   'SUFGPHD - Initialization of Fourier space horizontal 
     &  diffusion'
        HDUTIME=TDT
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

!  0.  Preliminary initializations


!  0.1 Vertical dependencies

        IF (NFLEVG.GT.1) THEN

          IF (HDFRVOR.LT.1..OR.HDFRDIV.LT.1..OR.HDFRT.LT.1.) THEN
            WRITE(NULOUT,*) ' PROBLEM OF HDF* IN SUFGPHD '
            CALL ABOR1(' SUFGPHD') 
          ENDIF
          ZKDTMIN = MAX(HDFRVOR,HDFRDIV,HDFRT)
          IF(HDFRQ.GT.1.) ZKDTMIN = MAX(ZKDTMIN,HDFRQ)
          IF(HDFRSV.GT.1.) ZKDTMIN = MAX(ZKDTMIN,HDFRSV)
          ZEPS=1.E-6
          ZKDMN0 = (RA**2/REAL(NSMAX*(NSMAX+1)))**2/ZKDTMIN
          RKDMN = ZKDMN0 *TDT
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
            RFHDVR(JLEV) = ZPKDHF*ZKDTMIN/HDFRVOR  
            RFHDDV(JLEV) = ZPKDHF*ZKDTMIN/HDFRDIV  
            RFHDT(JLEV) = ZPKDHF*ZKDTMIN/HDFRT  
            IF (HDFRQ.GT.1.) THEN
              RFHDQ(JLEV) = ZPKDHF*ZKDTMIN/HDFRQ
            ELSE
              RFHDQ(JLEV) = 1.
            ENDIF
            IF (HDFRSV.GT.1.) THEN
              RFHDSV(JLEV) = ZPKDHF*ZKDTMIN/HDFRSV
            ELSE
              RFHDSV(JLEV) = 1.
            ENDIF
          ENDDO

        ELSE
          IF (HDFRVOR.LT.1..OR.HDFRDIV.LT.1.) THEN
            WRITE(NULOUT,*) ' PROBLEM OF HDF* IN SUFGPHD '
            CALL ABOR1(' SUFGPHD') 
          ENDIF
          ZKDTMIN = MAX(HDFRVOR,HDFRDIV)
          IF (HDFRSP.GT.1.) ZKDTMIN = MAX(ZKDTMIN,HDFRSP)
          ZKDMN0 = (RA**2/REAL(NSMAX*(NSMAX+1)))**2/ZKDTMIN
          RKDMN = ZKDMN0 *TDT
          RFHDVR(1) = ZKDTMIN/HDFRVOR  
          RFHDDV(1) = ZKDTMIN/HDFRDIV  
        ENDIF
        IF (HDFRSP.GT.1.) THEN
          RFHDSP = ZKDTMIN/HDFRSP
        ELSE
          RFHDSP = 1.
        ENDIF
        IF (MYLEVS(NFLEVL).EQ.NFLEVG) THEN
          WRITE(NULOUT,'(A18,3E16.5)') ' MIN. COEFFICIENT:'
     &                       , ZKDMN0 ,RFHDDV(NFLEVL),RFHDVR(NFLEVL)
        ENDIF

!  0.2 Latitudes and related coefficients

        DO J = 1, NDGL
          ZTT = (RC2P1*RMU(J)+RC2M1)/(RC2P1+RC2M1*RMU(J))
          ZSNFI(J) = ASIN(ZTT)
        ENDDO
        ZSNFI(0)= 0.5*RPI
        ZSNFI(NDGL+1)= -0.5*RPI
        ZDFI0 = ZSNFI(1)-0.5*RPI
        ZDFIN = ZSNFI(NDGL)+0.5*RPI
        DO J = 1, NDGL+1
          ZFIP(J) = 0.5*(ZSNFI(J)+ZSNFI(J-1))
          ZDFI(J) = ZSNFI(J)-ZSNFI(J-1) 
        ENDDO
        ZDLAM = 2.0*RPI/REAL(NDLON)
        DO  J = 1, NDGL
          ZDFIC(J) = ZFIP(J+1)-ZFIP(J) 
          ZRA(J) = COS(ZFIP(J))/ZDFI(J) 
          ZRC(J) = COS(ZFIP(J+1))/ZDFI(J+1)
          RSCR(J) = SIN(ZFIP(J+1))-SIN(ZFIP(J))/RKDMN    
        ENDDO

!  0.3 Coefficients for polar extrapolation

        RPWEN2 = -ZDFI(1)**2/(ZDFI(2)*(ZDFI(2)+2.*ZDFI(1)))
        RPWEN1 = 1. + RPWEN2
        RPWES2 = -ZDFI(NDGL+1)**2
     &           /(ZDFI(NDGL)*(ZDFI(NDGL)+2.*ZDFI(NDGL+1)))
        RPWES1 = 1. + RPWES2

        RSCR(0) = 1.D0/RKDMN
        RSCR(NDGL+1) = 1.D0/RKDMN

!  1. Initialize coefficients of diffusion solver, case  M #0

        DO JM = 1, NSMAX
          IJST = NDGNH - NDGLU(JM)+1
          IJST = MAX(IJST, 1)
          IJEN = NDGL + 1 - IJST
          IPN = IJST - 1
          IPP = IJEN + 1  
          RFDAL(5,IPP,JM) = 0.0
          DO JJ = IJST, IJEN
            ZSNAF2 = 4.0*SIN(0.5*ZDLAM*REAL(JM))**2/(ZDLAM**2)  
            ZSC = 0.5*ZSNAF2 * ZDFIC(JJ)
     &                    * (1.0/COS(ZFIP(JJ))+1.0/COS(ZFIP(JJ+1))) 
            RFDAL(5,JJ,JM) = ZRA(JJ)/RA**2   
            ZBD(4,JJ) = -(ZSC + ZRA(JJ) + ZRC(JJ))/RA**2
            ZBD(1,JJ) = ZBD(4,JJ)   
            ZBD(3,JJ) = - RSCR(JJ)*RKDMN 
            ZBD(2,JJ) = RSCR(JJ)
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

! 1.2. Initialize coefficients for 2x2 block tridiagonal solver

          ZDET = 1.0/(ZBD(1,IPN)*ZBD(4,IPN)-ZBD(2,IPN)*ZBD(3,IPN))
          RFDAL(1,IPN,JM) = - (ZBD(4,IPN)*ZCD(1,IPN) 
     &                    - ZBD(2,IPN)*ZCD(3,IPN)) * ZDET
          RFDAL(2,IPN,JM) = - (ZBD(4,IPN)*ZCD(2,IPN)
     &                    - ZBD(2,IPN)*ZCD(4,IPN)) * ZDET 
          RFDAL(3,IPN,JM) = (ZBD(3,IPN)*ZCD(1,IPN)
     &                    - ZBD(1,IPN)*ZCD(3,IPN)) * ZDET
          RFDAL(4,IPN,JM) = (ZBD(3,IPN)*ZCD(2,IPN)
     &                    - ZBD(1,IPN)*ZCD(4,IPN)) * ZDET

          DO  J = IJST, IJEN
            ZW11 = RFDAL(5,J,JM)*RFDAL(1,J-1,JM) + ZBD(1,J)
            ZW12 = RFDAL(5,J,JM)*RFDAL(2,J-1,JM) + ZBD(2,J)
            ZW21 = RFDAL(5,J,JM)*RFDAL(3,J-1,JM) + ZBD(3,J)
            ZW22 = RFDAL(5,J,JM)*RFDAL(4,J-1,JM) + ZBD(4,J)
            ZDET = 1.0/(ZW11*ZW22-ZW12*ZW21)
            RFDAL(6,J,JM) = ZW11*ZDET
            RFDAL(7,J,JM) = ZW12*ZDET
            RFDAL(8,J,JM) = ZW21*ZDET
            RFDAL(9,J,JM) = ZW22*ZDET
            RFDAL(1,J,JM)=-RFDAL(9,J,JM)*ZCD(1,J)+RFDAL(7,J,JM)*ZCD(3,J)
            RFDAL(2,J,JM)=-RFDAL(9,J,JM)*ZCD(2,J)+RFDAL(7,J,JM)*ZCD(4,J)
            RFDAL(3,J,JM) =RFDAL(8,J,JM)*ZCD(1,J)-RFDAL(6,J,JM)*ZCD(3,J)
            RFDAL(4,J,JM) =RFDAL(8,J,JM)*ZCD(2,J)-RFDAL(6,J,JM)*ZCD(4,J)
          ENDDO
          ZW11 = RFDAL(5,IPP,JM)*RFDAL(1,IJEN,JM) + ZBD(1,IPP)
          ZW12 = RFDAL(5,IPP,JM)*RFDAL(2,IJEN,JM) + ZBD(2,IPP)
          ZW21 = RFDAL(5,IPP,JM)*RFDAL(3,IJEN,JM) + ZBD(3,IPP)
          ZW22 = RFDAL(5,IPP,JM)*RFDAL(4,IJEN,JM) + ZBD(4,IPP)
          ZDET = 1.0/(ZW11*ZW22-ZW12*ZW21)
          RFDAL(6,IPP,JM) = ZW11*ZDET
          RFDAL(7,IPP,JM) = ZW12*ZDET
          RFDAL(8,IPP,JM) = ZW21*ZDET
          RFDAL(9,IPP,JM) = ZW22*ZDET

          IF (IPN.NE.0) THEN
            DO JJ = IPN, IPP
              DO JK = 1, 9
                RFDAL(JK,JJ-IPN,JM) = RFDAL(JK,JJ,JM)
              ENDDO
            ENDDO  
          ENDIF
        ENDDO

! 2. Initialize coefficients for M=0

        DO  JJ = 1, NDGL
          RFDAL(5,JJ,0) = ZRA(JJ)/RA**2   
          ZBD(1,JJ) = -(ZRA(JJ) + ZRC(JJ))/RA**2  
          ZCD(1,JJ) = ZRC(JJ)/RA**2  
          ZBD(2,JJ) = RSCR(JJ)
          ZBD(3,JJ) = -RSCR(JJ)*RKDMN
          ZBD(4,JJ) = ZBD(1,JJ)
          ZCD(4,JJ) = ZRC(JJ)/RA**2
          ZCD(2,JJ) = 0.0 
          ZCD(3,JJ) = 0.0 
        ENDDO 
        ZCD(4,0) = 4.0/(ZDFI0*RA)**2
        ZCD(1,0) = 4.0/(ZDFI0*RA)**2  
        ZAA(4) = 4.0/(ZDFIN*RA)**2
        RFDAL(5,NDGL+1,0) = 4.0/(ZDFIN*RA)**2 
        RFDAL(5,0,0) = -4.0/(ZDFI0*RA)**2 
        ZBD(4,0) = -4.0/(ZDFI0*RA)**2
        ZBD(2,0) = 1.0/RKDMN  
        ZBD(3,0) = -1.0  
        ZBD(2,NDGL+1) = 1.0/RKDMN 
        ZBD(3,NDGL+1) = -1.0      
        ZBD(1,0) = -4.0/(ZDFI0*RA)**2   
        ZBD(4,NDGL+1) = -4.0/(ZDFIN*RA)**2 
        ZBD(1,NDGL+1) = -4.0/(ZDFIN*RA)**2   
        ZCD(2,0) = 0.0       
        ZCD(3,0) = 0.0       
        ZAA(2) = 0.0       
        ZAA(3) = 0.0

        ZDET = 1.0/(ZBD(1,0)*ZBD(4,0)-ZBD(2,0)*ZBD(3,0))
        RFDAL(1,0,0) = -(ZBD(4,0)*ZCD(1,0)-ZBD(2,0)*ZCD(3,0))*ZDET
        RFDAL(2,0,0) = -(ZBD(4,0)*ZCD(2,0)-ZBD(2,0)*ZCD(4,0))*ZDET 
        RFDAL(3,0,0) = (ZBD(3,0)*ZCD(1,0)-ZBD(1,0)*ZCD(3,0))*ZDET
        RFDAL(4,0,0) = (ZBD(3,0)*ZCD(2,0)-ZBD(1,0)*ZCD(4,0))*ZDET

        DO  J = 1, NDGL
          ZW11 = RFDAL(5,J,0)*RFDAL(1,J-1,0) + ZBD(1,J)
          ZW12 = RFDAL(5,J,0)*RFDAL(2,J-1,0) + ZBD(2,J)
          ZW21 = RFDAL(5,J,0)*RFDAL(3,J-1,0) + ZBD(3,J)
          ZW22 = RFDAL(5,J,0)*RFDAL(4,J-1,0) + ZBD(4,J)
          ZDET = 1.0/(ZW11*ZW22-ZW12*ZW21)
          RFDAL(6,J,0) = ZW11*ZDET
          RFDAL(7,J,0) = ZW12*ZDET
          RFDAL(8,J,0) = ZW21*ZDET
          RFDAL(9,J,0) = ZW22*ZDET
          RFDAL(1,J,0) = -RFDAL(9,J,0)*ZCD(1,J)+RFDAL(7,J,0)*ZCD(3,J) 
          RFDAL(2,J,0) = -RFDAL(9,J,0)*ZCD(2,J)+RFDAL(7,J,0)*ZCD(4,J)  
          RFDAL(3,J,0) = RFDAL(8,J,0)*ZCD(1,J) -RFDAL(6,J,0)*ZCD(3,J) 
          RFDAL(4,J,0) = RFDAL(8,J,0)*ZCD(2,J) -RFDAL(6,J,0)*ZCD(4,J) 
        ENDDO
        ZW11 = ZAA(4)*RFDAL(1,NDGL,0) + ZBD(1,NDGL+1)
        ZW12 = ZAA(4)*RFDAL(2,NDGL,0) + ZBD(2,NDGL+1)
        ZW21 = ZAA(4)*RFDAL(3,NDGL,0) + ZBD(3,NDGL+1)
        ZW22 = ZAA(4)*RFDAL(4,NDGL,0) + ZBD(4,NDGL+1)
        ZDET = 1.0/(ZW11*ZW22-ZW12*ZW21)
        RFDAL(6,NDGL+1,0) = ZW11*ZDET
        RFDAL(7,NDGL+1,0) = ZW12*ZDET
        RFDAL(8,NDGL+1,0) = ZW21*ZDET
        RFDAL(9,NDGL+1,0) = ZW22*ZDET
      ENDIF

! ------------------------------------------------------------

      RETURN
      END SUBROUTINE SUFGPHD
