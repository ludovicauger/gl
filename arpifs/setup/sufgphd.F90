SUBROUTINE SUFGPHD


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NDLON    ,NFLEVL   ,&
            &NFLEVG   ,NSMAX    ,NFTHER   ,NFPASS   ,LGPQ
USE YOMGEM   , ONLY : NDGLU    ,RC2P1    ,RC2M1    ,VP00, RSTRET
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NOPGMR
USE YOMCT0B  , ONLY : LECMWF
USE YOMDYN   , ONLY : TDT      ,HDUTIME  ,SLEVDHU  ,SLEVDHU2 ,&
            &HDFRVOR  ,HDFRDIV  ,HDFRT    ,HDFRQ    ,HDFRO3   ,&
            &HDFRSV   ,HDFRSP
USE YOMCST   , ONLY : RPI      ,RA
USE YOMSTA   , ONLY : STPRE
USE YOMLEG   , ONLY : RMU
USE YOMFHD   , ONLY : RKDMN    ,RKVMN    ,RKTMN    ,RKQMN    ,&
            &RKO3MN   ,RKSMN    ,RFHDSP   ,RPWEN1   ,RPWEN2   ,&
            &RPWES1   ,RPWES2   ,RFHDVR   ,RFHDDV   ,RFHDT    ,&
            &RFHDQ    ,RFHDO3   ,RFHDSV   ,RSCR     ,RSCRV    ,&
            &RSCRT    ,RSCRQ    ,RSCRO3   ,RSCRS    ,RFDAL    ,&
            &RFVAL    ,RFTAL    ,RFQAL    ,RFO3AL   ,RFSAL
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
!        M.SZCZECH 04/00: horizontal diffusion for thermodynamic ozon.
!        M. TOLSTYKH (December 2000):  Vert. dependency for Fourier diffusion
!        J.PADILLA BARBOSA (12/2000):Horiz. Dependency for Fourier Horiz. Diff.

! -----------------------------------------------------------------------

#endif


IMPLICIT NONE


!     LOCAL:
REAL_B :: ZBD(5,NFLEVL,0:NDGLG+1),ZCD(5,NFLEVL,0:NDGLG+1)
REAL_B :: ZSNFI(0:NDGLG+1),ZFIP(0:NDGLG+1)
REAL_B :: ZSNFI54(0:NDGLG+1),ZSTRET54(0:NDGLG+1)  
REAL_B :: ZRA(0:NDGLG+1),ZRC(0:NDGLG+1)
REAL_B :: ZDFI(0:NDGLG+1),ZDFIC(0:NDGLG+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IJEN, IJST, ILEV, IPN, IPP, JJ, JLEV, JM, JL

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL3D

!     LOCAL REAL SCALARS
REAL_B :: ZDFI0, ZDFIN, ZDLAM, ZDT, ZEPS, ZKDMN0, ZKQMN0, ZKO3MN0,&
          &ZKSMN0, ZKTMN0, ZKVMN0, ZP1DHF, ZP2DHF, ZPKDHF, &
          &ZSC, ZSNAF2, ZTT,& 
          &ZSUMDFI, ZFACPI, PHIPHI, PHIPHIC,&    
          &PGMRA, PGMRB, RSTRET54, PGMRA54, PGMRB54    

! Initialize to zero         
ZSUMDFI = 0.                 
ZFACPI = 0.                
PHIPHI = 0.               
PHIPHIC = 0.             
RSTRET54= 0.
!
ZDT=ABS(TDT)
IF (HDUTIME /= ZDT.AND.NOPGMR == 4) THEN

  WRITE(NULOUT,*)&
   &'SUFGPHD - Initialization of Fourier space horizontal &
   &diffusion'
  HDUTIME=ZDT
  IF (LECMWF) THEN
    WRITE(NULOUT,*)' ECMWF CASE FOR FOURIER SPACE DIFFUSION IS NOT YET CODED'
    CALL ABOR1(' SUFGPHD')
  ENDIF

  LL3D=NFLEVG > 1

!  0.  Preliminary initializations


!  0.1 Vertical dependencies

  IF (LL3D) THEN

    ZEPS=1.E-6_JPRB
    IF (HDFRVOR < _ONE_.OR.HDFRDIV < _ONE_.OR.HDFRT < ZEPS &
     &.OR.HDFRQ < ZEPS.OR.HDFRO3 < ZEPS.OR.HDFRSV < ZEPS) THEN
      WRITE(NULOUT,*) ' PROBLEM OF HDF* IN SUFGPHD '
      CALL ABOR1(' SUFGPHD')
    ENDIF
    ZKDMN0 = (RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/HDFRDIV
    RKDMN = ZKDMN0 * ZDT
    ZKVMN0 = (RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/HDFRVOR
    RKVMN = ZKVMN0 * ZDT
    ZKTMN0 = (RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/HDFRT
    RKTMN = ZKTMN0 * ZDT
    ZKQMN0 = (RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/HDFRQ
    RKQMN = ZKQMN0 * ZDT
    ZKO3MN0 = (RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/HDFRO3
    RKO3MN = ZKO3MN0 * ZDT
    ZKSMN0 = (RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/HDFRSV
    RKSMN = ZKSMN0 * ZDT
    DO JLEV = 1, NFLEVL
      ILEV=MYLEVS(JLEV)

      ZP1DHF = MAX(_TWO_*ZEPS,SLEVDHU*VP00)
      ZP2DHF = MIN(MAX(ZEPS,SLEVDHU2*VP00),ZP1DHF-ZEPS)
      IF (STPRE(ILEV) >= ZP1DHF) THEN
!             LOW LAYER (BELOW SLEVDHU) :
!             THE DIFFUSION COEFFICIENT IS A(JN)
!             AND THE TRUNCATION IS NSMAX
        ZPKDHF = 1._JPRB
      ELSEIF (STPRE(ILEV) >= ZP2DHF) THEN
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
      RFHDO3(JLEV) = ZPKDHF
      RFHDSV(JLEV) = ZPKDHF
    ENDDO

  ELSE
    IF (HDFRVOR < _ONE_.OR.HDFRDIV < _ONE_) THEN
      WRITE(NULOUT,*) ' PROBLEM OF HDF* IN SUFGPHD '
      CALL ABOR1(' SUFGPHD')
    ENDIF
    ZKDMN0 = (RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/HDFRDIV
    RKDMN = ZKDMN0 *ZDT
    ZKVMN0 = (RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/HDFRVOR
    RKVMN = ZKVMN0 *ZDT
    RFHDVR(1) = 1._JPRB
    RFHDDV(1) = 1._JPRB
  ENDIF

  RFHDSP = 1._JPRB

  IF (MYLEVS(NFLEVL) == NFLEVG) THEN
    WRITE(NULOUT,'(A18,4E16.5)') ' DIV. COEFFICIENT:'&
     &, ZKDMN0 ,RFHDVR(NFLEVL),RFHDVR(NFLEVL/2),RFHDVR(1)
  ENDIF

!  0.2 Latitudes and related coefficients

  DO JJ = 1, NDGLG
    ZTT = (RC2P1*RMU(JJ)+RC2M1)/(RC2P1+RC2M1*RMU(JJ))
    ZSNFI(JJ) = ASIN(ZTT)
  ENDDO
  ZSNFI(0)= _HALF_*RPI
  ZSNFI(NDGLG+1)= -_HALF_*RPI
  ZDFI0 = ZSNFI(1)-_HALF_*RPI
  ZDFIN = ZSNFI(NDGLG)+_HALF_*RPI

  DO JJ = 1, NDGLG+1
    ZFIP(JJ) = _HALF_*(ZSNFI(JJ)+ZSNFI(JJ-1))
    ZDFI(JJ) = ZSNFI(JJ)-ZSNFI(JJ-1)
    ZSUMDFI = ZSUMDFI + (ABS(ZDFI(JJ)))**(5./4.)   
  ENDDO
  ZFACPI = RPI/ZSUMDFI                          
  ZDLAM = _TWO_*RPI/REAL(NDLON,JPRB)
  DO JJ = 1, NDGLG
    ZDFIC(JJ) = ZFIP(JJ+1)-ZFIP(JJ)
    ZRA(JJ) = COS(ZFIP(JJ))/ZDFI(JJ)
    ZRC(JJ) = COS(ZFIP(JJ+1))/ZDFI(JJ+1)
    RSCR(JJ) = (SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ)))/RKDMN
    RSCRV(JJ) = (SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ)))/RKVMN
!Calculation of (Delta phi)' = ZFACPI*(Delta phi)
    PHIPHI = ZDFI(JJ)                          
    PHIPHIC = ZDFIC(JJ)                           
    ZDFI(JJ) = ZDFI(JJ)/ABS(ZDFI(JJ))    &       
    &  *(ABS(ZDFI(JJ)))**(5./4.)*ZFACPI            
    ZDFIC(JJ) = ZDFIC(JJ)/ABS(ZDFIC(JJ))  &       
    &  *(ABS(ZDFIC(JJ)))**(5./4.)*ZFACPI         
  ENDDO                                                       

!Obtention of (phi)'
  ZSNFI54(0)= _HALF_*RPI
  ZSNFI54(NDGLG+1)= -_HALF_*RPI
  DO JJ = 1, NDGLG
    ZSNFI54(JJ)= ZSNFI54(JJ-1)+ZDFI(JJ)
  ENDDO
!A 'new' stretching factor corresponding to (phi)'
  DO JJ = 1, NDGLG+1
    ZSTRET54(JJ)= SQRT(ABS((RMU(JJ)-1.)*(SIN(ZSNFI54(JJ))+1) &
    &             /(RMU(JJ)+1.)/(SIN(ZSNFI54(JJ))-1) ) )
    RSTRET54= RSTRET54 + ZSTRET54(JJ)
  ENDDO
    RSTRET54 = RSTRET54/(NDGLG+1)

!Map Factors 
  PGMRA= _HALF_*(RSTRET+_ONE_/RSTRET)
  PGMRB= _HALF_*(RSTRET-_ONE_/RSTRET)
  PGMRA54= _HALF_*(RSTRET54+_ONE_/RSTRET54)
  PGMRB54= _HALF_*(RSTRET54-_ONE_/RSTRET54)

    DO JJ = 1, NDGLG
      RSCR(JJ) = RSCR(JJ)*RSTRET54/(PGMRA54+PGMRB54*RMU(JJ))   
      RSCRV(JJ) = RSCRV(JJ)*RSTRET54/(PGMRA54+PGMRB54*RMU(JJ)) 
    ENDDO

  IF (LL3D) THEN
    DO JJ = 1, NDGLG
      RSCRT(JJ) = (SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ)))/RKTMN &
      & *RSTRET54/(PGMRA54+PGMRB54*RMU(JJ))
      RSCRQ(JJ) = (SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ)))/RKQMN &
      & *RSTRET54/(PGMRA54+PGMRB54*RMU(JJ))
      RSCRO3(JJ) = (SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ)))/RKO3MN &
      & *RSTRET54/(PGMRA54+PGMRB54*RMU(JJ))
      RSCRS(JJ) = (SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ)))/RKSMN &
      & *RSTRET54/(PGMRA54+PGMRB54*RMU(JJ))
    ENDDO
  ENDIF

!  0.3 Coefficients for polar extrapolation

  RPWEN2 = -ZDFI(1)**2/(ZDFI(2)*(ZDFI(2)+_TWO_*ZDFI(1)))
  RPWEN1 = _ONE_ + RPWEN2
  RPWES2 = -ZDFI(NDGLG+1)**2/(ZDFI(NDGLG)*(ZDFI(NDGLG)+_TWO_*ZDFI(NDGLG+1)))
  RPWES1 = _ONE_ + RPWES2

  RSCR(0) = _ONE_/RKDMN
  RSCR(NDGLG+1) = _ONE_/RKDMN
  RSCRV(0) = _ONE_/RKVMN
  RSCRV(NDGLG+1) = _ONE_/RKVMN
  IF (LL3D) THEN
    RSCRT(0) = _ONE_/RKTMN
    RSCRT(NDGLG+1) = _ONE_/RKTMN
    RSCRQ(0) = _ONE_/RKQMN
    RSCRQ(NDGLG+1) = _ONE_/RKQMN
    RSCRO3(0) = _ONE_/RKO3MN
    RSCRO3(NDGLG+1) = _ONE_/RKO3MN
    RSCRS(0) = _ONE_/RKSMN
    RSCRS(NDGLG+1) = _ONE_/RKSMN
  ENDIF

  IF (MYLEVS(NFLEVL) == NFLEVG) THEN
    WRITE(NULOUT,'(A18,4E16.5)') ' DIV. COEFFICIENT:'&
     &, ZKDMN0 ,RFHDVR(NFLEVL),RFHDVR(NFLEVL/2),RFHDVR(1)
  ENDIF

!  1. Initialize coefficients of diffusion solver, case  M #0

  DO JM = 1, NSMAX

    IJST = NDGNH - NDGLU(JM)+1
    IJST = MAX(IJST, 1)
    IJEN = NDGLG + 1 - IJST
    IPN = IJST - 1
    IPP = IJEN + 1
    DO JL = 1, NFLEVL
      DO JJ = IJST, IJEN
        ZSNAF2 = 4.0_JPRB*SIN(_HALF_*ZDLAM*REAL(JM,JPRB))**2/(ZDLAM**2)
        ZSC = _HALF_*ZSNAF2 * ZDFIC(JJ)&
          &* (_ONE_/COS(ZFIP(JJ))+_ONE_/COS(ZFIP(JJ+1)))
        ZBD(4,JL,JJ) = -(ZSC + ZRA(JJ) + ZRC(JJ))/RA**2
        ZBD(1,JL,JJ) = ZBD(4,JL,JJ)
        ZCD(3,JL,JJ) = _ZERO_
        ZCD(2,JL,JJ) = _ZERO_
        ZCD(4,JL,JJ) = ZRC(JJ)/RA**2
        ZCD(1,JL,JJ) = ZRC(JJ)/RA**2
      ENDDO
      ZCD(1,JL,IPN) = _ZERO_
      ZCD(4,JL,IPN) = _ZERO_
      ZCD(2,JL,IPN) = _ZERO_
      ZCD(3,JL,IPN) = _ZERO_
      ZBD(1,JL,IPN) = _ONE_
      ZBD(2,JL,IPN) = _ZERO_
      ZBD(3,JL,IPN) = _ZERO_
      ZBD(4,JL,IPN) = _ONE_
      ZBD(1,JL,IPP) = _ONE_
      ZBD(2,JL,IPP) = _ZERO_
      ZBD(3,JL,IPP) = _ZERO_
      ZBD(4,JL,IPP) = _ONE_
    ENDDO

!  Initialize coefficients for 2x2 block tridiagonal solver
    DO JL = 1, NFLEVL
      RFDAL(5,JL,IPP,JM) = _ZERO_
      DO JJ = IJST,IJEN
        RFDAL(5,JL,JJ,JM) = ZRA(JJ)/RA**2
        ZBD(3,JL,JJ) = - RSCR(JJ)*RKDMN
        ZBD(2,JL,JJ) = RSCR(JJ)/RFHDDV(JL)
      ENDDO
    ENDDO
    CALL CCFHD(IPN,IPP,NDGLG+1,NFLEVL,ZBD,ZCD,RFDAL(1,1,0,JM))

    DO JL = 1, NFLEVL
      RFVAL(5,JL,IPP,JM) = _ZERO_
      DO JJ = IJST,IJEN
        RFVAL(5,JL,JJ,JM) = ZRA(JJ)/RA**2
        ZBD(3,JL,JJ) = - RSCRV(JJ)*RKVMN
        ZBD(2,JL,JJ) = RSCRV(JJ)/RFHDVR(JL)
      ENDDO
    ENDDO
    CALL CCFHD(IPN,IPP,NDGLG+1,NFLEVL,ZBD,ZCD,RFVAL(1,1,0,JM))

    IF (LL3D) THEN
      DO JL = 1, NFLEVL
        RFTAL(5,JL,IPP,JM) = _ZERO_
        DO JJ = IJST,IJEN
          RFTAL(5,JL,JJ,JM) = ZRA(JJ)/RA**2
          ZBD(3,JL,JJ) = - RSCRT(JJ)*RKTMN
          ZBD(2,JL,JJ) = RSCRT(JJ)/RFHDT(JL)
        ENDDO
      ENDDO
      CALL CCFHD(IPN,IPP,NDGLG+1,NFLEVL,ZBD,ZCD,RFTAL(1,1,0,JM))
      DO JL = 1, NFLEVL
        RFQAL(5,JL,IPP,JM) = _ZERO_
        DO JJ = IJST,IJEN
          RFQAL(5,JL,JJ,JM) = ZRA(JJ)/RA**2
          ZBD(3,JL,JJ) = - RSCRQ(JJ)*RKQMN
          ZBD(2,JL,JJ) = RSCRQ(JJ)/RFHDQ(JL)
        ENDDO
      ENDDO
      CALL CCFHD(IPN,IPP,NDGLG+1,NFLEVL,ZBD,ZCD,RFQAL(1,1,0,JM))
      DO JL = 1, NFLEVL
        RFO3AL(5,JL,IPP,JM) = _ZERO_
        DO JJ = IJST,IJEN
          RFO3AL(5,JL,JJ,JM) = ZRA(JJ)/RA**2
          ZBD(3,JL,JJ) = - RSCRO3(JJ)*RKO3MN
          ZBD(2,JL,JJ) = RSCRO3(JJ)/RFHDO3(JL)
        ENDDO
      ENDDO
      CALL CCFHD(IPN,IPP,NDGLG+1,NFLEVL,ZBD,ZCD,RFO3AL(1,1,0,JM))
      IF (NFPASS > 0) THEN
        DO JL = 1, NFLEVL
          RFSAL(5,JL,IPP,JM) = _ZERO_
          DO JJ = IJST,IJEN
            RFSAL(5,JL,JJ,JM) = ZRA(JJ)/RA**2
            ZBD(3,JL,JJ) = - RSCRS(JJ)*RKSMN
            ZBD(2,JL,JJ) = RSCRS(JJ)/RFHDSV(JL)
          ENDDO
        ENDDO
        CALL CCFHD(IPN,IPP,NDGLG+1,NFLEVL,ZBD,ZCD,RFSAL(1,1,0,JM))
      ENDIF
    ENDIF

  ENDDO

! 2. Initialize coefficients for M=0
  DO JL = 1, NFLEVL
    DO  JJ = 1, NDGLG
      ZBD(1,JL,JJ) = -(ZRA(JJ) + ZRC(JJ))/RA**2
      ZCD(1,JL,JJ) = ZRC(JJ)/RA**2
      ZBD(4,JL,JJ) = ZBD(1,JL,JJ)
      ZCD(4,JL,JJ) = ZRC(JJ)/RA**2
      ZCD(2,JL,JJ) = _ZERO_
      ZCD(3,JL,JJ) = _ZERO_
    ENDDO
    ZCD(4,JL,0) = 4.0_JPRB/(ZDFI0*RA)**2
    ZCD(1,JL,0) = 4.0_JPRB/(ZDFI0*RA)**2
    ZBD(4,JL,0) = -4.0_JPRB/(ZDFI0*RA)**2
    ZBD(3,JL,0) = -_ONE_
    ZBD(3,JL,NDGLG+1) = -_ONE_
    ZBD(1,JL,0) = -4.0_JPRB/(ZDFI0*RA)**2
    ZBD(4,JL,NDGLG+1) = -4.0_JPRB/(ZDFIN*RA)**2
    ZBD(1,JL,NDGLG+1) = -4.0_JPRB/(ZDFIN*RA)**2
    ZCD(2,JL,0) = 0._JPRB
    ZCD(3,JL,0) = 0._JPRB
  ENDDO

  DO JL = 1, NFLEVL
    DO JJ = 1, NDGLG
      RFDAL(5,JL,JJ,0) = ZRA(JJ)/RA**2
      ZBD(2,JL,JJ) = RSCR(JJ)/RFHDDV(JL)
      ZBD(3,JL,JJ) = -RSCR(JJ)*RKDMN
    ENDDO
    RFDAL(5,JL,NDGLG+1,0) = 4.0_JPRB/(ZDFIN*RA)**2
    RFDAL(5,JL,0,0) = -4.0_JPRB/(ZDFI0*RA)**2
    ZBD(2,JL,0) = _ONE_/(RKDMN*RFHDDV(JL))
    ZBD(2,JL,NDGLG+1) = _ONE_/(RKDMN*RFHDDV(JL))
  ENDDO

  CALL CCFHD(0,NDGLG+1,NDGLG+1,NFLEVL,ZBD,ZCD,RFDAL(1,1,0,0))

  DO JL = 1, NFLEVL
    DO JJ = 1, NDGLG
      RFVAL(5,JL,JJ,0) = ZRA(JJ)/RA**2
      ZBD(2,JL,JJ) = RSCRV(JJ)/RFHDVR(JL)
      ZBD(3,JL,JJ) = -RSCRV(JJ)*RKVMN
    ENDDO
    RFVAL(5,JL,NDGLG+1,0) = 4.0_JPRB/(ZDFIN*RA)**2
    RFVAL(5,JL,0,0) = -4.0_JPRB/(ZDFI0*RA)**2
    ZBD(2,JL,0) = _ONE_/(RKVMN*RFHDVR(JL))
    ZBD(2,JL,NDGLG+1) = _ONE_/(RKVMN*RFHDVR(JL))
  ENDDO

  CALL CCFHD(0,NDGLG+1,NDGLG+1,NFLEVL,ZBD,ZCD,RFVAL(1,1,0,0))

  IF (LL3D) THEN

    DO JL = 1, NFLEVL
      DO JJ = 1, NDGLG
        RFTAL(5,JL,JJ,0) = ZRA(JJ)/RA**2
        ZBD(2,JL,JJ) = RSCRT(JJ)/RFHDT(JL)
        ZBD(3,JL,JJ) = -RSCRT(JJ)*RKTMN
      ENDDO
      RFTAL(5,JL,NDGLG+1,0) = 4.0_JPRB/(ZDFIN*RA)**2
      RFTAL(5,JL,0,0) = -4.0_JPRB/(ZDFI0*RA)**2
      ZBD(2,JL,0) = _ONE_/(RKTMN*RFHDT(JL))
      ZBD(2,JL,NDGLG+1) = _ONE_/(RKTMN*RFHDT(JL))
    ENDDO

    CALL CCFHD(0,NDGLG+1,NDGLG+1,NFLEVL,ZBD,ZCD,RFTAL(1,1,0,0))

    DO JL = 1, NFLEVL
      DO JJ = 1, NDGLG
        RFQAL(5,JL,JJ,0) = ZRA(JJ)/RA**2
        ZBD(2,JL,JJ) = RSCRQ(JJ)/RFHDQ(JL)
        ZBD(3,JL,JJ) = -RSCRQ(JJ)*RKQMN
      ENDDO
      RFQAL(5,JL,NDGLG+1,0) = 4.0_JPRB/(ZDFIN*RA)**2
      RFQAL(5,JL,0,0) = -4.0_JPRB/(ZDFI0*RA)**2
      ZBD(2,JL,0) = _ONE_/(RKQMN*RFHDQ(JL))
      ZBD(2,JL,NDGLG+1) = _ONE_/(RKQMN*RFHDQ(JL))
    ENDDO

    CALL CCFHD(0,NDGLG+1,NDGLG+1,NFLEVL,ZBD,ZCD,RFQAL(1,1,0,0))

    DO JL = 1, NFLEVL
      DO JJ = 1, NDGLG
        RFO3AL(5,JL,JJ,0) = ZRA(JJ)/RA**2
        ZBD(2,JL,JJ) = RSCRO3(JJ)/RFHDO3(JL)
        ZBD(3,JL,JJ) = -RSCRO3(JJ)*RKO3MN
      ENDDO
      RFO3AL(5,JL,NDGLG+1,0) = 4.0_JPRB/(ZDFIN*RA)**2
      RFO3AL(5,JL,0,0) = -4.0_JPRB/(ZDFI0*RA)**2
      ZBD(2,JL,0) = _ONE_/(RKO3MN*RFHDO3(JL))
      ZBD(2,JL,NDGLG+1) = _ONE_/(RKO3MN*RFHDO3(JL))
    ENDDO

    CALL CCFHD(0,NDGLG+1,NDGLG+1,NFLEVL,ZBD,ZCD,RFO3AL(1,1,0,0))

    IF (NFPASS > 0) THEN

      DO JL = 1, NFLEVL
        DO JJ = 1, NDGLG
          RFSAL(5,JL,JJ,0) = ZRA(JJ)/RA**2
          ZBD(2,JL,JJ) = RSCRS(JJ)/RFHDSV(JL)
          ZBD(3,JL,JJ) = -RSCRS(JJ)*RKSMN
        ENDDO
        RFSAL(5,JL,NDGLG+1,0) = 4.0_JPRB/(ZDFIN*RA)**2
        RFSAL(5,JL,0,0) = -4.0_JPRB/(ZDFI0*RA)**2
        ZBD(2,JL,0) = _ONE_/(RKSMN*RFHDSV(JL))
        ZBD(2,JL,NDGLG+1) = _ONE_/(RKSMN*RFHDSV(JL))
      ENDDO

      CALL CCFHD(0,NDGLG+1,NDGLG+1,NFLEVL,ZBD,ZCD,RFSAL(1,1,0,0))

    ENDIF

  ENDIF

ENDIF

! ------------------------------------------------------------

RETURN
END SUBROUTINE SUFGPHD
