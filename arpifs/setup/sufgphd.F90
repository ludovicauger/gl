SUBROUTINE SUFGPHD


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NDLON    ,NFLEVL   ,&
            &NFLEVG   ,NSMAX    ,NFTHER   ,NFPASS   ,LGPQ
USE YOMGEM   , ONLY : NDGLU    ,RC2P1    ,RC2M1    ,VP00
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NOPGMR   ,LIOFOU1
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

! -----------------------------------------------------------------------

#endif


IMPLICIT NONE


!     LOCAL:
REAL_B :: ZBD(5,0:NDGLG+1),ZCD(5,0:NDGLG+1)
REAL_B :: ZSNFI(0:NDGLG+1),ZFIP(0:NDGLG+1)
REAL_B :: ZRA(0:NDGLG+1),ZRC(0:NDGLG+1)
REAL_B :: ZDFI(0:NDGLG+1),ZDFIC(0:NDGLG+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IJEN, IJST, ILEV, IPN, IPP, JJ, JLEV, JM

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL3D

!     LOCAL REAL SCALARS
REAL_B :: ZDFI0, ZDFIN, ZDLAM, ZDT, ZEPS, ZKDMN0, ZKQMN0, ZKO3MN0,&
          &ZKSMN0, ZKTMN0, ZKVMN0, ZP1DHF, ZP2DHF, ZPKDHF, &
          &ZSC, ZSNAF2, ZTT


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
  IF (LIOFOU1) THEN
    WRITE(NULOUT,*)&
     &' I/O SCHEME CASE FOR FOURIER SPACE DIFFUSION IS NOT YET &
     &CODED'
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
    WRITE(NULOUT,'(A18,3E16.5)') ' DIV. COEFFICIENT:'&
     &, ZKDMN0 ,RFHDDV(NFLEVL),RFHDVR(NFLEVL)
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
  ENDDO
  ZDLAM = _TWO_*RPI/REAL(NDLON,JPRB)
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
      RSCRO3(JJ) = SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ))/RKO3MN
      RSCRS(JJ) = SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ))/RKSMN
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

!  1. Initialize coefficients of diffusion solver, case  M #0

  DO JM = 1, NSMAX

    IJST = NDGNH - NDGLU(JM)+1
    IJST = MAX(IJST, 1)
    IJEN = NDGLG + 1 - IJST
    IPN = IJST - 1
    IPP = IJEN + 1
    DO JJ = IJST, IJEN
      ZSNAF2 = 4.0_JPRB*SIN(_HALF_*ZDLAM*REAL(JM,JPRB))**2/(ZDLAM**2)
      ZSC = _HALF_*ZSNAF2 * ZDFIC(JJ)&
       &* (_ONE_/COS(ZFIP(JJ))+_ONE_/COS(ZFIP(JJ+1)))
      ZBD(4,JJ) = -(ZSC + ZRA(JJ) + ZRC(JJ))/RA**2
      ZBD(1,JJ) = ZBD(4,JJ)
      ZCD(3,JJ) = _ZERO_
      ZCD(2,JJ) = _ZERO_
      ZCD(4,JJ) = ZRC(JJ)/RA**2
      ZCD(1,JJ) = ZRC(JJ)/RA**2
    ENDDO
    ZCD(1,IPN) = _ZERO_
    ZCD(4,IPN) = _ZERO_
    ZCD(2,IPN) = _ZERO_
    ZCD(3,IPN) = _ZERO_
    ZBD(1,IPN) = _ONE_
    ZBD(2,IPN) = _ZERO_
    ZBD(3,IPN) = _ZERO_
    ZBD(4,IPN) = _ONE_
    ZBD(1,IPP) = _ONE_
    ZBD(2,IPP) = _ZERO_
    ZBD(3,IPP) = _ZERO_
    ZBD(4,IPP) = _ONE_

!  Initialize coefficients for 2x2 block tridiagonal solver

    RFDAL(5,IPP,JM) = _ZERO_
    DO JJ = IJST,IJEN
      RFDAL(5,JJ,JM) = ZRA(JJ)/RA**2
      ZBD(3,JJ) = - RSCR(JJ)*RKDMN
      ZBD(2,JJ) = RSCRV(JJ)
    ENDDO
    CALL CCFHD(IPN,IPP,NDGLG+1,ZBD,ZCD,RFDAL(1,0,JM))

    RFVAL(5,IPP,JM) = _ZERO_
    DO JJ = IJST,IJEN
      RFVAL(5,JJ,JM) = ZRA(JJ)/RA**2
      ZBD(3,JJ) = - RSCRV(JJ)*RKVMN
      ZBD(2,JJ) = RSCRV(JJ)
    ENDDO
    CALL CCFHD(IPN,IPP,NDGLG+1,ZBD,ZCD,RFVAL(1,0,JM))

    IF (LL3D) THEN
      RFTAL(5,IPP,JM) = _ZERO_
      DO JJ = IJST,IJEN
        RFTAL(5,JJ,JM) = ZRA(JJ)/RA**2
        ZBD(3,JJ) = - RSCRT(JJ)*RKTMN
        ZBD(2,JJ) = RSCRT(JJ)
      ENDDO
      CALL CCFHD(IPN,IPP,NDGLG+1,ZBD,ZCD,RFTAL(1,0,JM))
      RFQAL(5,IPP,JM) = _ZERO_
      DO JJ = IJST,IJEN
        RFQAL(5,JJ,JM) = ZRA(JJ)/RA**2
        ZBD(3,JJ) = - RSCRQ(JJ)*RKQMN
        ZBD(2,JJ) = RSCRQ(JJ)
      ENDDO
      CALL CCFHD(IPN,IPP,NDGLG+1,ZBD,ZCD,RFQAL(1,0,JM))
      RFO3AL(5,IPP,JM) = _ZERO_
      DO JJ = IJST,IJEN
        RFO3AL(5,JJ,JM) = ZRA(JJ)/RA**2
        ZBD(3,JJ) = - RSCRO3(JJ)*RKO3MN
        ZBD(2,JJ) = RSCRO3(JJ)
      ENDDO
      CALL CCFHD(IPN,IPP,NDGLG+1,ZBD,ZCD,RFO3AL(1,0,JM))
      IF (NFPASS > 0) THEN
        RFSAL(5,IPP,JM) = _ZERO_
        DO JJ = IJST,IJEN
          RFSAL(5,JJ,JM) = ZRA(JJ)/RA**2
          ZBD(3,JJ) = - RSCRS(JJ)*RKSMN
          ZBD(2,JJ) = RSCRS(JJ)
        ENDDO
        CALL CCFHD(IPN,IPP,NDGLG+1,ZBD,ZCD,RFSAL(1,0,JM))
      ENDIF
    ENDIF

  ENDDO

! 2. Initialize coefficients for M=0

  DO  JJ = 1, NDGLG
    ZBD(1,JJ) = -(ZRA(JJ) + ZRC(JJ))/RA**2
    ZCD(1,JJ) = ZRC(JJ)/RA**2
    ZBD(4,JJ) = ZBD(1,JJ)
    ZCD(4,JJ) = ZRC(JJ)/RA**2
    ZCD(2,JJ) = _ZERO_
    ZCD(3,JJ) = _ZERO_
  ENDDO
  ZCD(4,0) = 4.0_JPRB/(ZDFI0*RA)**2
  ZCD(1,0) = 4.0_JPRB/(ZDFI0*RA)**2
  ZBD(4,0) = -4.0_JPRB/(ZDFI0*RA)**2
  ZBD(3,0) = -_ONE_
  ZBD(3,NDGLG+1) = -_ONE_
  ZBD(1,0) = -4.0_JPRB/(ZDFI0*RA)**2
  ZBD(4,NDGLG+1) = -4.0_JPRB/(ZDFIN*RA)**2
  ZBD(1,NDGLG+1) = -4.0_JPRB/(ZDFIN*RA)**2
  ZCD(2,0) = 0._JPRB
  ZCD(3,0) = 0._JPRB

  DO JJ = 1, NDGLG
    RFDAL(5,JJ,0) = ZRA(JJ)/RA**2
    ZBD(2,JJ) = RSCR(JJ)
    ZBD(3,JJ) = -RSCR(JJ)*RKDMN
  ENDDO
  RFDAL(5,NDGLG+1,0) = 4.0_JPRB/(ZDFIN*RA)**2
  RFDAL(5,0,0) = -4.0_JPRB/(ZDFI0*RA)**2
  ZBD(2,0) = _ONE_/RKDMN
  ZBD(2,NDGLG+1) = _ONE_/RKDMN

  CALL CCFHD(0,NDGLG+1,NDGLG+1,ZBD,ZCD,RFDAL(1,0,0))

  DO JJ = 1, NDGLG
    RFVAL(5,JJ,0) = ZRA(JJ)/RA**2
    ZBD(2,JJ) = RSCRV(JJ)
    ZBD(3,JJ) = -RSCRV(JJ)*RKVMN
  ENDDO
  RFVAL(5,NDGLG+1,0) = 4.0_JPRB/(ZDFIN*RA)**2
  RFVAL(5,0,0) = -4.0_JPRB/(ZDFI0*RA)**2
  ZBD(2,0) = _ONE_/RKVMN
  ZBD(2,NDGLG+1) = _ONE_/RKVMN

  CALL CCFHD(0,NDGLG+1,NDGLG+1,ZBD,ZCD,RFVAL(1,0,0))

  IF (LL3D) THEN

    DO JJ = 1, NDGLG
      RFTAL(5,JJ,0) = ZRA(JJ)/RA**2
      ZBD(2,JJ) = RSCRT(JJ)
      ZBD(3,JJ) = -RSCRT(JJ)*RKTMN
    ENDDO
    RFTAL(5,NDGLG+1,0) = 4.0_JPRB/(ZDFIN*RA)**2
    RFTAL(5,0,0) = -4.0_JPRB/(ZDFI0*RA)**2
    ZBD(2,0) = _ONE_/RKTMN
    ZBD(2,NDGLG+1) = _ONE_/RKTMN

    CALL CCFHD(0,NDGLG+1,NDGLG+1,ZBD,ZCD,RFTAL(1,0,0))

    DO JJ = 1, NDGLG
      RFQAL(5,JJ,0) = ZRA(JJ)/RA**2
      ZBD(2,JJ) = RSCRQ(JJ)
      ZBD(3,JJ) = -RSCRQ(JJ)*RKQMN
    ENDDO
    RFQAL(5,NDGLG+1,0) = 4.0_JPRB/(ZDFIN*RA)**2
    RFQAL(5,0,0) = -4.0_JPRB/(ZDFI0*RA)**2
    ZBD(2,0) = _ONE_/RKQMN
    ZBD(2,NDGLG+1) = _ONE_/RKQMN

    CALL CCFHD(0,NDGLG+1,NDGLG+1,ZBD,ZCD,RFQAL(1,0,0))

    DO JJ = 1, NDGLG
      RFO3AL(5,JJ,0) = ZRA(JJ)/RA**2
      ZBD(2,JJ) = RSCRO3(JJ)
      ZBD(3,JJ) = -RSCRO3(JJ)*RKO3MN
    ENDDO
    RFO3AL(5,NDGLG+1,0) = 4.0_JPRB/(ZDFIN*RA)**2
    RFO3AL(5,0,0) = -4.0_JPRB/(ZDFI0*RA)**2
    ZBD(2,0) = _ONE_/RKO3MN
    ZBD(2,NDGLG+1) = _ONE_/RKO3MN

    CALL CCFHD(0,NDGLG+1,NDGLG+1,ZBD,ZCD,RFO3AL(1,0,0))

    IF (NFPASS > 0) THEN

      DO JJ = 1, NDGLG
        RFSAL(5,JJ,0) = ZRA(JJ)/RA**2
        ZBD(2,JJ) = RSCRS(JJ)
        ZBD(3,JJ) = -RSCRS(JJ)*RKSMN
      ENDDO
      RFSAL(5,NDGLG+1,0) = 4.0_JPRB/(ZDFIN*RA)**2
      RFSAL(5,0,0) = -4.0_JPRB/(ZDFI0*RA)**2
      ZBD(2,0) = _ONE_/RKSMN
      ZBD(2,NDGLG+1) = _ONE_/RKSMN

      CALL CCFHD(0,NDGLG+1,NDGLG+1,ZBD,ZCD,RFSAL(1,0,0))

    ENDIF

  ENDIF

ENDIF

! ------------------------------------------------------------

RETURN
END SUBROUTINE SUFGPHD
