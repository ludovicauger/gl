SUBROUTINE SUFGPHD

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NFLEVL   ,&
 & NFLEVG  ,NSMAX    ,NFPASS  
USE YOMGEM   , ONLY : NDGLU, RSTRET ,VP00, NLOENG 
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NOPGMR
USE YOMCT0B  , ONLY : LECMWF
USE YOMDYN   , ONLY : TDT      ,HDUTIME  ,SLEVDHU  ,SLEVDHU2 ,&
 & HDFRVOR  ,HDFRDIV ,HDFRT    ,HDFRQ    ,HDFRO3   ,&
 & HDFRSV     
USE YOMDFHD  , ONLY : REXPKDX  ,ROOFRP
USE YOMCST   , ONLY : RPI      ,RA
USE YOMSTA   , ONLY : STPRE
USE YOMLEG   , ONLY : RMU
USE YOMFHD   , ONLY : RKDMN   ,RKVMN   ,RKTMN   ,RKQMN    ,&
 & RKO3MN  ,RKSMN   ,RFHDSP  ,RPWEN1  ,RPWEN2   ,&
 & RPWES1  ,RPWES2  ,RFHDVR  ,RFHDDV  ,RFHDT    ,&
 & RFHDQ   ,RFHDO3  ,RFHDSV  ,RSCR    ,RSCRV    ,&
 & RSCRT   ,RSCRQ   ,RSCRO3  ,RSCRS   ,RFDAL    ,&
 & RFVAL   ,RFTAL   ,RFQAL   ,RFO3AL  ,RFSAL   ,RFDAAM  
USE YOMMP    , ONLY : MYLEVS
USE YOM_YGFL , ONLY : YQ,YO3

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

!        Implicit arguments :  YOMFHD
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
!        J.PADILLA BARBOSA (03/2001):REXPKDX in NAMDFHD and YOMDFHD
!        M.Tolstykh 02/02 :  Bug corrections for latitudinal dependency
!                            + some optimizations
!        R. El Khatib 02-04-02 : roof ref. pressure
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! -----------------------------------------------------------------------

#endif

IMPLICIT NONE

REAL(KIND=JPRB) :: ZBD(5,NFLEVL,0:NDGLG+1),ZCD(5,NFLEVL,0:NDGLG+1)
REAL(KIND=JPRB) :: ZSNFI(0:NDGLG+1),ZFIP(0:NDGLG+1)  
REAL(KIND=JPRB) :: ZRA(0:NDGLG+1),ZRC(0:NDGLG+1)
REAL(KIND=JPRB) :: ZDFI(0:NDGLG+1),ZDFIC(0:NDGLG+1)

INTEGER(KIND=JPIM) :: IJEN, IJST, ILEV, IPN, IPP, JJ, JLEV, JM, JL, J

LOGICAL :: LL3D

REAL(KIND=JPRB) :: ZDFI0, ZDFIN, ZDLAM, ZDT, ZEPS, ZKDMN0, ZKQMN0, ZKO3MN0,&
 & ZKSMN0, ZKTMN0, ZKVMN0, ZP1DHF, ZP2DHF, ZPKDHF, &
 & ZSC, ZSNAF2, ZTT, ZC2P1, ZC2M1,ZSTRET  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "ccfhd.intfb.h"

! -----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFGPHD',0,ZHOOK_HANDLE)
ZDT=ABS(TDT)
IF (HDUTIME /= ZDT.AND.NOPGMR == 4) THEN

  WRITE(NULOUT,*)&
   & 'SUFGPHD - Initialization of Fourier space horizontal &
   & diffusion'  
  HDUTIME=ZDT
  IF (LECMWF) THEN
    WRITE(NULOUT,*)' ECMWF CASE FOR FOURIER SPACE DIFFUSION IS NOT YET CODED'
    CALL ABOR1(' SUFGPHD')
  ENDIF

  LL3D=NFLEVG > 1

! -----------------------------------------------------------------------

!  0.  Preliminary initializations

!  0.1 Vertical dependencies

!  ZSTRET is pseudo- stretching coefficient

  ZSTRET = RSTRET ** ((4._JPRB + REXPKDX)/4._JPRB)
  IF (LL3D) THEN

    ZEPS=1.E-6_JPRB
    IF (HDFRVOR < 1.0_JPRB.OR.HDFRDIV < 1.0_JPRB.OR.HDFRT < ZEPS &
       & .OR.HDFRQ < ZEPS) THEN  
      WRITE(NULOUT,*) ' PROBLEM OF HDF* IN SUFGPHD '
      CALL ABOR1(' SUFGPHD')
    ENDIF
    HDFRO3 = MAX(ZEPS,HDFRO3)
    HDFRSV = MAX(ZEPS,HDFRSV)
    ZKDMN0 =(RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/(HDFRDIV*ZSTRET*2.0_JPRB/RPI)
    RKDMN = ZKDMN0 * ZDT
    ZKVMN0 =(RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/(HDFRVOR*ZSTRET*2.0_JPRB/RPI)
    RKVMN = ZKVMN0 * ZDT
    ZKTMN0 =(RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/(HDFRT*ZSTRET*2.0_JPRB/RPI)
    RKTMN = ZKTMN0 * ZDT
    ZKQMN0 =(RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/(HDFRQ*ZSTRET*2.0_JPRB/RPI)
    RKQMN = ZKQMN0 * ZDT
    ZKO3MN0 =(RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/(HDFRO3*ZSTRET*2.0_JPRB/RPI)
    RKO3MN = ZKO3MN0 * ZDT
    ZKSMN0 =(RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/(HDFRSV*ZSTRET*2.0_JPRB/RPI)
    RKSMN = ZKSMN0 * ZDT
    DO JLEV = 1, NFLEVL
      ILEV=MYLEVS(JLEV)

      ZP1DHF = MAX(2.0_JPRB*ZEPS,SLEVDHU*VP00)
      ZP2DHF = MIN(MAX(ZEPS,SLEVDHU2*VP00),ZP1DHF-ZEPS)
      IF (STPRE(ILEV) >= ZP1DHF) THEN
!             LOW LAYER (BELOW SLEVDHU) :
!             THE DIFFUSION COEFFICIENT IS A(JN)
!             AND THE TRUNCATION IS NSMAX
        ZPKDHF = 1._JPRB
      ELSEIF (STPRE(ILEV) >= ZP2DHF) THEN
!             MEDIUM LAYER :
!             THE DIFFUSION COEFFICIENT IS A(JN)/(PRESSURE-B(JN))
        ZPKDHF = ZP1DHF/MAX(ROOFRP,STPRE(ILEV))
      ELSE
!             HIGH LAYER (ABOVE SLEVDHU2) :
!             THE DIFFUSION COEFFICIENT IS A(JN)/PRESSURE
!             AND THE TRUNCATION IS MIN(NSMAX,NSREFDHU)
        ZPKDHF = ZP1DHF/MAX(ROOFRP,STPRE(ILEV))
      ENDIF
      RFHDVR(JLEV) = ZPKDHF
      RFHDDV(JLEV) = ZPKDHF
      RFHDT(JLEV) = ZPKDHF
      RFHDQ(JLEV) = ZPKDHF
      RFHDO3(JLEV) = ZPKDHF
      RFHDSV(JLEV) = ZPKDHF
    ENDDO

  ELSE
    IF (HDFRVOR < 1.0_JPRB.OR.HDFRDIV < 1.0_JPRB) THEN
      WRITE(NULOUT,*) ' PROBLEM OF HDF* IN SUFGPHD '
      CALL ABOR1(' SUFGPHD')
    ENDIF
    ZKDMN0 =(RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/(HDFRDIV*ZSTRET*2.0_JPRB/RPI)
    RKDMN = ZKDMN0 *ZDT
    ZKVMN0 =(RA**2/REAL(NSMAX*(NSMAX+1),JPRB))**2/(HDFRVOR*ZSTRET*2.0_JPRB/RPI)
    RKVMN = ZKVMN0 *ZDT
    RFHDVR(1) = 1.0_JPRB
    RFHDDV(1) = 1.0_JPRB
  ENDIF

  RFHDSP = 1._JPRB

  IF (MYLEVS(NFLEVL) == NFLEVG) THEN
    WRITE(NULOUT,'(A80)')  &
     & 'Equiv. modified damping times for DIV. and VOR. at the (pseudo) equator'  
    WRITE(NULOUT,'(2E16.5)') HDFRDIV * ZSTRET*2./RPI, HDFRVOR * ZSTRET*2./RPI 
    WRITE(NULOUT,'(A38,6E16.5)') ' DIV., VOR, T COEFFICIENT, vert. dep.:'&
     & , ZKDMN0, ZKVMN0, ZKTMN0 ,RFHDVR(NFLEVL),RFHDVR(NFLEVL/2),RFHDVR(1)  
  ENDIF

!  0.2 Latitudes and related coefficients

! Define pseudo-latitudes taking into account pseudostretching

  ZC2P1 = ZSTRET*ZSTRET + 1.0_JPRB
  ZC2M1 = ZSTRET*ZSTRET - 1.0_JPRB 

  DO JJ = 1, NDGLG
    ZTT = (ZC2P1*RMU(JJ)+ZC2M1)/(ZC2P1+ZC2M1*RMU(JJ))
    ZSNFI(JJ) = - ASIN(ZTT) 
  ENDDO
  ZSNFI(0)= -0.5_JPRB*RPI
  ZSNFI(NDGLG+1)= 0.5_JPRB*RPI
  ZDFI0 = ZSNFI(1)+0.5_JPRB*RPI
  ZDFIN = ZSNFI(NDGLG)-0.5_JPRB*RPI

!  Midpoints and delta(fi)

  DO JJ = 1, NDGLG+1
    ZFIP(JJ) = 0.5_JPRB*(ZSNFI(JJ)+ZSNFI(JJ-1))
    ZDFI(JJ) = ZSNFI(JJ)-ZSNFI(JJ-1)
  ENDDO

! centered delta fi etc 

  DO JJ = 1, NDGLG
    ZDFIC(JJ) = ZFIP(JJ+1)-ZFIP(JJ)
    ZRA(JJ) = COS(ZFIP(JJ))/ZDFI(JJ)
    ZRC(JJ) = COS(ZFIP(JJ+1))/ZDFI(JJ+1)
    RSCR(JJ) = (SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ)))/RKDMN
    RSCRV(JJ) = (SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ)))/RKVMN
  ENDDO                                                       

  IF (LL3D) THEN
    DO JJ = 1, NDGLG
      RSCRT(JJ) = (SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ)))/RKTMN 
      RSCRQ(JJ) = (SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ)))/RKQMN 
      RSCRO3(JJ) = (SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ)))/RKO3MN 
      RSCRS(JJ) = (SIN(ZFIP(JJ+1))-SIN(ZFIP(JJ)))/RKSMN
    ENDDO
  ENDIF

!  0.3 Coefficients for polar extrapolation (not used currently)

  RPWEN2 = -ZDFI(1)**2/(ZDFI(2)*(ZDFI(2)+2.0_JPRB*ZDFI(1)))
  RPWEN1 = 1.0_JPRB + RPWEN2
  RPWES2 = -ZDFI(NDGLG+1)**2/(ZDFI(NDGLG)*(ZDFI(NDGLG)+2.0_JPRB*ZDFI(NDGLG+1)))
  RPWES1 = 1.0_JPRB + RPWES2

! Pole values for some coeffs

  RSCR(0) = 1.0_JPRB/RKDMN
  RSCR(NDGLG+1) = 1.0_JPRB/RKDMN
  RSCRV(0) = 1.0_JPRB/RKVMN
  RSCRV(NDGLG+1) = 1.0_JPRB/RKVMN
  IF (LL3D) THEN
    RSCRT(0) = 1.0_JPRB/RKTMN
    RSCRT(NDGLG+1) = 1.0_JPRB/RKTMN
    RSCRQ(0) = 1.0_JPRB/RKQMN
    RSCRQ(NDGLG+1) = 1.0_JPRB/RKQMN
    RSCRO3(0) = 1.0_JPRB/RKO3MN
    RSCRO3(NDGLG+1) = 1.0_JPRB/RKO3MN
    RSCRS(0) = 1.0_JPRB/RKSMN
    RSCRS(NDGLG+1) = 1.0_JPRB/RKSMN
  ENDIF

  IF (MYLEVS(NFLEVL) == NFLEVG) THEN
    WRITE(NULOUT,*) ' DIV. COEFFICIENT (in latitude):'
    WRITE(NULOUT,'(1X,7E12.5)') (RKDMN/ZDT/ZDFIC(J),J=1,NDGLG,15)
  ENDIF

! -----------------------------------------------------------------------

!  1. Initialize coefficients of diffusion solver, case  M #0

  DO JM = 1, NSMAX

    IJST = NDGNH - NDGLU(JM)+1
    IJST = MAX(IJST, 1)
    IJEN = NDGLG + 1 - IJST
    IPN = IJST - 1
    IPP = IJEN + 1

! common coefficients for all arrays

    DO JL = 1, NFLEVL
      DO JJ = IJST, IJEN
        ZDLAM = 2.0_JPRB*RPI/REAL(NLOENG(JJ),JPRB)
        ZSNAF2 = 4.0_JPRB*SIN(0.5_JPRB*ZDLAM*REAL(JM,JPRB))**2/(ZDLAM**2)
        ZSC = 0.5_JPRB*ZSNAF2 * ZDFIC(JJ)&
         & * (1.0_JPRB/COS(ZFIP(JJ))+1.0_JPRB/COS(ZFIP(JJ+1)))  
        ZBD(4,JL,JJ) = -(ZSC + ZRA(JJ) + ZRC(JJ))/RA**2
        ZBD(1,JL,JJ) = ZBD(4,JL,JJ)
        ZCD(3,JL,JJ) = 0.0_JPRB
        ZCD(2,JL,JJ) = 0.0_JPRB
        ZCD(4,JL,JJ) = ZRC(JJ)/RA**2
        ZCD(1,JL,JJ) = ZRC(JJ)/RA**2
      ENDDO
      ZCD(1,JL,IPN) = 0.0_JPRB
      ZCD(4,JL,IPN) = 0.0_JPRB
      ZCD(2,JL,IPN) = 0.0_JPRB
      ZCD(3,JL,IPN) = 0.0_JPRB
      ZBD(1,JL,IPN) = 1.0_JPRB
      ZBD(2,JL,IPN) = 0.0_JPRB
      ZBD(3,JL,IPN) = 0.0_JPRB
      ZBD(4,JL,IPN) = 1.0_JPRB
      ZBD(1,JL,IPP) = 1.0_JPRB
      ZBD(2,JL,IPP) = 0.0_JPRB
      ZBD(3,JL,IPP) = 0.0_JPRB
      ZBD(4,JL,IPP) = 1.0_JPRB
    ENDDO
! subdiagonal matrix  (this matrix is diagonal with equal elements)
    RFDAAM(IPP,JM) = 0.0_JPRB
    RFDAAM(IPN,JM) = 0.0_JPRB
    DO JJ = IJST,IJEN
      RFDAAM(JJ,JM) = ZRA(JJ)/RA**2
    ENDDO
!  Initialize coefficients for 2x2 block tridiagonal solver

! array for divergence diffusion

    DO JL = 1, NFLEVL
!      RFDAL(5,JL,IPP,JM) = _ZERO_
      DO JJ = IJST,IJEN
!        RFDAL(5,JL,JJ,JM) = ZRA(JJ)/RA**2
        ZBD(3,JL,JJ) = - RSCR(JJ)*RKDMN
        ZBD(2,JL,JJ) = RSCR(JJ)/RFHDDV(JL)
      ENDDO
    ENDDO
    CALL CCFHD(IPN,IPP,NDGLG+1,NFLEVL,ZBD,ZCD,RFDAAM(0,JM),RFDAL(1,1,0,JM))

! array for vorticity diffusion (actually used for horiz. velocities)

    DO JL = 1, NFLEVL
      DO JJ = IJST,IJEN
        ZBD(3,JL,JJ) = - RSCRV(JJ)*RKVMN
        ZBD(2,JL,JJ) = RSCRV(JJ)/RFHDVR(JL)
      ENDDO
    ENDDO
    CALL CCFHD(IPN,IPP,NDGLG+1,NFLEVL,ZBD,ZCD,RFDAAM(0,JM),RFVAL(1,1,0,JM))

    IF (LL3D) THEN

! array for T diffusion

      DO JL = 1, NFLEVL
        DO JJ = IJST,IJEN
          ZBD(3,JL,JJ) = - RSCRT(JJ)*RKTMN
          ZBD(2,JL,JJ) = RSCRT(JJ)/RFHDT(JL)
        ENDDO
      ENDDO
      CALL CCFHD(IPN,IPP,NDGLG+1,NFLEVL,ZBD,ZCD,RFDAAM(0,JM),RFTAL(1,1,0,JM))

! array for q diffusion

      IF (YQ%LSP) THEN
        DO JL = 1, NFLEVL
          DO JJ = IJST,IJEN
            ZBD(3,JL,JJ) = - RSCRQ(JJ)*RKQMN
            ZBD(2,JL,JJ) = RSCRQ(JJ)/RFHDQ(JL)
          ENDDO
        ENDDO
        CALL CCFHD(IPN,IPP,NDGLG+1,NFLEVL,ZBD,ZCD,RFDAAM(0,JM),RFQAL(1,1,0,JM))
      ENDIF

! array for O3 diffusion

      IF (YO3%LSP) THEN
        DO JL = 1, NFLEVL
          DO JJ = IJST,IJEN
            ZBD(3,JL,JJ) = - RSCRO3(JJ)*RKO3MN
            ZBD(2,JL,JJ) = RSCRO3(JJ)/RFHDO3(JL)
          ENDDO
        ENDDO
        CALL CCFHD(IPN,IPP,NDGLG+1,NFLEVL,ZBD,ZCD,RFDAAM(0,JM),RFO3AL(1,1,0,JM))
      ENDIF

! array for passive scalars diffusion

      IF (NFPASS > 0) THEN
        DO JL = 1, NFLEVL
          DO JJ = IJST,IJEN
            ZBD(3,JL,JJ) = - RSCRS(JJ)*RKSMN
            ZBD(2,JL,JJ) = RSCRS(JJ)/RFHDSV(JL)
          ENDDO
        ENDDO
        CALL CCFHD(IPN,IPP,NDGLG+1,NFLEVL,ZBD,ZCD,RFDAAM(0,JM),RFSAL(1,1,0,JM))
      ENDIF

    ENDIF
! now shift the auxiliary array to the beginning, as RF(X)AL
    IF (IPN /= 0) THEN
      DO JJ = IPN, IPP
        RFDAAM(JJ-IPN,JM) = RFDAAM(JJ,JM)
      ENDDO
    ENDIF

  ENDDO

! -----------------------------------------------------------------------

! 2. Initialize coefficients for M=0

  DO JL = 1, NFLEVL
    DO  JJ = 1, NDGLG
      ZBD(1,JL,JJ) = -(ZRA(JJ) + ZRC(JJ))/RA**2
      ZCD(1,JL,JJ) = ZRC(JJ)/RA**2
      ZBD(4,JL,JJ) = ZBD(1,JL,JJ)
      ZCD(4,JL,JJ) = ZRC(JJ)/RA**2
      ZCD(2,JL,JJ) = 0.0_JPRB
      ZCD(3,JL,JJ) = 0.0_JPRB
    ENDDO
    ZCD(4,JL,0) = 4.0_JPRB/(ZDFI0*RA)**2
    ZCD(1,JL,0) = 4.0_JPRB/(ZDFI0*RA)**2
    ZBD(4,JL,0) = -4.0_JPRB/(ZDFI0*RA)**2
    ZBD(3,JL,0) = -1.0_JPRB
    ZBD(3,JL,NDGLG+1) = -1.0_JPRB
    ZBD(1,JL,0) = -4.0_JPRB/(ZDFI0*RA)**2
    ZBD(4,JL,NDGLG+1) = -4.0_JPRB/(ZDFIN*RA)**2
    ZBD(1,JL,NDGLG+1) = -4.0_JPRB/(ZDFIN*RA)**2
    ZCD(2,JL,0) = 0.0_JPRB
    ZCD(3,JL,0) = 0.0_JPRB
  ENDDO

! subdiagonal matrix (it is diagonam with equal elements)

  RFDAAM(NDGLG+1,0) = 4.0_JPRB/(ZDFIN*RA)**2
  RFDAAM(0,0) = -4.0_JPRB/(ZDFI0*RA)**2
  DO JJ = 1, NDGLG
    RFDAAM(JJ,0) = ZRA(JJ)/RA**2
  ENDDO

! array for divergence diffusion

  DO JL = 1, NFLEVL
    DO JJ = 1, NDGLG
      ZBD(2,JL,JJ) = RSCR(JJ)/RFHDDV(JL)
      ZBD(3,JL,JJ) = -RSCR(JJ)*RKDMN
    ENDDO
    ZBD(2,JL,0) = 1.0_JPRB/(RKDMN*RFHDDV(JL))
    ZBD(2,JL,NDGLG+1) = 1.0_JPRB/(RKDMN*RFHDDV(JL))
  ENDDO
  CALL CCFHD(0,NDGLG+1,NDGLG+1,NFLEVL,ZBD,ZCD,RFDAAM(0,0),RFDAL(1,1,0,0))

! array for vorticity diffusion (actually used for velocity components)

  DO JL = 1, NFLEVL
    DO JJ = 1, NDGLG
      ZBD(2,JL,JJ) = RSCRV(JJ)/RFHDVR(JL)
      ZBD(3,JL,JJ) = -RSCRV(JJ)*RKVMN
    ENDDO
    ZBD(2,JL,0) = 1.0_JPRB/(RKVMN*RFHDVR(JL))
    ZBD(2,JL,NDGLG+1) = 1.0_JPRB/(RKVMN*RFHDVR(JL))
  ENDDO
  CALL CCFHD(0,NDGLG+1,NDGLG+1,NFLEVL,ZBD,ZCD,RFDAAM(0,0),RFVAL(1,1,0,0))

  IF (LL3D) THEN

! array for T diffusion

    DO JL = 1, NFLEVL
      DO JJ = 1, NDGLG
        ZBD(2,JL,JJ) = RSCRT(JJ)/RFHDT(JL)
        ZBD(3,JL,JJ) = -RSCRT(JJ)*RKTMN
      ENDDO
      ZBD(2,JL,0) = 1.0_JPRB/(RKTMN*RFHDT(JL))
      ZBD(2,JL,NDGLG+1) = 1.0_JPRB/(RKTMN*RFHDT(JL))
    ENDDO
    CALL CCFHD(0,NDGLG+1,NDGLG+1,NFLEVL,ZBD,ZCD,RFDAAM(0,0),RFTAL(1,1,0,0))

! array for q diffusion

    IF (YQ%LSP) THEN
      DO JL = 1, NFLEVL
        DO JJ = 1, NDGLG
          ZBD(2,JL,JJ) = RSCRQ(JJ)/RFHDQ(JL)
          ZBD(3,JL,JJ) = -RSCRQ(JJ)*RKQMN
        ENDDO
        ZBD(2,JL,0) = 1.0_JPRB/(RKQMN*RFHDQ(JL))
        ZBD(2,JL,NDGLG+1) = 1.0_JPRB/(RKQMN*RFHDQ(JL))
      ENDDO
      CALL CCFHD(0,NDGLG+1,NDGLG+1,NFLEVL,ZBD,ZCD,RFDAAM(0,0),RFQAL(1,1,0,0))
    ENDIF

! array for O3 diffusion

    IF (YO3%LSP) THEN
      DO JL = 1, NFLEVL
        DO JJ = 1, NDGLG
          ZBD(2,JL,JJ) = RSCRO3(JJ)/RFHDO3(JL)
          ZBD(3,JL,JJ) = -RSCRO3(JJ)*RKO3MN
        ENDDO
        ZBD(2,JL,0) = 1.0_JPRB/(RKO3MN*RFHDO3(JL))
        ZBD(2,JL,NDGLG+1) = 1.0_JPRB/(RKO3MN*RFHDO3(JL))
      ENDDO
      CALL CCFHD(0,NDGLG+1,NDGLG+1,NFLEVL,ZBD,ZCD,RFDAAM(0,0),RFO3AL(1,1,0,0))
    ENDIF

! array for passive scalars diffusion

    IF (NFPASS > 0) THEN
      DO JL = 1, NFLEVL
        DO JJ = 1, NDGLG
          ZBD(2,JL,JJ) = RSCRS(JJ)/RFHDSV(JL)
          ZBD(3,JL,JJ) = -RSCRS(JJ)*RKSMN
        ENDDO
        ZBD(2,JL,0) = 1.0_JPRB/(RKSMN*RFHDSV(JL))
        ZBD(2,JL,NDGLG+1) = 1.0_JPRB/(RKSMN*RFHDSV(JL))
      ENDDO
      CALL CCFHD(0,NDGLG+1,NDGLG+1,NFLEVL,ZBD,ZCD,RFDAAM(0,0),RFSAL(1,1,0,0))
    ENDIF

  ENDIF

ENDIF

! ------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFGPHD',1,ZHOOK_HANDLE)
END SUBROUTINE SUFGPHD
