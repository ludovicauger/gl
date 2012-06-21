SUBROUTINE SPC2AD(CDCONF,KM)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPSP
USE YOMCT0   , ONLY : NCONF    ,NOPGMR   ,LSLAG    ,LSIDG
USE YOMCST   , ONLY : ROMEGA
USE YOMDYN   , ONLY : RDIVOR   ,RDIDIV   ,RDISP    ,RDHU     ,&
            &SCGMAP   ,SIVP     ,SIHEG    ,SIHEG2   ,TDT      ,&
            &BETADT   ,VESL     ,LIMPF
USE YOMLAP   , ONLY : NASM0    ,NSE0     ,RLAPDI   ,RLAPIN
USE YOMGEM   , ONLY : RSTRET

#ifdef DOC

!**** *SPC2AD* - SPECTRAL SPACE COMPUTATIONS MULTITASKED ON ZONAL WAVE NUMBER:
!                 ADJOINT.

!                Caution! Only works for a triangular troncature, i.e.
!                         NASRN(n)=n.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPC2AD(CDCONF,KM)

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
!        Called by SPC2MAD.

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
!        Modified MAR 1994 by K. YESSAD: semi-implicit computations
!           with not reduced divergence + new formulation of variable
!           mesh horizontal diffusion + multitasking on m instead of n.
!        K. YESSAD (APRIL 1994): Unified horizontal diffusion scheme.
!        K. YESSAD (MARCH 1995):
!            - Real/imag parts stored in conventional order in work arrays
!              as it is already made in SPC.
!            - Use new array NSE0 (of YOMLAP) to define IS0.
!        Modified 95-06-06 L.Isaksen   Reordering of spectral arrays
!        K. YESSAD (NOV 1995): removal of HDC horizontal diffusion scheme.
!        M. TOLSTYKH (10/1996): Fourier space horizontal diffusion.
!        Modified 98-07-28 by C. Temperton: LIMPF option added

!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KM



CHARACTER*1 CDCONF

REAL_B :: ZSPDIV(KM:NSMAX,2)
REAL_B :: ZSPVOR(KM:NSMAX,2)
REAL_B :: ZSPDIVG(KM:NSMAX,2)
REAL_B :: ZSPSP(KM:NSMAX,2)

REAL_B :: ZSDIV(KM:NSMAX,2)

REAL_B :: ZSPX(3,KM:NSMAX,2)
REAL_B :: ZSPY(3,KM:NSMAX,2)

REAL_B :: ZALPHA (KM:NSMAX+1)
REAL_B :: ZDENIM (KM:NSMAX+1)
REAL_B :: ZEPSI  (KM:NSMAX)
REAL_B :: ZFPLUS (KM:NSMAX+1)
REAL_B :: ZFMINUS(KM:NSMAX+1)

REAL_B :: ZY(2,KM:NSMAX)
REAL_B :: ZX(2,KM:NSMAX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, IL, ILO, IS0, IS02, ISE, JI, JL, JN

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLGRW, LLSHW, LLVEQ

!     LOCAL REAL SCALARS
REAL_B :: ZAL, ZBDT, ZBDT2, ZEM, ZEN, ZF, ZTEMP



!     II=1 if KM=0, II=2 if KM different from 0.
II=1+MIN(1,IABS(KM))
IS0=NSE0(KM)
IS02=0

LLSHW=NCONF == 201.OR.NCONF == 121.OR.NCONF == 321.OR.&
      &NCONF == 421.OR.NCONF == 521.OR.NCONF == 621.OR.&
      &NCONF == 821
LLVEQ=NCONF == 202.OR.NCONF == 122.OR.NCONF == 322.OR.&
      &NCONF == 422.OR.NCONF == 522.OR.NCONF == 622
LLGRW=NCONF == 203.OR.NCONF == 123.OR.NCONF == 323.OR.&
      &NCONF == 423.OR.NCONF == 523.OR.NCONF == 623

IF(.NOT.(LLSHW.OR.LLVEQ.OR.LLGRW))THEN
  CALL ABOR1(' = SPC2AD = ERROR NCONF ')
ENDIF

!     ------------------------------------------------------------------

IF (LLSHW.OR.LLVEQ.OR.LLGRW) THEN

  IF (CDCONF == 'A'.OR.CDCONF == 'I') THEN

!     ------------------------------------------------------------------

!*       6.    INITIAL MEMORY TRANSFER.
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

!*       5.    HORIZONTAL DIFFUSION ON WORK SPHERE.
!              ------------------------------------


    IF (CDCONF == 'A') THEN

      IF (NOPGMR == 0.OR.NOPGMR == 4) THEN

!             5.1  Horizontal diffusion on work sphere.


        DO JI=1,II
          DO JN=KM,NSMAX
            ZSPVOR(JN,JI)=ZSPVOR(JN,JI)/(_ONE_+TDT*RDIVOR(1,JN))
            ZSPDIV(JN,JI)=ZSPDIV(JN,JI)/(_ONE_+TDT*RDIDIV(1,JN))
            ZSPSP(JN,JI)=ZSPSP(JN,JI)/(_ONE_+TDT*RDISP(JN))
          ENDDO
        ENDDO

      ELSEIF (NOPGMR == 2) THEN

!             5.2  Unified horizontal diffusion scheme.


        DO JI=1,II
          DO JN=KM,NSMAX
            ZSPY(1,JN,JI)=ZSPVOR(JN,JI)*RLAPDI(JN)
            ZSPY(2,JN,JI)=ZSPDIV(JN,JI)*RLAPDI(JN)
            ZSPY(3,JN,JI)=ZSPSP (JN,JI)
          ENDDO
        ENDDO

        IL=3
        CALL MXTURE(NSMAX+1-KM,IL,IL,II,-3,.TRUE.,&
         &RDHU(1,IS0+1,1),RDHU(1,IS0+1,4),RDHU(1,IS0+1,5),&
         &ZSPY(1,KM,1),ZSPX(1,KM,1))
        CALL MXTURE(NSMAX+1-KM,IL,IL,II,2,.FALSE.,&
         &RDHU(1,IS0+1,1),RDHU(1,IS0+1,2),RDHU(1,IS0+1,3),&
         &ZSPY(1,KM,1),ZSPX(1,KM,1))

        DO JI=1,II
          DO JN=KM,NSMAX
            ZSPVOR(JN,JI)=ZSPX(1,JN,JI)*RLAPIN(JN)
            ZSPDIV(JN,JI)=ZSPX(2,JN,JI)*RLAPIN(JN)
            ZSPSP (JN,JI)=ZSPX(3,JN,JI)
          ENDDO
        ENDDO

      ENDIF

    ENDIF

!     ------------------------------------------------------------------

!*       4.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS FOR LINEAR GWD MODEL.
!              ---------------------------------------------------------


    IF (LLGRW) THEN
      DO JI=1,II
        DO JN=KM,NSMAX
          ZSPVOR(JN,JI)=_ZERO_
        ENDDO
      ENDDO
    ENDIF

!     ------------------------------------------------------------------

!*       3.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS FOR VORTICITY EQ. MODEL.
!              ------------------------------------------------------------


    IF (LLVEQ) THEN
      DO JI=1,II
        DO JN=KM,NSMAX
          ZSPDIV(JN,JI)=_ZERO_
          ZSPSP (JN,JI)=_ZERO_
        ENDDO
      ENDDO
    ENDIF

!     ------------------------------------------------------------------

!*       2.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS FOR SHALLOW WATER MODEL.
!              ------------------------------------------------------------


    IF (LLSHW) THEN

!*      2.6  Preliminary initialisations.


      IF (LSLAG) THEN
        ZBDT=(_ONE_+VESL)*_HALF_*TDT*BETADT
      ELSE
        ZBDT=_HALF_*TDT*BETADT
      ENDIF
      ZBDT2=(ZBDT*RSTRET)**2

!            Set up helper arrays for implicit Coriolis case

      IF (LIMPF) THEN
        ZEM=REAL(KM,JPRB)
        ZAL=_TWO_*ZBDT*ROMEGA*ZEM
        ILO=KM
        IF (KM == 0) THEN
          ZALPHA(0)=_ZERO_
          ZDENIM(0)=_ZERO_
          ZEPSI(0)=_ZERO_
          ILO=1
        ENDIF
        DO JL=ILO,NSMAX
          ZEN=REAL(JL,JPRB)
! !!! N.B. ZALPHA is set up with the negative of the value used in
!     SPC2, in order to simplify the manipulations with complex numbers
          ZALPHA(JL)=-ZAL/(ZEN*(ZEN+_ONE_))
          ZDENIM(JL)=_ONE_/(_ONE_+ZALPHA(JL)**2)
          ZEPSI(JL)=SQRT((ZEN*ZEN-ZEM*ZEM)/(4.0_JPRB*ZEN*ZEN-_ONE_))
        ENDDO
        ZALPHA(NSMAX+1)=_ZERO_
        ZDENIM(NSMAX+1)=_ZERO_

        IF (KM == 0) THEN
          ZFPLUS(0)=_ZERO_
          ZFMINUS(0)=_ZERO_
        ENDIF
        ZF=_TWO_*ZBDT*ROMEGA
        DO JL=ILO,NSMAX-1
          ZEN=REAL(JL,JPRB)
          ZFPLUS(JL)=ZF*ZEN*ZEPSI(JL+1)/(ZEN+_ONE_)
          ZFMINUS(JL)=ZF*(ZEN+_ONE_)*ZEPSI(JL)/ZEN
        ENDDO
        ZEN=REAL(NSMAX,JPRB)
        ZFPLUS(NSMAX)=_ZERO_
        ZFMINUS(NSMAX)=ZF*(ZEN+_ONE_)*ZEPSI(NSMAX)/ZEN
        ZFPLUS(NSMAX+1)=_ZERO_
        ZFMINUS(NSMAX+1)=_ZERO_
      ENDIF

!*       2.4  Increment equivalent height.

      DO JI=1,II
        DO JN=KM,NSMAX
          ZSPDIVG(JN,JI)=-ZBDT*SIVP(1)*ZSPSP(JN,JI)
        ENDDO
      ENDDO

!*       2.5  Increment vorticity

      IF (LIMPF) THEN
        IF (KM == 0) THEN
          DO JN=2,NSMAX
            ZSPDIVG(JN,1)=ZSPDIVG(JN,1)&
             &-ZDENIM(JN-1)*ZFPLUS(JN-1)*ZSPVOR(JN-1,1)
          ENDDO
          DO JN=1,NSMAX-1
            ZSPDIVG(JN,1)=ZSPDIVG(JN,1)&
             &-ZDENIM(JN+1)*ZFMINUS(JN+1)*ZSPVOR(JN+1,1)
          ENDDO
        ELSE
          DO JN=KM+1,NSMAX
            ZSPDIVG(JN,1)=ZSPDIVG(JN,1)&
             &-ZDENIM(JN-1)*ZFPLUS(JN-1)*(ZSPVOR(JN-1,1)&
             &-ZALPHA(JN-1)*ZSPVOR(JN-1,2))
            ZSPDIVG(JN,2)=ZSPDIVG(JN,2)&
             &-ZDENIM(JN-1)*ZFPLUS(JN-1)*(ZSPVOR(JN-1,2)&
             &+ZALPHA(JN-1)*ZSPVOR(JN-1,1))
          ENDDO
          DO JN=KM,NSMAX-1
            ZSPDIVG(JN,1)=ZSPDIVG(JN,1)&
             &-ZDENIM(JN+1)*ZFMINUS(JN+1)*(ZSPVOR(JN+1,1)&
             &-ZALPHA(JN+1)*ZSPVOR(JN+1,2))
            ZSPDIVG(JN,2)=ZSPDIVG(JN,2)&
             &-ZDENIM(JN+1)*ZFMINUS(JN+1)*(ZSPVOR(JN+1,2)&
             &+ZALPHA(JN+1)*ZSPVOR(JN+1,1))
          ENDDO
        ENDIF
      ENDIF

!*       2.3  Solve Helmholtz equation


      IF (LSIDG) THEN
!               Adjoint of:
!               ZSPDIV=(DIVprim(t+dt)) --> ZSPDIVG=(GM**2 * DIVprim(t+dt)) .
        CALL MXPTMA(NSMAX+1-KM,1,1,II,SCGMAP(IS0+1,1),&
         &SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),&
         &SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),&
         &ZSPDIVG(KM,1),ZSDIV(KM,1))
        DO JI=1,II
          DO JN=KM,NSMAX
            ZSPDIV(JN,JI)=ZSPDIV(JN,JI)+ZSDIV(JN,JI)
          ENDDO
        ENDDO
      ELSE
!               Adjoint of:
!               ZSPDIV=(DIVprim(t+dt)) --> ZSPDIVG=(GMBAR**2 * DIVprim(t+dt)) .
        DO JI=1,II
          DO JN=KM,NSMAX
            ZSPDIV(JN,JI)=ZSPDIV(JN,JI)+ZSPDIVG(JN,JI)*RSTRET*RSTRET
          ENDDO
        ENDDO
      ENDIF
      IF (LSIDG) THEN
!               Adjoint of:
!               [ Inversion of two tridiagonal systems (Helmholtz equation)
!                  --> (DIVprim(t+dt)) ].
        IF (KM > 0) THEN
          CALL MXTURS(NSMAX+1-KM,1,1,II,&
           &SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3),&
           &ZSPDIV(KM,1),ZSDIV(KM,1))
        ELSEIF (KM == 0) THEN
          CALL MXTURE(NSMAX+1-KM,1,1,II,-3,.TRUE.,&
           &SIHEG(1,IS0+1,1),SIHEG2(1,IS02+1,2),&
           &SIHEG2(1,IS02+1,3),ZSPDIV(KM,1),ZSDIV(KM,1))
          CALL MXTURE(NSMAX+1-KM,1,1,II,2,.FALSE.,&
           &SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3),&
           &ZSPDIV(KM,1),ZSDIV(KM,1))
        ENDIF
      ELSEIF (LIMPF) THEN

!                Solve complex pentadiagonal system

!             (first have to transpose right-hand side)
        DO JI=1,II
          DO JN=KM,NSMAX
            ZX(JI,JN)=ZSPDIV(JN,JI)
          ENDDO
        ENDDO
        CALL SIMPLICO(KM,NSMAX,1,1,ZALPHA(KM),ZDENIM(KM),&
         &ZFMINUS(KM+1),ZFPLUS(KM-1),SIVP(1),RLAPDI(0),&
         &ZBDT2,ZX,ZY)
!             (now transpose result)
        DO JI=1,II
          DO JN=KM,NSMAX
            ZSDIV(JN,JI)=ZY(JI,JN)
          ENDDO
        ENDDO
      ELSE
!               Adjoint of:
!               [ Inversion of a diagonal system (Helmholtz equation)
!                  --> (DIVprim(t+dt)) ].
        DO JI=1,II
          DO JN=KM,NSMAX
            ZSDIV(JN,JI)=ZSPDIV(JN,JI)/(_ONE_-ZBDT2*SIVP(1)*RLAPDI(JN))
          ENDDO
        ENDDO
      ENDIF

!*      2.2  Computes right-hand side of Helmholtz equation.


!        For implicit Coriolis case, multiply rhs of vorticity equn by INV[J]
!        Careful : LIMPF assumes all n-values are available !

      IF (LIMPF) THEN
!        Add [F] * result to rhs of Helmholtz equation
!        (for adjoint, remember to use transpose of [F] !)

        DO JI=1,II
          DO JN=KM+1,NSMAX
            ZSPVOR(JN,JI)=ZSPVOR(JN,JI)+ZFPLUS(JN-1)*ZSDIV(JN-1,JI)
          ENDDO
          DO JN=KM,NSMAX-1
            ZSPVOR(JN,JI)=ZSPVOR(JN,JI)+ZFMINUS(JN+1)*ZSDIV(JN+1,JI)
          ENDDO
        ENDDO
!        (for adjoint, remember to use INV[J*] !)
        IF (KM > 0) THEN
          DO JN=KM,NSMAX
            ZTEMP=ZDENIM(JN)*(ZSPVOR(JN,2)+ZALPHA(JN)*ZSPVOR(JN,1))
            ZSPVOR(JN,1)=ZDENIM(JN)*(ZSPVOR(JN,1)-ZALPHA(JN)*ZSPVOR(JN,2))
            ZSPVOR(JN,2)=ZTEMP
          ENDDO
        ENDIF

      ENDIF

      IF (LSIDG) THEN
        DO JI=1,II
          IF (KM > 0) THEN
            DO JN=KM,NSMAX
              ZSPDIV(JN,JI)=RLAPIN(JN)*ZSDIV(JN,JI)
              ZSPSP(JN,JI)=ZSPSP(JN,JI)-ZBDT*ZSDIV(JN,JI)
            ENDDO
          ELSEIF (KM == 0) THEN
            DO JN=KM,NSMAX
              ZSPDIV(JN,JI)=ZSDIV(JN,JI)
              ZSPSP(JN,JI)=ZSPSP(JN,JI)-ZBDT*RLAPDI(JN)*ZSDIV(JN,JI)
            ENDDO
          ENDIF
        ENDDO
      ELSE
        DO JI=1,II
          DO JN=KM,NSMAX
            ZSPDIV(JN,JI)=ZSDIV(JN,JI)
            ZSPSP(JN,JI)=ZSPSP(JN,JI)-ZBDT*RLAPDI(JN)*ZSDIV(JN,JI)
          ENDDO
        ENDDO
      ENDIF

    ENDIF

!     ------------------------------------------------------------------

!*       1.    FINAL MEMORY TRANSFER.
!              ----------------------


    DO JI=1,II
      DO JN=KM,NSMAX
        ISE=NASM0(KM)+(JN-KM)*2+JI-1
        SPDIV(1,ISE)=ZSPDIV(JN,JI)
        SPVOR(1,ISE)=ZSPVOR(JN,JI)
        SPSP(ISE)=ZSPSP(JN,JI)
      ENDDO
    ENDDO

  ENDIF

ENDIF

RETURN
END SUBROUTINE SPC2AD
