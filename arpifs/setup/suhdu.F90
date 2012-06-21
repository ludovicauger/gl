SUBROUTINE SUHDU


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NSMAX    ,&
            &LSPT     ,LSPQ     ,LSPO3    ,LSPL     ,LSPI
USE YOMCT0   , ONLY : NOPGMR
USE YOMDYN   , ONLY : RDIVOR   ,RDIDIV   ,RDITG    ,RDIQ     ,&
           &RDIO3    ,RDISV    ,RDISP    ,GMR      ,RDUVOR   ,&
           &RDUDIV   ,RDUT     ,RDUQ     ,RDUO3    ,RDUSV    ,&
           &RDUSP    ,RDHU     ,TDT      ,HDUTIME
USE YOMLUN   , ONLY : NULOUT
USE YOMLAP   , ONLY : NSE0
USE YOMMP    , ONLY : MYSETV   ,NPTRLL

#ifdef DOC

!**** *SUHDU*   - Initialize the unified horizontal diffusion operator.

!     Purpose.    Initialize the unified horizontal diffusion operator,
!     --------    in case of stretching and second-order polynomial
!                 for approximation of (map factor)**r (case NOPGMR=2).

!**   Interface.
!     ----------
!        *CALL* *SUHDU

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YOMDYN

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!          Calls SUHER.
!          Called by SUDYN,CNT4,CNT4AD,CNT4TL,CNTACTND,EDFI3.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (APRIL 1994)

!     Modifications.
!     --------------
!        K. YESSAD (MARCH 1995): Use of array NSE0 (in YOMLAP) to define IS0.
!        L. Isaksen : 96-12-12  RDHU dimensioned using NFLEVL, RDIT global
!        K. YESSAD (99-08-05): Make possible use of spectral O3,ql,qi without
!          diffusion in stretched geometry.
!        M. SZCZECH (00-03-06): diffusion of thermodynamical ozone.
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE



!     LOCAL:
REAL_B :: ZD(NFLEVL*(2+NFTHER+NFPASS)+1,0:NSMAX)
REAL_B :: ZE(NFLEVL*(2+NFTHER+NFPASS)+1,0:NSMAX)
REAL_B :: ZF(NFLEVL*(2+NFTHER+NFPASS)+1,0:NSMAX)
REAL_B :: ZES(NFLEVL*(2+NFTHER+NFPASS)+1,0:NSMAX)
REAL_B :: ZFS(NFLEVL*(2+NFTHER+NFPASS)+1,0:NSMAX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IL, IS0, ISE, IVTH, JL, JM, JN, JV

!     LOCAL REAL SCALARS
REAL_B :: ZDT

!      ----------------------------------------------------------------

!*       1.    INITIALIZE UNIFIED HORIZONTAL DIFFUSION OPERATOR.
!              -------------------------------------------------

ZDT=ABS(TDT)
IF(HDUTIME /= ZDT.AND.NOPGMR == 2)THEN

  WRITE(NULOUT,'(A)')&
   &' SUHDU: COMPUTES UNIFIED HORIZONTAL DIFFUSION OPERATOR.'
  HDUTIME=ZDT

!
! * Preliminary set ZD to 1., ZE,ZF,ZES,ZFS to zero.
!

  ZD=1._JPRB
  ZE=0._JPRB
  ZF=0._JPRB
  ZES=0._JPRB
  ZFS=0._JPRB

!
! * Definite computation of ZD,ZE,ZF,ZES,ZFS, then call to SUHER.
!

  WAVE_LOOP : DO JM=0,NSMAX
    IS0=NSE0(JM)

!         1.1   DIVERGENCE, VORTICITY.

    DO JL=1,NFLEVL

      DO JN=JM,NSMAX
        ISE=IS0+JN+1-JM
        ZD(JL       ,JN)=_ONE_+GMR(ISE,1)*RDUVOR(JL,JN)*ZDT+RDIVOR(JL,JN)*ZDT
        ZD(JL+NFLEVL,JN)=_ONE_+GMR(ISE,1)*RDUDIV(JL,JN)*ZDT+RDIDIV(JL,JN)*ZDT
      ENDDO

      DO JN=JM,NSMAX-1
        ISE=IS0+JN+1-JM
        ZES(JL       ,JN)=GMR(ISE,2)*RDUVOR(JL,JN+1)*ZDT
        ZES(JL+NFLEVL,JN)=GMR(ISE,2)*RDUDIV(JL,JN+1)*ZDT
        ZE(JL       ,JN)=GMR(ISE,2)*RDUVOR(JL,JN)*ZDT
        ZE(JL+NFLEVL,JN)=GMR(ISE,2)*RDUDIV(JL,JN)*ZDT
      ENDDO

      DO JN=JM,NSMAX-2
        ISE=IS0+JN+1-JM
        ZFS(JL       ,JN)=GMR(ISE,3)*RDUVOR(JL,JN+2)*ZDT
        ZFS(JL+NFLEVL,JN)=GMR(ISE,3)*RDUDIV(JL,JN+2)*ZDT
        ZF(JL       ,JN)=GMR(ISE,3)*RDUVOR(JL,JN)*ZDT
        ZF(JL+NFLEVL,JN)=GMR(ISE,3)*RDUDIV(JL,JN)*ZDT
      ENDDO
    ENDDO

!         1.2   THERMODYNAMIC VARIABLES (3D).

    IVTH=0

    IF (LSPT) THEN

!           1.2.1  Temperature.

      IVTH=IVTH+1
      IL=NFLEVL*(2+IVTH-1)

      DO JL=1,NFLEVL

        DO JN=JM,NSMAX
          ISE=IS0+JN+1-JM
          ZD(JL+IL,JN)=_ONE_+GMR(ISE,1)*RDUT(JL,JN)*ZDT &
           &+RDITG(NPTRLL(MYSETV)-1+JL,JN)*ZDT
        ENDDO

        DO JN=JM,NSMAX-1
          ISE=IS0+JN+1-JM
          ZES(JL+IL,JN)=GMR(ISE,2)*RDUT(JL,JN+1)*ZDT
          ZE(JL+IL,JN)=GMR(ISE,2)*RDUT(JL,JN)*ZDT
        ENDDO

        DO JN=JM,NSMAX-2
          ISE=IS0+JN+1-JM
          ZFS(JL+IL,JN)=GMR(ISE,3)*RDUT(JL,JN+2)*ZDT
          ZF(JL+IL,JN)=GMR(ISE,3)*RDUT(JL,JN)*ZDT
        ENDDO

      ENDDO

    ENDIF

    IF (LSPQ) THEN

!           1.2.2  Specific humidity.

      IVTH=IVTH+1
      IL=NFLEVL*(2+IVTH-1)

      DO JL=1,NFLEVL

        DO JN=JM,NSMAX
          ISE=IS0+JN+1-JM
          ZD(JL+IL,JN)=_ONE_+GMR(ISE,1)*RDUQ(JL,JN)*ZDT+RDIQ(JL,JN)*ZDT
        ENDDO

        DO JN=JM,NSMAX-1
          ISE=IS0+JN+1-JM
          ZES(JL+IL,JN)=GMR(ISE,2)*RDUQ(JL,JN+1)*ZDT
          ZE(JL+IL,JN)=GMR(ISE,2)*RDUQ(JL,JN)*ZDT
        ENDDO

        DO JN=JM,NSMAX-2
          ISE=IS0+JN+1-JM
          ZFS(JL+IL,JN)=GMR(ISE,3)*RDUQ(JL,JN+2)*ZDT
          ZF(JL+IL,JN)=GMR(ISE,3)*RDUQ(JL,JN)*ZDT
        ENDDO

      ENDDO

    ENDIF

    IF (LSPO3) THEN

!           1.2.3  Ozon.

      IVTH=IVTH+1
      IL=NFLEVL*(2+IVTH-1)

      DO JL=1,NFLEVL

        DO JN=JM,NSMAX
          ISE=IS0+JN+1-JM
          ZD(JL+IL,JN)=_ONE_+GMR(ISE,1)*RDUO3(JL,JN)*ZDT+RDIO3(JL,JN)*ZDT
        ENDDO

        DO JN=JM,NSMAX-1
          ISE=IS0+JN+1-JM
          ZES(JL+IL,JN)=GMR(ISE,2)*RDUO3(JL,JN+1)*ZDT
          ZE(JL+IL,JN)=GMR(ISE,2)*RDUO3(JL,JN)*ZDT
        ENDDO

        DO JN=JM,NSMAX-2
          ISE=IS0+JN+1-JM
          ZFS(JL+IL,JN)=GMR(ISE,3)*RDUO3(JL,JN+2)*ZDT
          ZF(JL+IL,JN)=GMR(ISE,3)*RDUO3(JL,JN)*ZDT
        ENDDO

      ENDDO

    ENDIF

    IF (LSPL) THEN

!           1.2.4  Liquid water.

      IVTH=IVTH+1

!   * Currently no diffusion is applied to this variable.

    ENDIF

    IF (LSPI) THEN

!           1.2.5  Ice.

      IVTH=IVTH+1

!   * Currently no diffusion is applied to this variable.

    ENDIF

    IF (IVTH /= NFTHER) THEN
      WRITE (NULOUT,*)
      WRITE (NULOUT,*)' SUHDU: ERROR NUMBER OF THERMODYNAMIC VARIABLES.'
      WRITE (NULOUT,*)
      CALL ABOR1('SUHDU: ABOR1 CALLED')
    ENDIF

!         1.3   PASSIVE SCALARS.

    DO JV=1,NFPASS
      IL=NFLEVL*(2+NFTHER+JV-1)

      DO JL=1,NFLEVL

        DO JN=JM,NSMAX
          ISE=IS0+JN+1-JM
          ZD(JL+IL,JN)=_ONE_+GMR(ISE,1)*RDUSV (JL,JN)*ZDT+RDISV (JL,JN)*ZDT
        ENDDO

        DO JN=JM,NSMAX-1
          ISE=IS0+JN+1-JM
          ZES(JL+IL,JN)=GMR(ISE,2)*RDUSV (JL,JN+1)*ZDT
          ZE(JL+IL,JN)=GMR(ISE,2)*RDUSV (JL,JN)*ZDT
        ENDDO

        DO JN=JM,NSMAX-2
          ISE=IS0+JN+1-JM
          ZFS(JL+IL,JN)=GMR(ISE,3)*RDUSV (JL,JN+2)*ZDT
          ZF(JL+IL,JN)=GMR(ISE,3)*RDUSV (JL,JN)*ZDT
        ENDDO

      ENDDO

    ENDDO

!         1.4   SURFACE PRESSURE (3D) OR EQUIVALENT HEIGHT (2D).


    IL=NFLEVL*(2+NFTHER+NFPASS)+1

    DO JN=JM,NSMAX
      ISE=IS0+JN+1-JM
      ZD(IL,JN)=_ONE_+GMR(ISE,1)*RDUSP(JN)*ZDT+RDISP(JN)*ZDT
    ENDDO

    DO JN=JM,NSMAX-1
      ISE=IS0+JN+1-JM
      ZES(IL,JN)=GMR(ISE,2)*RDUSP(JN+1)*ZDT
      ZE(IL,JN)=GMR(ISE,2)*RDUSP(JN)*ZDT
    ENDDO

    DO JN=JM,NSMAX-2
      ISE=IS0+JN+1-JM
      ZFS(IL,JN)=GMR(ISE,3)*RDUSP(JN+2)*ZDT
      ZF(IL,JN)=GMR(ISE,3)*RDUSP(JN)*ZDT
    ENDDO

!         1.5   LU FACTORISATION OF PENTADIAGONAL MATRIX.


    IL=NFLEVL*(2+NFTHER+NFPASS)+1

    CALL SUHER(NSMAX+1-JM,IL,IL,ZD(1,JM),ZE(1,JM),ZES(1,JM)&
     &,ZF(1,JM),ZFS(1,JM),RDHU(1,IS0+1,1),RDHU(1,IS0+1,2)&
     &,RDHU(1,IS0+1,3),RDHU(1,IS0+1,4),RDHU(1,IS0+1,5))

  ENDDO WAVE_LOOP

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUHDU
