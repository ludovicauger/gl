SUBROUTINE SUHDU

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,LSPT     ,NS3D     ,NFTHER
USE YOMCT0   , ONLY : NOPGMR
USE YOMDYN   , ONLY : RDIVOR   ,RDIDIV   ,RDITG    ,RDIGFL   ,&
 & RDISP    ,GMR      ,RDUVOR   ,&
 & RDUDIV   ,RDUT     ,RDUQ     ,RDUO3    ,&
 & RDUSP    ,RDHU     ,TDT      ,HDUTIME  
USE YOMLUN   , ONLY : NULOUT
USE YOMLAP   , ONLY : NSE0
USE YOMMP    , ONLY : MYSETV   ,NPTRLL
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YQ       ,YO3

#ifdef DOC

!**** *SUHDU*   - Initialize the unified horizontal diffusion operator.

!     Purpose.    Initialize the unified horizontal diffusion operator,
!     --------    in case of stretching and second-order polynomial
!                 for approximation of (map factor)**r (case NOPGMR=2).
!                 The order in RHDU is assumed to be the following one:
!                 - 2D model: VOR,DIV,equivalent height.
!                 - 3D hyd model: VOR,DIV,T,GFL,ln(prehyd). 
!                 It has to be consistent with the one of arrays ZSPX and ZSPY
!                 in SPCHOR.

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
!        M.Hamrud    : 03-08-01 GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

REAL(KIND=JPRB) :: ZD(NFLEVL*NS3D+1,0:NSMAX)
REAL(KIND=JPRB) :: ZE(NFLEVL*NS3D+1,0:NSMAX)
REAL(KIND=JPRB) :: ZF(NFLEVL*NS3D+1,0:NSMAX)
REAL(KIND=JPRB) :: ZES(NFLEVL*NS3D+1,0:NSMAX)
REAL(KIND=JPRB) :: ZFS(NFLEVL*NS3D+1,0:NSMAX)

INTEGER(KIND=JPIM) :: IL, IS0, ISE, IVTH, JGFL, JL, JM, JN

REAL(KIND=JPRB) :: ZDT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "suher.intfb.h"

!      ----------------------------------------------------------------

!*       1.    INITIALIZE UNIFIED HORIZONTAL DIFFUSION OPERATOR.
!              -------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUHDU',0,ZHOOK_HANDLE)
ZDT=ABS(TDT)
IF(HDUTIME /= ZDT.AND.NOPGMR == 2)THEN

  WRITE(NULOUT,'(A)')&
   & ' SUHDU: COMPUTES UNIFIED HORIZONTAL DIFFUSION OPERATOR.'  
  HDUTIME=ZDT

! * Preliminary set ZD to 1., ZE,ZF,ZES,ZFS to zero.

  ZD=1._JPRB
  ZE=0._JPRB
  ZF=0._JPRB
  ZES=0._JPRB
  ZFS=0._JPRB

! * Definite computation of ZD,ZE,ZF,ZES,ZFS, then call to SUHER.

  WAVE_LOOP : DO JM=0,NSMAX
    IS0=NSE0(JM)

!         1.1   DIVERGENCE, VORTICITY.

    DO JL=1,NFLEVL

      DO JN=JM,NSMAX
        ISE=IS0+JN+1-JM
        ZD(JL       ,JN)=1.0_JPRB+GMR(ISE,1)*RDUVOR(JL,JN)*ZDT+RDIVOR(JL,JN)*ZDT
        ZD(JL+NFLEVL,JN)=1.0_JPRB+GMR(ISE,1)*RDUDIV(JL,JN)*ZDT+RDIDIV(JL,JN)*ZDT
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

!         1.2   THERMODYNAMIC VARIABLES OTHER THAN GFL (3D).

    IVTH=0

    IF (LSPT) THEN

!           1.2.1  Temperature.

      IVTH=IVTH+1
      IL=NFLEVL*(2+IVTH-1)

      DO JL=1,NFLEVL

        DO JN=JM,NSMAX
          ISE=IS0+JN+1-JM
          ZD(JL+IL,JN)=1.0_JPRB+GMR(ISE,1)*RDUT(JL,JN)*ZDT &
           & +RDITG(NPTRLL(MYSETV)-1+JL,JN)*ZDT  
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

    IF (IVTH /= NFTHER) THEN
      WRITE (NULOUT,*)
      WRITE (NULOUT,*)' SUHDU: ERROR NUMBER OF NON-GFL THERMODYNAMIC VARIABLES.'
      WRITE (NULOUT,*)
      CALL ABOR1('SUHDU: ABOR1 CALLED')
    ENDIF

!         1.3   GFL VARIABLES (3D).

!   * This part will be rewritten in the future in a simpler way
!     when eliminating the old "unified diffusion" (LNEWHDU=F);
!     in the final way of writing, only RDIGFL will be used,
!     the RDU[X] will disappear, (GMR(.,3);ZFS;ZF) will disappear,
!     and there will remain only one loop on JL for all GFL variables.
!     Provisionally we are obliged to keep one piece of code per
!     variable since array RDUGFL does not exist.
!     The current following assumptions are done:
!     - "q" is diffused using RDUQ and RDIGFL(.,.,YQ%MPSP).
!     - "O3" is diffused using RDUO3 and RDIGFL(.,.,YO3%MPSP).
!     - The other GFL variables are not diffused
!       (value of ZD,ZE,ZES,ZF,ZFS is not modified in this case).

    DO JGFL=1,YGFL%NUMFLDS
      IF (YGFLC(JGFL)%LSP) THEN
        IVTH=IVTH+1
        IL=NFLEVL*(2+IVTH-1)
        IF (YGFLC(JGFL)%MPSP == YQ%MPSP) THEN
!         * the current "GFL" variable is "q":
          DO JL=1,NFLEVL
            DO JN=JM,NSMAX
              ISE=IS0+JN+1-JM
              ZD(JL+IL,JN)=1.0_JPRB+GMR(ISE,1)*RDUQ(JL,JN)*ZDT+RDIGFL(JL,JN,YQ%MPSP)*ZDT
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
        ELSEIF (YGFLC(JGFL)%MPSP == YO3%MPSP) THEN
!         * the current "GFL" variable is "O3":
          DO JL=1,NFLEVL
            DO JN=JM,NSMAX
              ISE=IS0+JN+1-JM
              ZD(JL+IL,JN)=1.0_JPRB+GMR(ISE,1)*RDUO3(JL,JN)*ZDT+RDIGFL(JL,JN,YO3%MPSP)*ZDT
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
      ENDIF
    ENDDO

!         1.4   SURFACE PRESSURE (3D) OR EQUIVALENT HEIGHT (2D).

    IL=NFLEVL*NS3D+1

    DO JN=JM,NSMAX
      ISE=IS0+JN+1-JM
      ZD(IL,JN)=1.0_JPRB+GMR(ISE,1)*RDUSP(JN)*ZDT+RDISP(JN)*ZDT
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

    IL=NFLEVL*NS3D+1

    CALL SUHER(NSMAX+1-JM,IL,IL,ZD(1,JM),ZE(1,JM),ZES(1,JM),&
     & ZF(1,JM),ZFS(1,JM),RDHU(1,IS0+1,1),RDHU(1,IS0+1,2),&
     & RDHU(1,IS0+1,3),RDHU(1,IS0+1,4),RDHU(1,IS0+1,5))  

  ENDDO WAVE_LOOP

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUHDU',1,ZHOOK_HANDLE)
END SUBROUTINE SUHDU
