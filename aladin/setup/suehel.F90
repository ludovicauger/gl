SUBROUTINE SUEHEL(KSTEP)

!**** *SUEHEL*   - Initialize the solver of the Helmholz equation
!                             for ALADIN

!     Purpose.    Initialize the solver of the Helmholz equation
!     --------    in the semi-implicit for ALADIN

!**   Interface.
!     ----------
!        *CALL* *SUEHEL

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

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        ALADIN/MICECO

!     Modifications.
!     --------------
!        Original : 92-04-24
!        Modification :
!                   95-02-06
!                   96-02-01 A. Horanyi, reordering of spectral arrays
!                   98-01-13 R. El Khatib no computations if NFLEVG=1
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NUMP
USE YOMDYN   , ONLY : SIALPH   ,SILNPR   ,SIB      ,TDT      ,&
 & BETADT   ,SITR    ,SITRA    ,SITIME   ,VESL     ,XIDT  
USE YEMDYN   , ONLY : SIEHEL
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPLM    ,RLEPDIM  ,NPME
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : RSTRET
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN
USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RCVD

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
REAL(KIND=JPRB) :: ZWORK(2*NFLEVG)
REAL(KIND=JPRB) :: Z3D1 (NFLEVG,NFLEVG), Z3D2 (NFLEVG,NFLEVG)
REAL(KIND=JPRB) :: ZSII (NFLEVG,NFLEVG), ZSIL (NFLEVG,NFLEVG)
REAL(KIND=JPRB) :: ZSIT (NFLEVG,NFLEVG)

INTEGER(KIND=JPIM) :: IM, IN, JL1, JL2, JLEV, JLON, JMLOC, JN

REAL(KIND=JPRB) :: ZBETADT, ZBT2, ZBTC2, ZC2, ZDET, ZDIAG, ZEPS, ZM2, ZN2, ZRH2
REAL(KIND=JPRB) :: ZAVG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "seve.intfb.h"

!      ----------------------------------------------------------------

!*       1.    INITIALIZE HELMHOLTZ EQUATION SOLVER.
!              -------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEHEL',0,ZHOOK_HANDLE)
IF(SITIME /= TDT) THEN
  SITIME=TDT
  IF (NFLEVG > 1) THEN
    WRITE(NULOUT,'('' COMPUTES INVERSE HELMHOLTZ EQUATION '')')
    WRITE(NULOUT,*) ' SUEHEL * RSTRET = ',RSTRET,'KSTEP=',KSTEP
    ZEPS=1.E-50_JPRB
    IF (LSLAG) THEN
      IF (LTWOTL) THEN
        ZBETADT=(1.0_JPRB+VESL)*(1.0_JPRB+XIDT)
      ELSE
        ZBETADT=(1.0_JPRB+VESL)*BETADT
      ENDIF
    ELSE
      ZBETADT=BETADT
    ENDIF
    IF(.NOT.LNHDYN) THEN
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JN=0,NCPLM(IM)-1
          IN=NPME(IM)+JN
          DO JL1=1,NFLEVG
            DO JL2=1,NFLEVG
              ZDIAG=1.0_JPRB-MIN(ABS(REAL(JL1-JL2,JPRB)),1.0_JPRB)
              SIEHEL(JL1,JL2,IN)=ZDIAG-SIB(JL1,JL2)&
               & *RLEPDIM(IN)*(ZBETADT*RSTRET*SITIME*0.5_JPRB)**2  
            ENDDO
          ENDDO
          CALL MINV(SIEHEL(1,1,IN),NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)
        ENDDO
      ENDDO

    ELSE

      DO JLEV=1,NFLEVG
        DO JLON=1,NFLEVG
          ZSII(JLON,JLEV)=1.0_JPRB-MIN(ABS(REAL(JLON-JLEV,JPRB)),1.0_JPRB)
        ENDDO
      ENDDO

      CALL SEVE(1,NFLEVG,ZSII,ZSIL,NFLEVG)

      DO JL1  = 1, NFLEVG
        DO JL2  = 1, NFLEVG
          Z3D1(JL1,JL2) = 0.0_JPRB
        ENDDO
      ENDDO
      DO JL1  = 2, NFLEVG
        Z3D1(JL1,JL1) = SILNPR(JL1)-2.0_JPRB*SIALPH(JL1)
      ENDDO

!* Tridiagonal matrix L'(delta-2*alpha)  --->  ZSIT

      CALL SEVE(1,NFLEVG,Z3D1,Z3D2,NFLEVG)

      DO JL1 = 1, NFLEVG
        DO JL2 = 1, NFLEVG
          ZSIT(JL1,JL2) = Z3D2(JL1,JL2) + ZSII(JL1,JL2)
          Z3D1(JL1,JL2) = 0.0_JPRB
        ENDDO
      ENDDO

      ZBT2 = (ZBETADT*SITIME*0.5_JPRB)**2
      ZC2  = RD*SITR*RCPD/RCVD
      ZBTC2= ZBT2*ZC2
      ZN2  = RG*RG/(SITR*RCPD)
      ZRH2 = RG*RG/(SITR*SITR*RD*RD)
      ZM2  = RSTRET*RSTRET

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JN=0,NCPLM(IM)-1
          IN=NPME(IM)+JN

          DO JL1 = 1, NFLEVG
            Z3D1(JL1,JL1)=ZSII(JL1,JL1)-ZBTC2*ZM2*RLEPDIM(IN)
          ENDDO

          DO JL1 = 1, NFLEVG
            DO JL2 = 1, NFLEVG
              Z3D2(JL1,JL2) = ZSIT(JL1,JL2)*ZBT2*ZBTC2*ZM2*ZN2*RLEPDIM(IN)
            ENDDO
          ENDDO

!* for more than 83 levels it is not possible to pass through MINV 
!* and therefore matrix has to be rescaled before inversion
!* and than set back. We use average absolute value on diagonal ZAVG to rescale matrix

          ZAVG=0.0_JPRB
          DO JL1=1,NFLEVG
            DO JL2=1,NFLEVG
              SIEHEL(JL1,JL2,IN) = Z3D1(JL1,JL2) -&
               & (SITR/SITRA)*(ZSIL(JL1,JL2)*ZBTC2*ZRH2+Z3D2(JL1,JL2))  
            ENDDO
            ZAVG = ZAVG + ABS(SIEHEL(JL1,JL1,IN))
          ENDDO

          ZAVG = ZAVG/REAL(NFLEVG,JPRB)

!* rescale SIEHEL

          IF( ZAVG > 0.0_JPRB)THEN
            DO JL1=1,NFLEVG
              DO JL2=1,NFLEVG
                SIEHEL(JL1,JL2,IN) = SIEHEL(JL1,JL2,IN)/ZAVG
              ENDDO
            ENDDO
          ENDIF

          CALL MINV(SIEHEL(1,1,IN),NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)

!* rescale back to original values SIEHEL

          IF( ZAVG > 0.0_JPRB)THEN
            DO JL1=1,NFLEVG
              DO JL2=1,NFLEVG
                SIEHEL(JL1,JL2,IN) = SIEHEL(JL1,JL2,IN)/ZAVG
              ENDDO
            ENDDO
          ENDIF

        ENDDO
      ENDDO
    ENDIF
  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEHEL',1,ZHOOK_HANDLE)
END SUBROUTINE SUEHEL
