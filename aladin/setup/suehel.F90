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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NUMP
USE YOMDYN   , ONLY : SIALPH   ,SILNPR   ,SIB      ,TDT      ,&
            &BETADT   ,SITR    ,SITRA    ,SITIME   ,VESL     ,XIDT
USE YEMDYN   , ONLY : SIEHEL
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPLM    ,RLEPDIM  ,NPME
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : RSTRET
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN
USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RCVD


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KSTEP



REAL_B :: ZWORK(2*NFLEVG)
REAL_B :: Z3D1 (NFLEVG,NFLEVG), Z3D2 (NFLEVG,NFLEVG)
REAL_B :: ZSII (NFLEVG,NFLEVG), ZSIL (NFLEVG,NFLEVG)
REAL_B :: ZSIT (NFLEVG,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IM, IN, JL1, JL2, JLEV, JLON, JMLOC, JN

!     LOCAL REAL SCALARS
REAL_B :: ZBETADT, ZBT2, ZBTC2, ZC2, ZDET, ZDIAG, ZEPS, ZM2, ZN2, ZRH2
REAL_B :: ZAVG

!      ----------------------------------------------------------------

!*       1.    INITIALIZE HELMHOLTZ EQUATION SOLVER.
!              -------------------------------------



IF(SITIME /= TDT) THEN
  SITIME=TDT
  IF (NFLEVG > 1) THEN
    WRITE(NULOUT,'('' COMPUTES INVERSE HELMHOLTZ EQUATION '')')
    WRITE(NULOUT,*) ' SUEHEL * RSTRET = ',RSTRET,'KSTEP=',KSTEP
    ZEPS=1.E-50_JPRB
    IF (LSLAG) THEN
      IF (LTWOTL) THEN
        ZBETADT=(_ONE_+VESL)*(_ONE_+XIDT)
      ELSE
        ZBETADT=(_ONE_+VESL)*BETADT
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
              ZDIAG=_ONE_-MIN(ABS(REAL(JL1-JL2,JPRB)),_ONE_)
              SIEHEL(JL1,JL2,IN)=ZDIAG-SIB(JL1,JL2)&
               &*RLEPDIM(IN)*(ZBETADT*RSTRET*SITIME*_HALF_)**2
            ENDDO
          ENDDO
          CALL MINV(SIEHEL(1,1,IN),NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)
        ENDDO
      ENDDO

    ELSE

      DO JLEV=1,NFLEVG
        DO JLON=1,NFLEVG
          ZSII(JLON,JLEV)=_ONE_-MIN(ABS(REAL(JLON-JLEV,JPRB)),_ONE_)
        ENDDO
      ENDDO

      CALL SEVE(1,NFLEVG,ZSII,ZSIL,NFLEVG)

      DO JL1  = 1, NFLEVG
        DO JL2  = 1, NFLEVG
          Z3D1(JL1,JL2) = _ZERO_
        ENDDO
      ENDDO
      DO JL1  = 2, NFLEVG
        Z3D1(JL1,JL1) = SILNPR(JL1)-_TWO_*SIALPH(JL1)
      ENDDO

!* Tridiagonal matrix L'(delta-2*alpha)  --->  ZSIT

      CALL SEVE(1,NFLEVG,Z3D1,Z3D2,NFLEVG)

      DO JL1 = 1, NFLEVG
        DO JL2 = 1, NFLEVG
          ZSIT(JL1,JL2) = Z3D2(JL1,JL2) + ZSII(JL1,JL2)
          Z3D1(JL1,JL2) = _ZERO_
        ENDDO
      ENDDO

      ZBT2 = (ZBETADT*SITIME*_HALF_)**2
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
!
!* for more than 83 levels it is not possible to pass through MINV 
!* and therefore matrix has to be rescaled before inversion
!* and than set back. We use average absolute value on diagonal ZAVG to rescale matrix
!
          ZAVG=_ZERO_
          DO JL1=1,NFLEVG
            DO JL2=1,NFLEVG
              SIEHEL(JL1,JL2,IN) = Z3D1(JL1,JL2) -&
	     &(SITR/SITRA)*(ZSIL(JL1,JL2)*ZBTC2*ZRH2+Z3D2(JL1,JL2))
            ENDDO
	    ZAVG = ZAVG + ABS(SIEHEL(JL1,JL1,IN))
          ENDDO

          ZAVG = ZAVG/REAL(NFLEVG,JPRB)
!
!* rescale SIEHEL
!
          IF( ZAVG > _ZERO_)THEN
	    DO JL1=1,NFLEVG
	      DO JL2=1,NFLEVG
		SIEHEL(JL1,JL2,IN) = SIEHEL(JL1,JL2,IN)/ZAVG
	      ENDDO
            ENDDO
          ENDIF

          CALL MINV(SIEHEL(1,1,IN),NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)
!
!* rescale back to original values SIEHEL
!
          IF( ZAVG > _ZERO_)THEN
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

RETURN
END SUBROUTINE SUEHEL
